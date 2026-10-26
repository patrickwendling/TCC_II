# Polinômio em variáveis binárias (x = 0 ou 1) e conversão para operadores Z.
#
# Serve para as codificações novas (posição fixa e arestas): o problema é escrito
# como no papel, em x, e a conversão x = (1 - Z)/2 é feita de forma genérica, para
# qualquer grau. Assim não tem conta à mão (foi numa conta à mão que apareceu o
# erro do termo linear no código de referência).
#
# Como x^2 = x, cada termo é guardado como um conjunto de variáveis.

import itertools
from collections import defaultdict

from qiskit.quantum_info import SparsePauliOp


class Polinomio:
    def __init__(self, termos=None):
        self.termos = defaultdict(float)          # frozenset(variáveis) -> coeficiente
        for k, c in (termos or {}).items():
            self.termos[frozenset(k)] += c

    @staticmethod
    def variavel(v):
        return Polinomio({(v,): 1.0})

    @staticmethod
    def constante(c):
        return Polinomio({(): c})

    def __add__(self, outro):
        outro = outro if isinstance(outro, Polinomio) else Polinomio.constante(outro)
        r = Polinomio(self.termos)
        for k, c in outro.termos.items():
            r.termos[k] += c
        return r

    __radd__ = __add__

    def __sub__(self, outro):
        return self + (-1) * outro

    def __rsub__(self, outro):
        return (-1) * self + outro

    def __mul__(self, outro):
        if not isinstance(outro, Polinomio):
            return Polinomio({k: c * outro for k, c in self.termos.items()})
        r = Polinomio()
        for k1, c1 in self.termos.items():
            for k2, c2 in outro.termos.items():
                r.termos[k1 | k2] += c1 * c2          # x * x = x
        return r

    __rmul__ = __mul__

    def quadrado(self):
        return self * self

    def fixar(self, valores):
        # substitui variáveis por 0 ou 1 (ex.: a cidade 0 fixa na posição 0)
        r = Polinomio()
        for k, c in self.termos.items():
            if any(valores.get(v, 1) == 0 for v in k if v in valores):
                continue
            r.termos[frozenset(v for v in k if v not in valores)] += c
        return r

    def avaliar(self, x):
        # x: dicionário variável -> 0/1
        return sum(c for k, c in self.termos.items() if all(x[v] for v in k))

    def limpo(self, tol=1e-12):
        return Polinomio({k: c for k, c in self.termos.items() if abs(c) > tol})


def para_ising(poli, qubit_de, n_qubits, tol=1e-12):
    # x_q = (1 - Z_q)/2  ->  produto de x em S = (1/2^|S|) soma_{T em S} (-1)^|T| Z_T
    z = defaultdict(float)
    for k, c in poli.termos.items():
        qs = sorted(qubit_de[v] for v in k)
        fator = c / 2 ** len(qs)
        for r in range(len(qs) + 1):
            for T in itertools.combinations(qs, r):
                z[T] += fator * (-1) ** r
    constante = z.pop((), 0.0)

    pauli_list, linear_terms, quadratic_terms, termos_altos = [], [], [], []
    for T in sorted(z, key=lambda t: (len(t), t)):
        w = z[T]
        if abs(w) < tol:
            continue
        rotulo = ["I"] * n_qubits
        for q in T:
            rotulo[q] = "Z"
        pauli_list.append(("".join(reversed(rotulo)), w))      # little-endian do Qiskit
        if len(T) == 1:
            linear_terms.append((T[0], w))
        elif len(T) == 2:
            quadratic_terms.append((T[0], T[1], w))
        else:
            termos_altos.append((T, w))
    if not pauli_list:
        pauli_list = [("I" * n_qubits, 0.0)]
    operador = SparsePauliOp.from_list(pauli_list).simplify()
    return operador, linear_terms, quadratic_terms, termos_altos, constante
