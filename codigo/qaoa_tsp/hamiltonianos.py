# Hamiltonianos de custo. Cada formulação é uma função que recebe o modelo e devolve
# (operador, termos lineares, termos quadráticos, termos de ordem maior).
# Os termos separados são o que o separador de fase usa para montar o circuito.
#
# Formulações:
#   lucas              TSP de Lucas (2014). Na codificação n² é o código de referência
#                      com o termo linear das restrições corrigido (-A -> +A/2).
#   lucas_referencia   o código de referência como veio, com o termo linear errado.
#                      Só para comparar (notebook base_orientador/..._PACOTE.ipynb).
#   lucas_sem_posicao  Lucas sem a restrição "uma cidade por posição", que o
#                      Dicke + XY já garante (Wang et al., 2020).
#   custo              só o custo da rota, sem penalidade (para mixers que mantêm
#                      as soluções viáveis: Grover e o mixer de Ruan et al.).
#   arestas            codificação por arestas: custo + grau 2 + subciclo.
#   arestas_gong       codificação por arestas com a penalidade de Gong et al. (2022).
#
# As formulações novas são escritas como polinômio em x (ver polinomio.py) e a
# conversão para Z é feita de forma genérica.

from collections import defaultdict

from qiskit.quantum_info import SparsePauliOp

from .polinomio import para_ising
from .registro import Registro

HAMILTONIANOS = Registro("hamiltonian")


def montar_paulis(linear, quadratic, n_qubits):
    # --- monta os Paulis (little-endian do Qiskit) ---
    pauli_list = []
    linear_terms = []
    quadratic_terms = []

    for q, w in linear.items():
        if abs(w) < 1e-12:
            continue
        z = ["I"] * n_qubits
        z[q] = "Z"
        pauli_list.append(("".join(reversed(z)), w))
        linear_terms.append((q, w))

    for (q1, q2), w in quadratic.items():
        if abs(w) < 1e-12:
            continue
        z = ["I"] * n_qubits
        z[q1] = "Z"; z[q2] = "Z"
        pauli_list.append(("".join(reversed(z)), w))
        quadratic_terms.append((q1, q2, w))

    return SparsePauliOp.from_list(pauli_list).simplify(), linear_terms, quadratic_terms


def _lucas_n2(modelo, termo_linear_restricao):
    # TSP de Lucas (2014) com n² qubits. É o _build_hamiltonian do código de referência,
    # só trocando self por modelo; o termo linear das restrições vem como parâmetro.
    n = modelo.n_cidades
    linear = defaultdict(float)
    quadratic = defaultdict(float)

    # conversao usada inline: x = (1-Z)/2
    #   c*x         -> -c/2 * Z
    #   c*x1*x2     -> c/4 * Z1Z2 - c/4*Z1 - c/4*Z2
    # (constantes descartadas: so deslocam a energia, nao afetam a otimizacao)

    # --- custo: soma_{i!=j} soma_t  B * W[i][j] * x_{i,t} * x_{j,t+1} ---
    for i in range(n):
        for j in range(n):
            if i != j:
                w = modelo.W[i][j]
                for t in range(n):
                    a, b = sorted((modelo.idx(i, t), modelo.idx(j, (t + 1) % n)))
                    c = modelo.B * w
                    quadratic[(a, b)] += c / 4
                    linear[a] += -c / 4
                    linear[b] += -c / 4

    # --- restrição 1: cada cidade visitada exatamente 1 vez ---
    for i in range(n):
        for t in range(n):
            linear[modelo.idx(i, t)] += termo_linear_restricao
        for t1 in range(n):
            for t2 in range(t1 + 1, n):
                a, b = sorted((modelo.idx(i, t1), modelo.idx(i, t2)))
                c = 2 * modelo.A
                quadratic[(a, b)] += c / 4
                linear[a] += -c / 4
                linear[b] += -c / 4

    # --- restrição 2: exatamente uma cidade a cada instante t ---
    for t in range(n):
        for i in range(n):
            linear[modelo.idx(i, t)] += termo_linear_restricao
        for i1 in range(n):
            for i2 in range(i1 + 1, n):
                a, b = sorted((modelo.idx(i1, t), modelo.idx(i2, t)))
                c = 2 * modelo.A
                quadratic[(a, b)] += c / 4
                linear[a] += -c / 4
                linear[b] += -c / 4

    op, lin, quad = montar_paulis(linear, quadratic, modelo.n_qubits)
    return op, lin, quad, []


def _generico(modelo, nome):
    # escreve a formulação como polinômio em x e converte para Z
    poli = modelo.polinomio(nome)
    op, lin, quad, altos, _ = para_ising(poli, modelo.qubit_de, modelo.n_qubits)
    return op, lin, quad, altos


@HAMILTONIANOS.registrar("lucas")
def lucas(modelo):
    if modelo.codificacao == "n2":
        # A(1 - sum x)^2 = A - A sum x + 2A sum x x. O -A é coeficiente de x; com
        # x = (1-Z)/2 o coeficiente de Z fica +A/2. O código de referência usava -A.
        return _lucas_n2(modelo, modelo.A / 2)
    return _generico(modelo, "lucas")


@HAMILTONIANOS.registrar("lucas_referencia")
def lucas_referencia(modelo):
    if modelo.codificacao != "n2":
        raise ValueError("lucas_referencia só existe na codificação n²")
    return _lucas_n2(modelo, -modelo.A)


@HAMILTONIANOS.registrar("lucas_sem_posicao")
def lucas_sem_posicao(modelo):
    return _generico(modelo, "lucas_sem_posicao")


@HAMILTONIANOS.registrar("custo")
def custo(modelo):
    return _generico(modelo, "custo")


@HAMILTONIANOS.registrar("arestas")
def arestas(modelo):
    return _generico(modelo, "arestas")


@HAMILTONIANOS.registrar("arestas_gong")
def arestas_gong(modelo):
    return _generico(modelo, "arestas_gong")
