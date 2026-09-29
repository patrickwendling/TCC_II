# Hamiltonianos de custo. Cada formulação é uma função que recebe o modelo (para
# usar W, A, B, idx e n_qubits) e devolve (operador, termos lineares, termos quadráticos).
# Os termos separados são o que o separador de fase usa para montar o circuito.

from collections import defaultdict

from qiskit.quantum_info import SparsePauliOp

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


@HAMILTONIANOS.registrar("lucas")
def lucas(modelo):
    # TSP de Lucas (2014) com n² qubits. É o _build_hamiltonian do código de referência,
    # só trocando self por modelo.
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
            linear[modelo.idx(i, t)] += -modelo.A          # pendência 1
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
            linear[modelo.idx(i, t)] += -modelo.A          # pendência 1
        for i1 in range(n):
            for i2 in range(i1 + 1, n):
                a, b = sorted((modelo.idx(i1, t), modelo.idx(i2, t)))
                c = 2 * modelo.A
                quadratic[(a, b)] += c / 4
                linear[a] += -c / 4
                linear[b] += -c / 4

    return montar_paulis(linear, quadratic, modelo.n_qubits)
