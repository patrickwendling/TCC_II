# Mixers U(B, beta). Cada um é uma função (qc, modelo, beta) que acrescenta as portas ao circuito.

from .registro import Registro

MIXERS = Registro("mixer")


@MIXERS.registrar("X")
def mixer_x(qc, modelo, beta):
    # RX(2*beta) em todos os qubits = exp(-i beta soma X), o mixer do Farhi
    for q in range(modelo.n_qubits):
        qc.rx(2 * beta, q)


@MIXERS.registrar("XY")
def mixer_xy(qc, modelo, beta):
    # troca cidades dentro de um mesmo instante, sem sair de "uma cidade por instante".
    # RXX + RYY par a par (aproximação de Trotter, pendência 6)
    n = modelo.n_cidades
    for t in range(n):
        for u in range(n):
            for v in range(u + 1, n):
                if modelo.W[u][v] != 0:                     # pendência 7
                    q1 = modelo.idx(u, t)
                    q2 = modelo.idx(v, t)
                    qc.rxx(2 * beta, q1, q2)
                    qc.ryy(2 * beta, q1, q2)
