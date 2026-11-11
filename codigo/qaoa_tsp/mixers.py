# Mixers U(B, beta). Cada um é uma função (qc, modelo, beta) que acrescenta as portas ao circuito.
#
#   X              RX(2 beta) em todos os qubits (Farhi et al., 2014)
#   XY             XY de grafo completo particionado, par a par (Wang et al., 2020);
#                  pares de cidades com distância zero são pulados
#   XY_anel        XY em anel particionado por paridade: pares pares, depois ímpares
#   XY_simultaneo  exp(-i beta soma (XX + YY)) exata em cada posição (Wang et al., Seção IV-B)
#   grover         I - (1 - e^{-i beta}) |F><F| (GM-QAOA, Bärtschi e Eidenbenz, 2020)
#   ruan           passeio quântico entre rotas válidas que diferem por duas trocas de
#                  arestas (Ruan et al., 2020)
#   warm_start     RY(theta) RZ(-2 beta) RY(-theta) em cada qubit (Egger et al., 2021)

import numpy as np
import scipy.linalg as sla
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import SparsePauliOp

from .estados_iniciais import _checa_tamanho, angulos_warm_start, vetor_viaveis
from .registro import Registro

MIXERS = Registro("mixer")


@MIXERS.registrar("X")
def mixer_x(qc, modelo, beta):
    # RX(2*beta) em todos os qubits = exp(-i beta soma X), o mixer do Farhi
    for q in range(modelo.n_qubits):
        qc.rx(2 * beta, q)


@MIXERS.registrar("XY")
def mixer_xy(qc, modelo, beta):
    # troca cidades dentro de uma mesma posição, sem sair de "uma cidade por posição".
    # RXX + RYY por par: mixer particionado de grafo completo (Wang et al., 2020)
    for grupo in modelo.grupos_posicao():
        for a in range(len(grupo)):
            for b in range(a + 1, len(grupo)):
                u, q1 = grupo[a]
                v, q2 = grupo[b]
                if modelo.W[u][v] != 0:                 # pares com distância zero são pulados
                    qc.rxx(2 * beta, q1, q2)
                    qc.ryy(2 * beta, q1, q2)


def _pares_anel(k):
    if k == 2:
        return [(0, 1)]
    pares = [(a, (a + 1) % k) for a in range(k)]
    return pares[0::2] + pares[1::2]                    # paridade: pares, depois ímpares


@MIXERS.registrar("XY_anel")
def mixer_xy_anel(qc, modelo, beta):
    for grupo in modelo.grupos_posicao():
        for a, b in _pares_anel(len(grupo)):
            q1, q2 = grupo[a][1], grupo[b][1]
            qc.rxx(2 * beta, q1, q2)
            qc.ryy(2 * beta, q1, q2)


def _h_xy_completo(k):
    termos = []
    for a in range(k):
        for b in range(a + 1, k):
            for p in "XY":
                rotulo = ["I"] * k
                rotulo[a] = rotulo[b] = p
                termos.append(("".join(reversed(rotulo)), 1.0))
    return SparsePauliOp.from_list(termos).to_matrix()


@MIXERS.registrar("XY_simultaneo")
def mixer_xy_simultaneo(qc, modelo, beta):
    for grupo in modelo.grupos_posicao():
        qs = [q for _, q in grupo]
        H = _h_xy_completo(len(qs))
        qc.append(UnitaryGate(sla.expm(-1j * beta * H), check_input=False), qs)


@MIXERS.registrar("grover")
def mixer_grover(qc, modelo, beta):
    _checa_tamanho(modelo)
    f = vetor_viaveis(modelo)
    U = np.eye(len(f), dtype=complex) - (1 - np.exp(-1j * beta)) * np.outer(f, f)
    qc.append(UnitaryGate(U, check_input=False), range(modelo.n_qubits))


def h_ruan(modelo):
    # adjacência entre rotas válidas que diferem por duas trocas 0-1 (distância de Hamming 4)
    validos = modelo.indices_validos()
    m = len(validos)
    H = np.zeros((m, m))
    for a in range(m):
        for b in range(a + 1, m):
            if bin(validos[a] ^ validos[b]).count("1") == 4:
                H[a, b] = H[b, a] = 1.0
    return validos, H


@MIXERS.registrar("ruan")
def mixer_ruan(qc, modelo, beta):
    # exp(-i beta H_B) só age no subespaço das rotas válidas; fora dele é a identidade
    _checa_tamanho(modelo)
    if "H_ruan" not in modelo.__dict__:
        modelo.H_ruan = h_ruan(modelo)
    validos, H = modelo.H_ruan
    U = np.eye(2 ** modelo.n_qubits, dtype=complex)
    U[np.ix_(validos, validos)] = sla.expm(-1j * beta * H)
    qc.append(UnitaryGate(U, check_input=False), range(modelo.n_qubits))


@MIXERS.registrar("warm_start")
def mixer_warm_start(qc, modelo, beta):
    # o estado RY(theta)|0> é o estado fundamental do mixer de cada qubit
    if "theta_ws" not in modelo.__dict__:
        modelo.theta_ws = angulos_warm_start(modelo)
    for q, theta in enumerate(modelo.theta_ws):
        qc.ry(-theta, q)
        qc.rz(-2 * beta, q)
        qc.ry(theta, q)
