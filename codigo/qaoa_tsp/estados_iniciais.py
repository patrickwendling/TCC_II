# Estados iniciais |s>. Cada um é uma função (qc, modelo) que acrescenta as portas ao circuito.
#
#   hadamard       superposição uniforme de todas as cadeias (Farhi et al., 2014)
#   dicke          um estado W por posição (XY-QAOA, Wang et al., 2020)
#   rota_classica  uma rota válida fixa (0, 1, ..., n-1), alternativa citada por Wang et al.
#   viaveis        superposição uniforme só das rotas válidas (GM-QAOA e Ruan et al.)
#   warm_start     rotações RY a partir da relaxação contínua (WS-QAOA, Egger et al., 2021)

import numpy as np
from qiskit.circuit.library import UnitaryGate

from .registro import Registro

ESTADOS_INICIAIS = Registro("initialize")

LIMITE_QUBITS_DENSO = 10       # viaveis/grover/ruan usam matriz cheia: 2^10 x 2^10 no máximo


@ESTADOS_INICIAIS.registrar("hadamard")
def hadamard(qc, modelo):
    # superposição uniforme de todas as cadeias (estado inicial do Farhi)
    for q in range(modelo.n_qubits):
        qc.h(q)


def preparar_dicke(qc, qubits_list):
    # estado W nos qubits dados: exatamente um em 1, todos com a mesma amplitude
    n = len(qubits_list)
    if n == 0:
        return
    if n == 1:
        qc.x(qubits_list[0])
        return

    qc.x(qubits_list[0])

    for i in range(n - 1):
        q_atual = qubits_list[i]
        q_prox = qubits_list[i + 1]

        theta = 2 * np.arccos(np.sqrt(1.0 / (n - i)))

        qc.cx(q_prox, q_atual)
        qc.cry(theta, q_atual, q_prox)
        qc.cx(q_prox, q_atual)


@ESTADOS_INICIAIS.registrar("dicke")
def dicke(qc, modelo):
    # um estado W por posição: "uma cidade por posição" já vale desde o início
    for grupo in modelo.grupos_posicao():
        qubits_list = [q for _, q in grupo]
        preparar_dicke(qc, qubits_list)


@ESTADOS_INICIAIS.registrar("rota_classica")
def rota_classica(qc, modelo):
    # começa numa rota válida qualquer, a 0 -> 1 -> ... -> n-1
    k = modelo.indice_rota(list(range(modelo.n_cidades)))
    for q in range(modelo.n_qubits):
        if (k >> q) & 1:
            qc.x(q)


def vetor_viaveis(modelo):
    # |F>: mesma amplitude em todas as rotas válidas
    v = np.zeros(2 ** modelo.n_qubits)
    v[modelo.indices_validos()] = 1.0
    return v / np.linalg.norm(v)


def _checa_tamanho(modelo):
    if modelo.n_qubits > LIMITE_QUBITS_DENSO:
        raise ValueError(f"{modelo.n_qubits} qubits: matriz cheia grande demais "
                         f"(limite {LIMITE_QUBITS_DENSO})")


@ESTADOS_INICIAIS.registrar("viaveis")
def viaveis(qc, modelo):
    # reflexão de Householder que leva |0...0> em |F> (matriz real, unitária)
    _checa_tamanho(modelo)
    if "U_viaveis" not in modelo.__dict__:
        f = vetor_viaveis(modelo)
        u = -f.copy()
        u[0] += 1.0
        u /= np.linalg.norm(u)
        modelo.U_viaveis = np.eye(len(f)) - 2 * np.outer(u, u)
    qc.append(UnitaryGate(modelo.U_viaveis, check_input=False), range(modelo.n_qubits))


def angulos_warm_start(modelo):
    # theta_i = 2 arcsin(sqrt(c_i)), com c_i limitado a [eps, 1 - eps] (Egger et al., 2021)
    c = np.clip(modelo.relaxacao(), modelo.epsilon, 1 - modelo.epsilon)
    return 2 * np.arcsin(np.sqrt(c))


@ESTADOS_INICIAIS.registrar("warm_start")
def warm_start(qc, modelo):
    if not hasattr(modelo, "relaxacao"):
        raise ValueError("warm_start precisa de uma relaxação contínua (codificação por arestas)")
    modelo.theta_ws = angulos_warm_start(modelo)
    for q, theta in enumerate(modelo.theta_ws):
        qc.ry(theta, q)
