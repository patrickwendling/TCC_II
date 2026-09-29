# Estados iniciais |s>. Cada um é uma função (qc, modelo) que acrescenta as portas ao circuito.

import numpy as np

from .registro import Registro

ESTADOS_INICIAIS = Registro("initialize")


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
    # um estado W por instante t: "uma cidade por instante" já vale desde o início
    for t in range(modelo.n_cidades):
        qubits_list = [modelo.idx(cidade, t) for cidade in range(modelo.n_cidades)]
        preparar_dicke(qc, qubits_list)
