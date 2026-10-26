# Testes do pacote qaoa_tsp. Rodar de dentro da pasta codigo:  python -m pytest testes -q
#
# O que é conferido:
#   - o pacote reproduz a classe do notebook de referência (com o Hamiltoniano antigo)
#   - a correção do termo linear: custo - H constante em todos os estados
#   - as formulações novas (posição fixa, arestas) contra o custo calculado à mão
#   - o estado de menor energia é a rota ótima quando a penalidade é suficiente
#   - estados iniciais e mixers ficam (ou não) no subespaço esperado
#   - decodificação: cada rota válida é lida de volta como a mesma rota

import itertools
import json
import math
import os

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorSampler
from qiskit.quantum_info import Operator, Statevector

from qaoa_tsp import QAOATSP, QAOATSPPosicaoFixa, QAOATSPArestas
from qaoa_tsp.estados_iniciais import vetor_viaveis

PASTA = os.path.dirname(os.path.abspath(__file__))
NOTEBOOK_REF = os.path.join(PASTA, "..", "base_orientador", "qaoa_fahri_adjusted_2_REFERENCIA.ipynb")

W3 = np.array([[0, 2, 3], [2, 0, 7], [3, 7, 0]], dtype=float)
W4 = np.array([[0, 2, 3, 4], [2, 0, 7, 5], [3, 7, 0, 6], [4, 5, 6, 0]], dtype=float)
W5 = np.array([[0, 3, 4, 2, 7], [3, 0, 4, 6, 3], [4, 4, 0, 5, 8],
               [2, 6, 5, 0, 6], [7, 3, 8, 6, 0]], dtype=float)
CFG = {'initialize': 'hadamard', 'mixer': 'X', 'shots': 2048, 'max_iter': 30}


def referencia():
    nb = json.load(open(NOTEBOOK_REF, encoding="utf-8"))
    ns = {}
    for celula in nb["cells"][:2]:
        exec("".join(celula["source"]), ns)
    return ns


def custo_minimo(W):
    n = len(W)
    return min(sum(W[r[t]][r[(t + 1) % n]] for t in range(n))
               for r in ([0] + list(p) for p in itertools.permutations(range(1, n))))


def estado(modelo, gammas, betas):
    return np.asarray(Statevector.from_instruction(modelo._build_circuit(gammas, betas)).data)


# ------------------------------------------------------------------ referência
@pytest.mark.parametrize("ini,mx", [("hadamard", "X"), ("dicke", "XY")])
@pytest.mark.parametrize("W", [W3, W4])
@pytest.mark.parametrize("pen", [True, False])
def test_igual_a_referencia_com_hamiltoniano_antigo(ini, mx, W, pen):
    ref = referencia()
    cfg = {**CFG, 'initialize': ini, 'mixer': mx}
    a = ref['QAOATSP'](p_layers=2, distance=W, configuration=cfg, penalidade=pen)
    b = QAOATSP(p_layers=2, distance=W, configuration={**cfg, 'hamiltonian': 'lucas_referencia'}, penalidade=pen)
    assert a.hamiltonian == b.hamiltonian
    assert a.linear_terms == b.linear_terms and a.quadratic_terms == b.quadratic_terms
    g, be = [0.3, -0.7], [1.1, 0.4]
    assert a._build_circuit(g, be) == b._build_circuit(g, be)


def test_otimizacao_e_amostragem_iguais_a_referencia():
    ref = referencia()
    cfg = {**CFG, 'initialize': 'dicke', 'mixer': 'XY'}
    a = ref['QAOATSP'](p_layers=2, distance=W3, configuration=cfg, seed=7)
    b = QAOATSP(p_layers=2, distance=W3, configuration={**cfg, 'hamiltonian': 'lucas_referencia'}, seed=7)
    ra, rb = a.optimize(), b.optimize()
    assert ra['optimal_energy'] == rb['optimal_energy'] and a.historico == b.historico
    a.sampler, b.sampler = StatevectorSampler(seed=1), StatevectorSampler(seed=1)
    p = ra['optimal_params']
    assert a.get_solution(p[:2], p[2:]) == b.get_solution(p[:2], p[2:])


# ------------------------------------------------------------------ Hamiltonianos
MODELOS = [
    (QAOATSP, "lucas", W3), (QAOATSP, "lucas", W4), (QAOATSP, "lucas_sem_posicao", W3),
    (QAOATSP, "custo", W3),
    (QAOATSPPosicaoFixa, "lucas", W3), (QAOATSPPosicaoFixa, "lucas", W4), (QAOATSPPosicaoFixa, "lucas", W5),
    (QAOATSPPosicaoFixa, "custo", W4),
    (QAOATSPArestas, "arestas", W4), (QAOATSPArestas, "arestas", W5), (QAOATSPArestas, "arestas_gong", W5),
    (QAOATSPArestas, "custo", W5),
]


@pytest.mark.parametrize("Classe,form,W", MODELOS)
def test_custo_menos_H_constante(Classe, form, W):
    # H tem que ser o custo (com penalidades) mais uma constante, em todos os estados
    m = Classe(1, W, {**CFG, 'hamiltonian': form})
    d = m.diagonal()
    poli = m.polinomio(form)
    custo = np.array([poli.avaliar({v: (k >> q) & 1 for v, q in m.qubit_de.items()})
                      for k in range(2 ** m.n_qubits)])
    assert np.allclose(custo - d, m.constante_energia())


def test_hamiltoniano_lucas_corrigido_igual_ao_generico():
    # a versão escrita à mão (código de referência corrigido) bate com a conversão automática
    from qaoa_tsp.polinomio import para_ising
    for W in (W3, W4):
        m = QAOATSP(1, W, CFG)
        op, *_ = para_ising(m.polinomio("lucas"), m.qubit_de, m.n_qubits)
        assert np.allclose(op.to_matrix(sparse=True).diagonal(), m.hamiltonian.to_matrix(sparse=True).diagonal())


def test_hamiltoniano_antigo_nao_e_o_custo():
    m = QAOATSP(1, W3, {**CFG, 'hamiltonian': 'lucas_referencia'})
    d = m.diagonal()
    custo = np.array([m.custo_qubo(k) for k in range(2 ** m.n_qubits)])
    assert not np.allclose(custo - d, (custo - d)[0])
    assert int(np.argmin(d)) == 0                       # o estado de menor energia é tudo zero


@pytest.mark.parametrize("Classe,form,W", [
    (QAOATSP, "lucas", W3), (QAOATSP, "lucas", W4),
    (QAOATSPPosicaoFixa, "lucas", W4), (QAOATSPPosicaoFixa, "lucas", W5),
    (QAOATSPArestas, "arestas", W4), (QAOATSPArestas, "arestas", W5),
])
def test_estado_fundamental_e_rota_otima(Classe, form, W):
    m = Classe(1, W, {**CFG, 'hamiltonian': form})
    d = m.diagonal()
    k = int(np.argmin(d))
    rota = m.decodificar(k)
    assert rota is not None and np.isclose(m.custo_rota(rota), custo_minimo(W))
    validos = m.indices_validos()
    assert d[[i for i in range(len(d)) if i not in set(validos)]].min() > d[validos].min()


def test_energia_das_rotas_e_custo_mais_constante():
    for Classe, form, W in [(QAOATSP, "lucas", W4), (QAOATSPPosicaoFixa, "lucas", W5),
                            (QAOATSPArestas, "arestas", W5)]:
        m = Classe(1, W, {**CFG, 'hamiltonian': form})
        d = m.diagonal()
        for k in m.indices_validos():
            assert np.isclose(d[k] + m.constante_energia(), m.custo_rota(m.decodificar(k)))


def test_subciclo_n6():
    # com 6 cidades, dois triângulos têm grau 2 em todos os vértices: só o termo de subciclo pega
    W6 = np.array([[0, 1, 1, 9, 9, 9], [1, 0, 1, 9, 9, 9], [1, 1, 0, 9, 9, 9],
                   [9, 9, 9, 0, 1, 1], [9, 9, 9, 1, 0, 1], [9, 9, 9, 1, 1, 0]], dtype=float)
    m = QAOATSPArestas(1, W6, CFG)
    assert len(m.termos_altos) > 0
    triangulos = sum(1 << m.idx_aresta(u, v) for u, v in [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)])
    assert m.decodificar(triangulos) is None
    sem_subciclo = m.custo_rota([0, 1, 2, 3, 4, 5])
    energia_triangulos = m.custo_qubo(triangulos)
    assert energia_triangulos > sem_subciclo           # a penalidade tira os triângulos da frente
    k = m.indice_rota([0, 1, 2, 3, 4, 5])
    assert m.decodificar(k) == [0, 1, 2, 3, 4, 5] or m.decodificar(k) == [0, 5, 4, 3, 2, 1]


def test_separador_fase_termos_altos():
    # exp(-i gamma H) do circuito tem que ser a exponencial diagonal de H (com termos ZZZ)
    W6 = np.random.default_rng(3).integers(1, 9, (6, 6)).astype(float)
    W6 = np.triu(W6, 1) + np.triu(W6, 1).T
    m = QAOATSPArestas(1, W6, {**CFG, 'fator_A': 0.2})
    qc = QuantumCircuit(m.n_qubits)
    qc.h(range(m.n_qubits))
    m._separador_fase(qc, 0.37)
    psi = np.asarray(Statevector.from_instruction(qc).data)
    esperado = np.exp(-1j * 0.37 * m.diagonal()) / np.sqrt(2 ** m.n_qubits)
    assert np.allclose(psi / psi[0], esperado / esperado[0])


# ------------------------------------------------------------------ decodificação
@pytest.mark.parametrize("Classe,W", [(QAOATSP, W4), (QAOATSPPosicaoFixa, W4), (QAOATSPPosicaoFixa, W5),
                                      (QAOATSPArestas, W4), (QAOATSPArestas, W5)])
def test_decodificacao(Classe, W):
    m = Classe(1, W, CFG)
    n = len(W)
    validos = m.indices_validos()
    assert len(validos) == {QAOATSP: math.factorial(n), QAOATSPPosicaoFixa: math.factorial(n - 1),
                            QAOATSPArestas: math.factorial(n - 1) // 2}[Classe]
    assert len(set(validos)) == len(validos)
    for k in validos:
        rota = m.decodificar(k)
        assert rota is not None and sorted(rota) == list(range(n))
        assert m.decodificar(m.indice_rota(rota)) is not None
    validos_set = set(validos)
    if m.n_qubits <= 16:
        for k in range(2 ** m.n_qubits):
            assert (m.decodificar(k) is not None) == (k in validos_set)


def test_processar_igual_ao_da_referencia():
    from qaoa_tsp.codificacoes import processar_generico
    m = QAOATSP(1, W4, CFG)
    rng = np.random.default_rng(0)
    validos = m.indices_validos()
    ks = list(rng.choice(validos, 10)) + list(rng.integers(0, 2 ** 16, 30))
    counts = {format(int(k), "016b"): int(c) for k, c in zip(ks, rng.integers(1, 50, len(ks)))}
    a, ta = m.processar(counts)
    b, tb = processar_generico(m, counts)
    assert np.isclose(ta, tb)
    assert sorted((s['bitstring'], s['custo']) for s in a) == sorted((s['bitstring'], s['custo']) for s in b)


# ------------------------------------------------------------------ estados e mixers
def massa(psi, indices):
    return float(np.sum(np.abs(psi[list(indices)]) ** 2))


def subespaco_uma_por_posicao(m):
    grupos = [[q for _, q in g] for g in m.grupos_posicao()]
    return [k for k in range(2 ** m.n_qubits)
            if all(sum((k >> q) & 1 for q in g) == 1 for g in grupos)]


@pytest.mark.parametrize("Classe,W", [(QAOATSP, W3), (QAOATSPPosicaoFixa, W4)])
@pytest.mark.parametrize("mx", ["XY", "XY_anel", "XY_simultaneo"])
def test_xy_fica_no_subespaco(Classe, W, mx):
    m = Classe(2, W, {**CFG, 'initialize': 'dicke', 'mixer': mx})
    psi = estado(m, [0.4, -0.9], [0.7, 1.3])
    assert np.isclose(massa(psi, subespaco_uma_por_posicao(m)), 1.0)


def test_xy_simultaneo_e_a_exponencial_exata():
    # o mixer inteiro tem que ser exp(-i beta soma_posicoes soma_pares (XX + YY))
    import scipy.linalg as sla
    from qiskit.quantum_info import SparsePauliOp
    m = QAOATSP(1, W3, {**CFG, 'initialize': 'dicke', 'mixer': 'XY_simultaneo'})
    qc = QuantumCircuit(m.n_qubits)
    m._mixer(qc, 0.6)
    termos = []
    for grupo in m.grupos_posicao():
        qs = [q for _, q in grupo]
        for a in range(len(qs)):
            for b in range(a + 1, len(qs)):
                for p in "XY":
                    r = ["I"] * m.n_qubits
                    r[qs[a]] = r[qs[b]] = p
                    termos.append(("".join(reversed(r)), 1.0))
    H = SparsePauliOp.from_list(termos).to_matrix()
    assert np.allclose(Operator(qc).data, sla.expm(-1j * 0.6 * H))
    # e o particionado (XY) é diferente dele (aproximação de primeira ordem)
    qc2 = QuantumCircuit(m.n_qubits)
    QAOATSP(1, W3, {**CFG, 'initialize': 'dicke', 'mixer': 'XY'})._mixer(qc2, 0.6)
    assert not np.allclose(Operator(qc2).data, Operator(qc).data)


def test_dicke_e_w_por_posicao():
    for Classe, W in [(QAOATSP, W4), (QAOATSPPosicaoFixa, W5)]:
        m = Classe(1, W, {**CFG, 'initialize': 'dicke', 'mixer': 'XY'})
        qc = QuantumCircuit(m.n_qubits)
        m._estado_inicial(qc)
        psi = np.asarray(Statevector.from_instruction(qc).data)
        sub = subespaco_uma_por_posicao(m)
        assert np.isclose(massa(psi, sub), 1.0)
        assert np.allclose(np.abs(psi[sub]) ** 2, 1 / len(sub))


@pytest.mark.parametrize("Classe,W,form", [(QAOATSPArestas, W4, "custo"), (QAOATSPArestas, W5, "custo"),
                                           (QAOATSPPosicaoFixa, W4, "custo")])
@pytest.mark.parametrize("mx", ["grover", "ruan"])
def test_mixers_que_mantem_rotas_validas(Classe, W, form, mx):
    if mx == "ruan" and Classe is not QAOATSPArestas:
        pytest.skip("o mixer de Ruan é da codificação por arestas")
    m = Classe(2, W, {**CFG, 'initialize': 'viaveis', 'mixer': mx, 'hamiltonian': form})
    qc = QuantumCircuit(m.n_qubits)
    m._estado_inicial(qc)
    psi0 = np.asarray(Statevector.from_instruction(qc).data)
    assert np.allclose(psi0, vetor_viaveis(m))
    psi = estado(m, [0.5, 1.2], [0.8, -0.3])
    assert np.isclose(massa(psi, m.indices_validos()), 1.0)


def test_grover_beta_pi_e_reflexao():
    m = QAOATSPArestas(1, W4, {**CFG, 'initialize': 'viaveis', 'mixer': 'grover', 'hamiltonian': 'custo'})
    qc = QuantumCircuit(m.n_qubits)
    m._mixer(qc, np.pi)
    f = vetor_viaveis(m)
    U = Operator(qc).data
    assert np.allclose(U, np.eye(len(f)) - 2 * np.outer(f, f))


def test_ruan_conecta_todas_as_rotas():
    from qaoa_tsp.mixers import h_ruan
    for W in (W4, W5):
        m = QAOATSPArestas(1, W, {**CFG, 'hamiltonian': 'custo'})
        _, H = h_ruan(m)
        alcance = np.linalg.matrix_power(np.eye(len(H)) + H, len(H))
        assert np.all(alcance > 0)


def test_warm_start():
    m = QAOATSPArestas(1, W5, {**CFG, 'initialize': 'warm_start', 'mixer': 'warm_start', 'epsilon': 0.25})
    lp = m.relaxacao("lp")
    assert np.allclose([sum(lp[q] for q, e in enumerate(m.arestas) if v in e) for v in range(5)], 2)
    c = m.relaxacao()                                   # QP: QUBO relaxado (custo + grau)
    assert np.all((c >= -1e-9) & (c <= 1 + 1e-9))
    f = lambda x: sum(m.W[u][v] * x[q] for q, (u, v) in enumerate(m.arestas)) + m.A * sum(
        (sum(x[q] for q, e in enumerate(m.arestas) if v in e) - 2) ** 2 for v in range(5))
    rng = np.random.default_rng(0)
    assert all(f(c) <= f(np.clip(c + 0.05 * rng.normal(size=len(c)), 0, 1)) + 1e-9 for _ in range(50))
    qc = QuantumCircuit(m.n_qubits)
    m._estado_inicial(qc)
    psi0 = Statevector.from_instruction(qc)
    # P(qubit em 1) = c limitado a [eps, 1 - eps]
    probs = [psi0.probabilities([q])[1] for q in range(m.n_qubits)]
    assert np.allclose(probs, np.clip(c, 0.25, 0.75))
    # o estado inicial é autoestado do mixer (só muda a fase global)
    qc2 = qc.copy()
    m._mixer(qc2, 0.83)
    psi1 = Statevector.from_instruction(qc2)
    assert np.isclose(abs(np.vdot(psi0.data, psi1.data)), 1.0)
    # com epsilon = 0.5 vira o QAOA padrão: |+>^n e mixer X (a menos de fase)
    m2 = QAOATSPArestas(1, W5, {**CFG, 'initialize': 'warm_start', 'mixer': 'warm_start', 'epsilon': 0.5})
    qa = QuantumCircuit(m2.n_qubits); m2._estado_inicial(qa)
    assert np.allclose(np.abs(Statevector.from_instruction(qa).data) ** 2, 1 / 2 ** m2.n_qubits)


def test_rota_classica():
    for Classe, W in [(QAOATSP, W4), (QAOATSPPosicaoFixa, W4), (QAOATSPArestas, W5)]:
        m = Classe(1, W, {**CFG, 'initialize': 'rota_classica'})
        qc = QuantumCircuit(m.n_qubits)
        m._estado_inicial(qc)
        psi = np.asarray(Statevector.from_instruction(qc).data)
        k = int(np.argmax(np.abs(psi)))
        assert np.isclose(abs(psi[k]), 1) and m.decodificar(k) is not None


def test_equivalencias_que_a_teoria_preve():
    # Dicke + XY: tirar a penalidade de posição não muda o estado nem o custo esperado
    # (ela é zero no subespaço); WS-QAOA com epsilon = 0,5 é o mixer X com beta trocado de sinal
    from qaoa_tsp import validacao as V, cenarios as C
    base = C.cenario("xy_fixa", "W4", semente=42)
    r = V.mesma_evolucao(base, {**base, "hamiltonian": "lucas_sem_posicao"})
    assert np.allclose(r["fidelidade"], 1) and np.allclose(r["C1"], r["C2"])
    ws = C.cenario("ws_arestas", "W4", semente=42, epsilon=0.5)
    r = V.mesma_evolucao(ws, C.cenario("arestas_x", "W4", semente=42), inverter_beta=True)
    assert np.allclose(r["fidelidade"], 1) and np.allclose(r["C1"], r["C2"])
