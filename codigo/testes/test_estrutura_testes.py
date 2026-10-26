# Testes da estrutura de testes (cenarios, execucao, analise), sem rodar as baterias.

import os
import time

import numpy as np
import pandas as pd
import pytest

from qaoa_tsp import cenarios as C, execucao as X, analise as A


def test_instancias_seguem_os_criterios():
    inst = C.carregar_instancias()
    for nome, d in inst.items():
        W = np.array(d["W"], dtype=float)
        n = len(W)
        assert np.allclose(W, W.T) and np.all(np.diag(W) == 0)
        assert np.all(W[~np.eye(n, dtype=bool)] > 0)
        r = C.resumo_instancia(W)
        assert r["otimo"] == d["otimo"]
        if nome.startswith("G"):
            assert r["segunda"] - r["otimo"] >= 1


def test_instancias_reproduziveis(tmp_path):
    a = C.criar_instancias(str(tmp_path / "a.json"))
    b = C.carregar_instancias()
    assert {k: v["W"] for k, v in a.items()} == {k: v["W"] for k, v in b.items()}


def test_cenarios_unicos_e_viaveis():
    todos = C.todos_os_cenarios()
    ids = [c["id"] for c in todos]
    assert len(ids) == len(set(ids))
    assert all(C.viavel(c) for c in todos)
    for c in todos:
        assert C.id_cenario(c) == c["id"]


def test_todo_tipo_de_cenario_monta():
    # um cenário de cada tipo de circuito: o modelo monta e o circuito roda
    vistos = set()
    for c in C.todos_os_cenarios():
        chave = (c["codificacao"], c["n"], c["initialize"], c["mixer"], c["hamiltonian"])
        if chave in vistos:
            continue
        vistos.add(chave)
        m = X.montar_modelo({**c, "p": 1})
        qc = m._build_circuit([0.2], [0.3])
        assert qc.num_qubits == m.n_qubits
    assert len(vistos) > 10


def test_execucao_e_analise_em_miniatura(tmp_path):
    pasta = str(tmp_path)
    amostra = []
    for nome in ["E1_camadas", "ER_arestas", "GM_grover", "WS_warm_start", "E4a_otimizador", "E5_ponto_inicial"]:
        for c in C.baterias()[nome][2][:2]:
            d = {**c, "max_aval": 8, "p": 1}
            d["id"], d["baterias"], d["fase"] = C.id_cenario(d), [nome], C.baterias()[nome][0]
            amostra.append(d)
    X.salvar_cenarios(amostra, pasta)
    X.executar_lista(amostra, pasta=pasta, mostrar=False)
    assert not os.path.exists(os.path.join(pasta, "erros.csv"))
    df = pd.read_csv(os.path.join(pasta, "execucoes.csv"))
    assert len(df) == len({d["id"] for d in amostra})
    assert df["taxa_validas"].between(0, 1).all() and df["prob_otima"].between(0, 1).all()
    assert (df["erro_absoluto"] >= -1e-6).all()          # nada abaixo do ótimo com o H corrigido
    # retomada: rodar de novo não duplica
    X.executar_lista(amostra, pasta=pasta, mostrar=False)
    assert len(pd.read_csv(os.path.join(pasta, "execucoes.csv"))) == len(df)
    gerados = A.relatorio(pasta)
    assert any(g.endswith("E1_camadas.tex") for g in gerados)
    # E6: reamostragem com os ângulos guardados, sem otimizar de novo
    r = X.reamostrar("E1_camadas", p=1, shots=(256, 1024), pasta=pasta)
    assert len(r) == 2 * len(df[df["id"].isin([d["id"] for d in amostra if "E1_camadas" in d["baterias"]])])
    assert r["taxa_validas"].between(0, 1).all()


def test_tabela_mostra_o_fator_e_comparacao_usa_a_base(tmp_path, monkeypatch):
    # a tabela da EG (varia p e A) tem que ter as duas colunas; a comparação final só
    # pega a configuração base de cada modelo
    pasta = str(tmp_path)
    amostra = []
    for nome in ["EG_gong", "GM_grover"]:
        for c in C.baterias()[nome][2]:
            if c["semente"] != 42 or c["instancia"] != "W4" or c["p"] not in (1, 2, 4):
                continue
            d = {**c, "max_aval": 6}
            d["id"], d["baterias"], d["fase"] = C.id_cenario(d), [nome], 4
            amostra.append(d)
    X.salvar_cenarios(amostra, pasta)
    X.executar_lista(amostra, pasta=pasta, mostrar=False)
    df = A.carregar(pasta)
    tab, ordem = A.tabela_bateria(df, "EG_gong")
    assert "p" in ordem and "fator_A" in ordem
    monkeypatch.setitem(A.BASE_FILTRO, "max_aval", 6)
    final = A.comparacao_final(df)
    assert set(final["modelo"]) == {"arestas_gong", "gm_arestas", "gm_fixa"}
    base = df[(df["modelo"] == "arestas_gong") & (df["fator_A"] == 1.5)]
    esperado = base.groupby("p")["prob_otima"].mean().max()
    assert np.isclose(final.set_index("modelo").loc["arestas_gong", "prob_otima_media"], esperado)


def test_partes_dividem_sem_sobrar_nem_repetir(tmp_path):
    # rodando em vários processos, cada cenário cai em exatamente uma parte
    todos = C.todos_os_cenarios()
    for partes in (2, 3):
        contagem = [sum(X.da_parte(c, k, partes) for k in range(partes)) for c in todos]
        assert set(contagem) == {1}
    # gravação com trava: cabeçalho uma vez só e todas as linhas
    arq = str(tmp_path / "x.csv")
    for i in range(5):
        X.anexar_csv([{"id": f"{i:x}", "v": i}], arq)
    df = pd.read_csv(arq)
    assert list(df["v"]) == list(range(5)) and not os.path.exists(arq + ".trava")


@pytest.mark.parametrize("bateria,campo,valor", [
    ("E1_camadas", "otimizador", "COBYLA"), ("E4a_otimizador", "otimizador", "SPSA"),
    ("E4a_otimizador", "otimizador", "Powell"), ("E5_ponto_inicial", "ponto_inicial", "incremental"),
    ("GM_grover", "modelo", "gm_arestas"), ("WS_warm_start", "modelo", "ws_arestas")])
def test_retomada_no_meio_do_cenario_da_o_mesmo_resultado(tmp_path, bateria, campo, valor):
    # interrompe a otimização várias vezes pelo prazo e confere que o resultado final é
    # idêntico ao de uma execução direta
    c = next(c for c in C.baterias()[bateria][2] if c[campo] == valor and c["instancia"] in ("W3", "W4"))
    c = {**c, "p": 2, "max_aval": 40}
    c["id"] = C.id_cenario(c)
    direto = X.executar(c, str(tmp_path / "a"))
    pasta = str(tmp_path / "b")
    blocos = 0
    while True:
        blocos += 1
        assert blocos < 100
        try:
            # prazo crescente: garante que cada bloco avança pelo menos um pouco
            retomado = X.executar(c, pasta, prazo=time.time() + 0.05 * blocos)
            break
        except X.Interrompido:
            assert os.path.exists(X._parcial(pasta, c["id"]))
    assert blocos > 1 and retomado["blocos"] == blocos
    assert not os.path.exists(X._parcial(pasta, c["id"]))
    a = np.load(os.path.join(tmp_path, "a", "brutos", c["id"] + ".npz"))
    b = np.load(os.path.join(pasta, "brutos", c["id"] + ".npz"))
    for campo in ("historico", "params", "contagens_k", "contagens_v"):
        assert np.array_equal(a[campo], b[campo])
    for m in ("prob_otima", "taxa_validas", "energia_final", "nfev"):
        assert direto[m] == retomado[m]
