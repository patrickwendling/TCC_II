# Todos os cenários de teste num lugar só: instâncias, modelos e baterias.
#
# Um cenário é um dicionário com todos os parâmetros de UMA execução (modelo,
# instância, p, otimizador, semente...). O id é um hash desses parâmetros, então o
# mesmo cenário pedido por duas baterias roda uma vez só e os resultados podem ser
# retomados se a execução parar no meio.
#
# As baterias estão divididas em fases (a fase 3 usa a cidade 0 fixa, que a fase 2
# compara com o n²):
#   fase 1  M1 e M2 (Farhi e XY-QAOA, n² qubits): um fator por vez no W3, camadas no W4
#   fase 2  cidade 0 fixa contra n², no W3 e no W4
#   fase 3  os mesmos fatores da fase 1, no W4, com a cidade 0 fixa
#   fase 4  evoluções (XY, arestas, Gong, Ruan, GM-QAOA, WS-QAOA)
#   fase 5  comparação final (montada depois, a partir do melhor p de cada modelo)

import hashlib
import itertools
import json
import os

import numpy as np

PASTA_EXPERIMENTOS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "experimentos")
ARQUIVO_INSTANCIAS = os.path.join(PASTA_EXPERIMENTOS, "instancias.json")

SEMENTES = [42, 7, 13, 21, 99]

# ------------------------------------------------------------------ modelos
# nome: (codificação, estado inicial, mixer, Hamiltoniano, trabalho de origem)
MODELOS = {
    "farhi_n2":     ("n2", "hadamard", "X", "lucas", "Farhi et al. (2014), implementação de referência"),
    "xy_n2":        ("n2", "dicke", "XY", "lucas", "Wang et al. (2020), codificação por posições"),
    "farhi_fixa":   ("fixa", "hadamard", "X", "lucas", "Farhi et al. (2014), cidade 0 fixa"),
    "xy_fixa":      ("fixa", "dicke", "XY", "lucas", "Wang et al. (2020), cidade 0 fixa"),
    "arestas_x":    ("arestas", "hadamard", "X", "arestas", "Ruan et al. (2020), penalidades de grau e subciclo"),
    "arestas_gong": ("arestas", "hadamard", "X", "arestas_gong", "Gong et al. (2022)"),
    "arestas_ruan": ("arestas", "viaveis", "ruan", "custo", "Ruan et al. (2020), restrições no mixer"),
    "gm_arestas":   ("arestas", "viaveis", "grover", "custo", "Bärtschi e Eidenbenz (2020), arestas"),
    "gm_fixa":      ("fixa", "viaveis", "grover", "custo", "Bärtschi e Eidenbenz (2020), permutações"),
    "ws_arestas":   ("arestas", "warm_start", "warm_start", "arestas", "Egger et al. (2021)"),
}

# qubits por codificação e limite do que dá para simular aqui
QUBITS = {"n2": lambda n: n * n, "fixa": lambda n: (n - 1) ** 2, "arestas": lambda n: n * (n - 1) // 2}
LIMITE_QUBITS = 16
LIMITE_QUBITS_DENSO = 10            # viaveis, grover e ruan usam matriz cheia

# ------------------------------------------------------------------ configuração base
BASE = {
    "p": 4,
    "fator_A": 1.5,
    "fator_C": 1.0,
    "epsilon": 0.25,
    "otimizador": "COBYLA",
    "max_aval": 300,
    "ponto_inicial": "uniforme_pi",
    "shots": 8192,
}


# ------------------------------------------------------------------ instâncias
def custo(W, rota):
    n = len(rota)
    return float(sum(W[rota[t]][rota[(t + 1) % n]] for t in range(n)))


def rotas_distintas(n):
    # (n-1)!/2 ciclos: começa em 0 e descarta o sentido contrário
    for p in itertools.permutations(range(1, n)):
        if len(p) > 1 and p[0] > p[-1]:
            continue
        yield [0] + list(p)


def resumo_instancia(W):
    custos = sorted((custo(W, r), r) for r in rotas_distintas(len(W)))
    return {"otimo": custos[0][0], "rota_otima": custos[0][1],
            "segunda": custos[1][0] if len(custos) > 1 else None,
            "rotas_distintas": len(custos)}


def gerar_instancia(n, semente, lado=10):
    # pontos inteiros num quadrado 10 x 10, distância euclidiana arredondada.
    # Critérios: simétrica, inteira, sem zero fora da diagonal, ótimo único com
    # diferença de pelo menos 1 para a segunda melhor rota.
    rng = np.random.default_rng(semente)
    while True:
        pts = rng.integers(0, lado + 1, (n, 2))
        W = np.rint(np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2))
        np.fill_diagonal(W, 0)
        if np.any(W[~np.eye(n, dtype=bool)] == 0):
            continue
        r = resumo_instancia(W)
        if r["segunda"] is not None and r["segunda"] - r["otimo"] >= 1:
            return W, pts


def criar_instancias(arquivo=ARQUIVO_INSTANCIAS):
    # W3 e W4 definidas para validar os modelos + 3 instâncias geradas para 4, 5 e 6 cidades
    inst = {
        "W3": {"W": [[0, 2, 3], [2, 0, 7], [3, 7, 0]], "origem": "definida"},
        "W4": {"W": [[0, 2, 3, 4], [2, 0, 7, 5], [3, 7, 0, 6], [4, 5, 6, 0]], "origem": "definida"},
    }
    for n in (4, 5, 6):
        for k in range(1, 4):
            semente = 1000 * n + k
            W, pts = gerar_instancia(n, semente)
            inst[f"G{n}_{k}"] = {"W": W.astype(int).tolist(), "pontos": pts.tolist(),
                                 "origem": f"gerada, semente {semente}"}
    for nome, d in inst.items():
        d.update(resumo_instancia(np.array(d["W"], dtype=float)))
        d["n"] = len(d["W"])
    with open(arquivo, "w", encoding="utf-8") as f:
        json.dump(inst, f, indent=1, ensure_ascii=False)
    return inst


_CACHE = {}


def carregar_instancias(arquivo=ARQUIVO_INSTANCIAS):
    if arquivo not in _CACHE:
        if not os.path.exists(arquivo):
            criar_instancias(arquivo)
        with open(arquivo, encoding="utf-8") as f:
            _CACHE[arquivo] = json.load(f)
    return _CACHE[arquivo]


def matriz(nome):
    return np.array(carregar_instancias()[nome]["W"], dtype=float)


# ------------------------------------------------------------------ cenários
CAMPOS = ["modelo", "codificacao", "initialize", "mixer", "hamiltonian", "instancia", "n", "p",
          "fator_A", "fator_C", "epsilon", "otimizador", "max_aval", "ponto_inicial",
          "shots", "semente"]


def cenario(modelo, instancia, semente, **mudancas):
    cod, ini, mx, ham, _ = MODELOS[modelo]
    c = {"modelo": modelo, "codificacao": cod, "initialize": ini, "mixer": mx, "hamiltonian": ham,
         "instancia": instancia, "n": carregar_instancias()[instancia]["n"], "semente": semente,
         **BASE}
    c.update(mudancas)
    return {k: c[k] for k in CAMPOS}


def id_cenario(c):
    texto = json.dumps({k: c[k] for k in CAMPOS}, sort_keys=True)
    return hashlib.sha1(texto.encode()).hexdigest()[:12]


def viavel(c):
    q = QUBITS[c["codificacao"]](c["n"])
    if q > LIMITE_QUBITS:
        return False
    if (c["initialize"] == "viaveis" or c["mixer"] in ("grover", "ruan")) and q > LIMITE_QUBITS_DENSO:
        return False
    return True


def variar(modelos, instancias, fator, valores, sementes=SEMENTES, **fixos):
    # um fator por vez: todo o resto fica na base
    return [cenario(m, i, s, **{fator: v}, **fixos)
            for m in modelos for i in instancias for v in valores for s in sementes]


REF = ["farhi_n2", "xy_n2"]
FIXA = ["farhi_fixa", "xy_fixa"]


def baterias():
    b = {}
    # ---- fase 1: M1 e M2, um fator por vez no W3
    b["E1_camadas"] = (1, "p", variar(REF, ["W3"], "p", [1, 2, 3, 4, 6, 8]))
    b["E2_cruzado"] = (1, "initialize/mixer", [
        cenario(m, "W3", s, initialize=ini, mixer=mx)
        for m, ini, mx in [("farhi_n2", "hadamard", "X"), ("farhi_n2", "hadamard", "XY"),
                           ("farhi_n2", "dicke", "X"), ("xy_n2", "dicke", "XY")] for s in SEMENTES])
    b["E3_penalidade"] = (1, "fator_A", variar(REF, ["W3"], "fator_A", [0.5, 1.0, 1.5, 2.0, 3.0]))
    b["E4a_otimizador"] = (1, "otimizador", variar(REF, ["W3"], "otimizador",
                                                   ["COBYLA", "Nelder-Mead", "Powell", "SPSA", "ADAM"]))
    b["E4b_avaliacoes"] = (1, "max_aval", variar(REF, ["W3"], "max_aval", [50, 100, 300, 600]))
    b["E5_ponto_inicial"] = (1, "ponto_inicial", variar(REF, ["W3"], "ponto_inicial",
                                                        ["uniforme_pi", "dominios", "incremental"]) +
                             variar(REF, ["W3"], "ponto_inicial", ["rampa", "constante"], sementes=[42]))
    b["E7_W4"] = (1, "p", variar(REF, ["W4"], "p", [1, 3, 5], sementes=SEMENTES[:3]))
    # combinações cruzadas e W4 com os mesmos valores de p da E1 (pedido na revisão de nov/2026)
    b["E2_cruzado_camadas"] = (1, "p", [
        cenario("farhi_n2", "W3", s, initialize=ini, mixer=mx, p=p)
        for ini, mx in [("hadamard", "XY"), ("dicke", "X")] for p in [1, 2, 3, 6, 8] for s in SEMENTES])
    b["E7_W4_camadas"] = (1, "p", variar(REF, ["W4"], "p", [2, 4, 6, 8], sementes=SEMENTES[:3]))

    # ---- fase 2: cidade 0 fixa contra n², mesmas condições da E1 (W3) e da E7 (W4)
    b["F2_fixa"] = (2, "p", variar(FIXA, ["W3"], "p", [1, 2, 3, 4, 6, 8]) +
                    variar(FIXA, ["W4"], "p", [1, 3, 5], sementes=SEMENTES[:3]))

    # ---- fase 3: fatores no W4 com a cidade 0 fixa (só depois de confirmar a fase 2)
    b["F3_camadas"] = (3, "p", variar(FIXA, ["W4"], "p", [1, 2, 3, 4, 6, 8]))
    b["F3_penalidade"] = (3, "fator_A", variar(FIXA, ["W4"], "fator_A", [0.5, 1.0, 1.5, 2.0, 3.0]))
    b["F3_otimizador"] = (3, "otimizador", variar(FIXA, ["W4"], "otimizador",
                                                  ["COBYLA", "Nelder-Mead", "Powell", "SPSA", "ADAM"]))
    b["F3_avaliacoes"] = (3, "max_aval", variar(FIXA, ["W4"], "max_aval", [50, 100, 300, 600]))
    b["F3_ponto_inicial"] = (3, "ponto_inicial", variar(FIXA, ["W4"], "ponto_inicial",
                                                        ["uniforme_pi", "dominios", "incremental"]) +
                             variar(FIXA, ["W4"], "ponto_inicial", ["rampa", "constante"], sementes=[42]))
    b["F3_instancias"] = (3, "instancia", variar(FIXA, ["W4", "G4_1", "G4_2", "G4_3", "G5_1", "G5_2", "G5_3"],
                                                 "p", [4], sementes=SEMENTES[:3]))
    b["F3_instancias_camadas"] = (3, "p", variar(FIXA, ["G4_1", "G4_2", "G4_3", "G5_1", "G5_2", "G5_3"],
                                                 "p", [1, 2, 3, 6, 8], sementes=SEMENTES[:3]))

    # ---- fase 4: evoluções
    # G5_1 com a cidade 0 fixa: 4 cidades por posição (com 3, anel e grafo completo são iguais)
    b["EXY_variantes"] = (4, "mixer/initialize/hamiltonian", [
        cenario("xy_fixa", "G5_1", s, mixer=mx, initialize=ini, hamiltonian=h)
        for mx in ["XY", "XY_anel", "XY_simultaneo"] for ini in ["dicke", "rota_classica"]
        for h in ["lucas", "lucas_sem_posicao"] for s in SEMENTES[:3]])
    b["ER_arestas"] = (4, "p", variar(["arestas_x", "arestas_ruan"], ["W4", "G5_1"], "p", [1, 2, 3, 4, 6]))
    b["ER_subciclo"] = (4, "instancia", variar(["arestas_x"], ["G6_1", "G6_2", "G6_3"], "p", [2, 4],
                                               sementes=SEMENTES[:3]))
    b["EG_gong"] = (4, "p", variar(["arestas_gong"], ["W4", "G5_1"], "p", [1, 2, 3, 4, 6]) +
                    variar(["arestas_gong"], ["W4"], "fator_A", [0.5, 1.0, 2.0, 3.0]))
    b["GM_grover"] = (4, "p", variar(["gm_arestas"], ["W4", "G5_1"], "p", [1, 2, 3, 4, 6]) +
                      variar(["gm_fixa"], ["W4"], "p", [1, 2, 3, 4, 6]))
    # complemento da Tabela 4 (pedido na revisão de 11/2026): M6 com cada A em todos os p e
    # M5 nas instâncias de seis cidades com p = 1, 3 e 6
    b["EG_gong_A_camadas"] = (4, "fator_A", [c for pp in [1, 2, 3, 6]
                                             for c in variar(["arestas_gong"], ["W4"], "fator_A",
                                                             [0.5, 1.0, 2.0, 3.0], p=pp)])
    b["ER_subciclo_camadas"] = (4, "p", variar(["arestas_x"], ["G6_1", "G6_2", "G6_3"], "p", [1, 3, 6],
                                               sementes=SEMENTES[:3]))
    b["WS_warm_start"] = (4, "epsilon", [
        cenario("ws_arestas", i, s, epsilon=e, p=p)
        for i in ["W4", "G5_1"] for e in [0.0, 0.1, 0.25, 0.5] for p in [1, 2, 4] for s in SEMENTES])
    return b


def todos_os_cenarios(fases=(1, 2, 3, 4)):
    # tabela com uma linha por cenário único e a lista de baterias em que ele aparece
    linhas = {}
    for nome, (fase, fator, lista) in baterias().items():
        if fase not in fases:
            continue
        for c in lista:
            if not viavel(c):
                continue
            k = id_cenario(c)
            if k not in linhas:
                linhas[k] = {"id": k, **c, "fase": fase, "baterias": []}
            linhas[k]["baterias"].append(nome)
            linhas[k]["fase"] = min(linhas[k]["fase"], fase)
    return list(linhas.values())


def resumo(fases=(1, 2, 3, 4), estimar=None):
    # quantas execuções por bateria (e tempo estimado, se passar a função de estimativa)
    import pandas as pd
    linhas, vistos = [], set()
    for nome, (fase, fator, lista) in baterias().items():
        if fase not in fases:
            continue
        ok = [c for c in lista if viavel(c)]
        novos = [c for c in ok if id_cenario(c) not in vistos]
        vistos |= {id_cenario(c) for c in ok}
        linha = {"fase": fase, "bateria": nome, "varia": fator, "execuções": len(ok),
                 "novas": len(novos), "descartadas (qubits)": len(lista) - len(ok)}
        if estimar is not None:
            linha["tempo estimado (h)"] = round(sum(estimar(c) for c in novos) / 3600, 2)
        linhas.append(linha)
    df = pd.DataFrame(linhas)
    total = {k: df[k].sum() for k in df.columns if k not in ("fase", "bateria", "varia")}
    df = pd.concat([df, pd.DataFrame([{**total, "fase": "", "bateria": "total", "varia": ""}])],
                   ignore_index=True)
    for k in ("execuções", "novas", "descartadas (qubits)"):
        df[k] = df[k].astype(int)
    return df
