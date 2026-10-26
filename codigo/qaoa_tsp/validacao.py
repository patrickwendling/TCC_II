# Conferência dos resultados contra a teoria. Cada função devolve uma tabela pequena
# que responde a uma pergunta: os valores medidos fazem sentido com o que se espera
# do algoritmo, da codificação e da amostragem?
#
# Usado no notebook de evolução (bloco "Validação dos resultados").

import math

import numpy as np
import pandas as pd
from qiskit.quantum_info import Statevector
from scipy.stats import binom

from .analise import carregar, agregar, so_base, METRICAS
from .cenarios import carregar_instancias
from .execucao import arquivos, montar_modelo


def _energia(opt, gammas, betas):
    psi = Statevector(opt._build_circuit(gammas, betas))
    return float(psi.expectation_value(opt.hamiltonian).real) + opt.constante_energia()


# ------------------------------------------------------------------ amostragem
def shots_contra_exato(df):
    # a fração medida nos shots tem que ser compatível com a probabilidade exata do vetor de
    # estado (binomial). Devolve as execuções em que a diferença passa de 3 desvios e a chance
    # binomial de ver aquilo (se for muito pequena, tem erro na amostragem ou na decodificação)
    p = df["prob_otima_exata"].clip(0, 1)
    dp = np.sqrt(p * (1 - p) / df["shots"])
    z = (df["prob_otima"] - p) / dp.replace(0, np.nan)
    fora = df[z.abs() > 3].copy()
    k = (fora["prob_otima"] * fora["shots"]).round()
    fora["esperado"] = fora["prob_otima_exata"] * fora["shots"]
    fora["contagem"] = k
    fora["p_binomial"] = [binom.sf(kk - 1, n, pp) if kk > pp * n else binom.cdf(kk, n, pp)
                          for kk, n, pp in zip(k, fora["shots"], fora["prob_otima_exata"])]
    resumo = {"execucoes": len(df), "acima_de_3_desvios": len(fora),
              "fracao": len(fora) / len(df), "esperado_normal": 0.0027}
    return resumo, fora[["modelo", "instancia", "p", "contagem", "esperado", "p_binomial"]]


def reamostragem_contra_binomial(pasta=None):
    # E6: o desvio da P(ótima) amostrada em torno da exata deve seguir sqrt(p(1-p)/shots)
    arq = arquivos(pasta) if pasta else arquivos()
    r = pd.read_csv(arq["reamostragem"])
    e = pd.read_csv(arq["execucoes"]).set_index("id")
    r["exata"] = r["id_origem"].map(e["prob_otima_exata"])
    r["desvio_obs"] = r["prob_otima"] - r["exata"]
    out = []
    for (m, s), g in r.groupby(["modelo", "shots"]):
        out.append({"modelo": m, "shots": s, "desvio_observado": g["desvio_obs"].std(),
                    "desvio_teorico": math.sqrt((g["exata"] * (1 - g["exata"])).mean() / s)})
    return pd.DataFrame(out)


# ------------------------------------------------------------------ linhas de base
def acaso(instancias=None):
    # probabilidade de acertar sorteando: no espaço todo (Hadamard) e no subespaço que o
    # estado inicial e o mixer preservam (Dicke + XY: uma cidade por posição)
    inst = instancias or carregar_instancias()
    linhas = []
    for nome, d in inst.items():
        n, rotas = d["n"], d["rotas_distintas"]
        otimas = 1                                      # ótimo único nas geradas; W3/W4 também
        for cod, q, sub, val in [
            ("n2", n * n, n ** n, math.factorial(n)),
            ("fixa", (n - 1) ** 2, (n - 1) ** (n - 1), math.factorial(n - 1)),
            ("arestas", n * (n - 1) // 2, None, rotas)]:
            if q > 16:
                continue
            por_rota = val // rotas                     # quantas cadeias representam a mesma rota
            linhas.append({"instancia": nome, "codificacao": cod, "qubits": q,
                           "validas_espaco": val / 2 ** q, "otima_espaco": otimas * por_rota / 2 ** q,
                           "validas_subespaco": val / sub if sub else np.nan,
                           "otima_subespaco": otimas * por_rota / sub if sub else np.nan,
                           "otima_entre_validas": 1 / rotas})
    return pd.DataFrame(linhas)


# ------------------------------------------------------------------ otimização
def energia_inicial_e_final(df):
    # <C> no estado inicial (ângulos zero) contra o menor <C> médio obtido, por modelo e
    # instância: o otimizador tem que ter descido
    agg = so_base(agregar(df, METRICAS + ["custo_esperado"]))
    linhas = []
    for (m, i), g in agg.groupby(["modelo", "instancia"]):
        c = {**g.iloc[0].to_dict(), "semente": 42, "p": 1}
        opt = montar_modelo(c)
        melhor = g.loc[g["custo_esperado_media"].idxmin()]
        linhas.append({"modelo": m, "instancia": i, "C_inicial": _energia(opt, [0.0], [0.0]),
                       "C_final": melhor["custo_esperado_media"], "p": int(melhor["p"]),
                       "otimo": carregar_instancias()[i]["otimo"]})
    return pd.DataFrame(linhas)


# formulações que só funcionam junto com o mixer: o mínimo só interessa dentro do subespaço
# que o mixer preserva (rotas válidas no Grover/Ruan; uma cidade por posição no XY)
SO_NO_SUBESPACO = {"custo": "rotas válidas", "lucas_sem_posicao": "uma cidade por posição"}


def _subespaco(opt, nome):
    if nome == "custo":
        return np.array(opt.indices_validos())
    grupos = opt.grupos_posicao()
    ks = np.arange(2 ** opt.n_qubits)
    ok = np.ones(len(ks), dtype=bool)
    for g in grupos:
        ok &= sum((ks >> q) & 1 for _, q in g) == 1
    return ks[ok]


def minimo_do_hamiltoniano(df):
    # para cada formulação e cada A usado: o estado de menor energia é uma rota? É a ótima?
    # "folga" = (menor energia entre as rotas) - (menor energia geral); se for positiva, existe
    # cadeia inválida abaixo da rota ótima e o mínimo do Hamiltoniano não resolve o TSP.
    linhas = []
    chaves = ["codificacao", "instancia", "hamiltonian", "fator_A"]
    for k, g in df.groupby(chaves):
        c = g.iloc[0].to_dict()
        opt = montar_modelo({**c, "p": 1})
        d = opt.diagonal()
        dominio = _subespaco(opt, k[2]) if k[2] in SO_NO_SUBESPACO else np.arange(len(d))
        validos = opt.indices_validos()
        k_min = int(dominio[np.argmin(d[dominio])])
        rota = opt.decodificar(k_min)
        otimo = carregar_instancias()[c["instancia"]]["otimo"]
        linhas.append({**dict(zip(chaves, k)), "busca": SO_NO_SUBESPACO.get(k[2], "espaço todo"),
                       "minimo_e_rota": rota is not None,
                       "minimo_e_otima": rota is not None and abs(opt.custo_rota(rota) - otimo) < 1e-9,
                       "folga": float(d[validos].min() - d[dominio].min())})
    return pd.DataFrame(linhas)


# ------------------------------------------------------------------ equivalências exatas
def mesma_evolucao(c1, c2, p=2, n=3, inverter_beta=False, semente=0):
    # dois modelos que a teoria diz serem o mesmo circuito (a menos de fase global ou do sinal
    # de beta) têm que dar o mesmo estado e o mesmo custo esperado em ângulos quaisquer
    m1, m2 = montar_modelo({**c1, "p": p}), montar_modelo({**c2, "p": p})
    rng = np.random.default_rng(semente)
    out = []
    for _ in range(n):
        g, b = rng.uniform(-1, 1, p), rng.uniform(-2, 2, p)
        s1 = Statevector(m1._build_circuit(g, b))
        s2 = Statevector(m2._build_circuit(g, -b if inverter_beta else b))
        out.append({"fidelidade": abs(np.vdot(s1.data, s2.data)) ** 2,
                    "C1": float(s1.expectation_value(m1.hamiltonian).real) + m1.constante_energia(),
                    "C2": float(s2.expectation_value(m2.hamiltonian).real) + m2.constante_energia()})
    return pd.DataFrame(out)


def divergencia_do_otimizador(id1, id2, pasta=None):
    # com Hamiltonianos que só diferem por uma constante, o COBYLA percorre o mesmo caminho até
    # o arredondamento separar os dois: devolve a diferença constante e a avaliação em que
    # eles se separam
    arq = arquivos(pasta) if pasta else arquivos()
    h1 = np.load(f"{arq['brutos']}/{id1}.npz")["historico"]
    h2 = np.load(f"{arq['brutos']}/{id2}.npz")["historico"]
    n = min(len(h1), len(h2))
    d = h1[:n] - h2[:n]
    sep = np.flatnonzero(np.abs(d - d[0]) > 1e-6)
    return {"diferenca_constante": float(d[0]), "separam_na_avaliacao": int(sep[0]) if len(sep) else None}


# ------------------------------------------------------------------ circuito
def portas_por_camada(df):
    # CNOTs crescem linearmente com p; a parte do custo tem que bater com 2 CNOTs por termo
    # ZZ e 2(k-1) por termo de ordem k; o resto por camada é o mixer
    d = df[df["portas_2q"].notna()]
    linhas = []
    for k, g in d.groupby(["modelo", "instancia", "initialize", "mixer", "hamiltonian"]):
        g = g.groupby("p")["portas_2q"].first()
        if len(g) < 2:
            continue
        a, b = np.polyfit(g.index, g.values, 1)
        c = d[(d["modelo"] == k[0]) & (d["instancia"] == k[1]) & (d["mixer"] == k[3])].iloc[0].to_dict()
        opt = montar_modelo({**c, "p": 1})
        custo = 2 * len(opt.quadratic_terms) + sum(2 * (len(q) - 1) for q, _ in opt.termos_altos)
        linhas.append({"modelo": k[0], "instancia": k[1], "cx_por_camada": round(a, 6),
                       "cx_fixo": round(b, 6), "cx_custo_teorico": custo,
                       "cx_mixer": round(a - custo, 6),
                       "linear": bool(np.allclose(np.polyval([a, b], g.index), g.values))})
    return pd.DataFrame(linhas)


# ------------------------------------------------------------------ subciclos
def subciclos_amostrados(df, bateria="ER_subciclo", pasta=None):
    # entre as cadeias com grau 2 em todas as cidades, quantas são subciclos (dois triângulos)?
    arq = arquivos(pasta) if pasta else arquivos()
    linhas = []
    for _, r in df[df["baterias"].fillna("").str.contains(bateria)].iterrows():
        opt = montar_modelo(r.to_dict())
        z = np.load(f"{arq['brutos']}/{r['id']}.npz")
        grau2 = sub = 0
        for k, v in zip(z["contagens_k"], z["contagens_v"]):
            grau = np.zeros(opt.n_cidades, int)
            for q, (i, j) in enumerate(opt.arestas):
                if (int(k) >> q) & 1:
                    grau[i] += 1
                    grau[j] += 1
            if np.all(grau == 2):
                grau2 += v
                sub += int(opt.decodificar(int(k)) is None) * v
        linhas.append({"instancia": r["instancia"], "p": r["p"], "semente": r["semente"],
                       "grau_2": grau2, "subciclos": sub, "rotas": grau2 - sub})
    out = pd.DataFrame(linhas)
    n = opt.n_cidades
    rotas = math.factorial(n - 1) // 2
    pares_triangulos = math.comb(n, 3) // 2 if n == 6 else 0
    return out, pares_triangulos / (rotas + pares_triangulos)


# ------------------------------------------------------------------ warm start
def warm_start_inicial(df):
    # P(rota da relaxação arredondada) no estado inicial do WS-QAOA, para cada epsilon,
    # contra a P(ótima) final (a relaxação arredondada já é a rota ótima nessas instâncias)
    linhas = []
    for inst, g in df[df["modelo"] == "ws_arestas"].groupby("instancia"):
        opt = montar_modelo(g.iloc[0].to_dict())
        r = opt.relaxacao()
        alvo = [q for q, v in enumerate(r) if v > 0.5]
        for eps in sorted(g["epsilon"].unique()):
            c = np.clip(r, eps, 1 - eps)
            p0 = float(np.prod([c[q] if q in alvo else 1 - c[q] for q in range(len(r))]))
            fin = g[g["epsilon"] == eps].groupby("p")["prob_otima"].mean()
            linhas.append({"instancia": inst, "epsilon": eps, "P_inicial": p0,
                           **{f"P_final_p{int(k)}": v for k, v in fin.items()}})
    return pd.DataFrame(linhas)
