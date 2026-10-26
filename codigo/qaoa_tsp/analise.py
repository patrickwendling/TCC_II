# Análise dos resultados: junta as execuções, tira média e desvio nas sementes e
# monta uma tabela por bateria (e a comparação final entre os modelos).
#
# Saídas em experimentos/resultados/:
#   tabelas/<bateria>.csv   tabela completa (todas as métricas, média e desvio)
#   tabelas/<bateria>.md    versão resumida para conferir
#   tabelas/<bateria>.tex   quadro no formato do artigo (métricas principais)
#   graficos/*.png          P(ótima) e taxa de válidas por camada, convergência
#
# Cada bateria varia um fator só, então a tabela tem uma linha por valor do fator
# e uma coluna por métrica, separada por modelo. Assim o número de combinações
# não vira uma tabela única impossível de ler.

import os

import numpy as np
import pandas as pd

from .cenarios import CAMPOS, MODELOS, baterias
from .execucao import PASTA_RESULTADOS, arquivos

METRICAS = ["taxa_validas", "prob_otima", "prob_otima_exata", "taxa_aproximacao", "taxa_aproximacao_media",
            "rotas_unicas", "erro_relativo", "nfev", "tempo_otimizacao_s", "profundidade", "portas_2q"]

# o que vai para o quadro do artigo (o resto fica no csv)
METRICAS_QUADRO = {"taxa_validas": "Válidas (\\%)", "prob_otima": "P(ótima) (\\%)",
                   "taxa_aproximacao_media": "Aprox. média", "nfev": "Avaliações",
                   "tempo_otimizacao_s": "Tempo (s)"}
NOMES = {"modelo": "Modelo", "instancia": "Instância", "p": "$p$", "fator_A": "$A/\\max(W)$",
         "otimizador": "Otimizador", "max_aval": "Avaliações máx.", "ponto_inicial": "Ponto inicial",
         "initialize": "Estado inicial", "mixer": "\\textit{Mixer}", "hamiltonian": "Hamiltoniano",
         "epsilon": "$\\varepsilon$"}
PERCENTUAIS = {"taxa_validas", "prob_otima", "prob_otima_exata", "prob_valida_exata"}


def carregar(pasta=PASTA_RESULTADOS):
    arq = arquivos(pasta)
    if not os.path.exists(arq["execucoes"]):
        return pd.DataFrame()
    df = pd.read_csv(arq["execucoes"])
    cen = pd.read_csv(arq["cenarios"])[["id", "baterias", "fase"]]
    return df.merge(cen, on="id", how="left")


def agregar(df, metricas=METRICAS):
    # média, desvio e número de sementes para cada combinação de parâmetros
    chaves = [c for c in CAMPOS if c != "semente"]
    g = df.groupby(chaves, dropna=False)[metricas]
    out = g.mean().add_suffix("_media").join(g.std().add_suffix("_desvio")).join(g.size().rename("n_sementes"))
    return out.reset_index()


# configuração base de cada modelo (o que não é fator de nenhuma bateria)
BASE_FILTRO = {"otimizador": "COBYLA", "ponto_inicial": "uniforme_pi", "max_aval": 300,
               "fator_A": 1.5, "fator_C": 1.0, "epsilon": 0.25, "shots": 8192}


def so_base(agg):
    # linhas na configuração base (cada modelo com o seu estado inicial, mixer e Hamiltoniano)
    ok = np.ones(len(agg), dtype=bool)
    for k, v in BASE_FILTRO.items():
        ok &= agg[k] == v
    padrao = agg.apply(lambda r: (r["initialize"], r["mixer"], r["hamiltonian"]) == MODELOS[r["modelo"]][1:4],
                       axis=1)
    return agg[ok & padrao]


def tabela_bateria(df, nome):
    # devolve (tabela, colunas que identificam a linha); tabela vazia se a bateria não rodou
    sub = df[df["baterias"].fillna("").str.split(";").apply(lambda b: nome in b)]
    if sub.empty:
        return pd.DataFrame(), []
    agg = agregar(sub)
    # além de modelo e instância, entram as colunas que mudam dentro da bateria (o fator)
    variam = [c for c in CAMPOS if c not in ("semente", "modelo", "instancia", "codificacao", "n")
              and agg[c].nunique(dropna=False) > 1]
    ordem = ["modelo", "instancia"] + variam
    return agg.sort_values(ordem).reset_index(drop=True), ordem


def _fmt(media, desvio, metrica):
    if pd.isna(media):
        return "--"
    f = 100 if metrica in PERCENTUAIS else 1
    casas = 1 if metrica in PERCENTUAIS else 2 if metrica.startswith("tempo") else 0 if metrica == "nfev" else 3
    texto = f"{media * f:.{casas}f}".replace(".", ",")
    if not pd.isna(desvio):
        texto += f" $\\pm$ {desvio * f:.{casas}f}".replace(".", ",")
    return texto


def _celula(v):
    if isinstance(v, float):
        v = f"{v:g}".replace(".", ",")
    return str(v).replace("_", "\\_")


def quadro_latex(tab, ordem, nome, legenda=None):
    # quadro no formato do artigo (\begin{quadro}, colunas L/C, fonte alinhada ao quadro)
    linhas = []
    for _, r in tab.iterrows():
        valores = [_celula(r[c]) for c in ordem]
        valores += [_fmt(r[m + "_media"], r[m + "_desvio"], m) for m in METRICAS_QUADRO]
        linhas.append(" & ".join(valores) + " \\\\ \\hline")
    cab = " & ".join([f"\\textbf{{{NOMES.get(c, c)}}}" for c in ordem] +
                     [f"\\textbf{{{v}}}" for v in METRICAS_QUADRO.values()]) + " \\\\ \\hline"
    spec = "|" + "|".join(["L{1.6cm}"] * len(ordem) + ["C{1.5cm}"] * len(METRICAS_QUADRO)) + "|"
    return "\n".join([
        "\\begin{quadro}[htb!]",
        f"\\caption{{{legenda or 'Resultados da bateria ' + nome.replace('_', ' ')}}}",
        f"\\label{{quad:{nome.lower()}}}",
        "\\centering", "\\scriptsize",
        "\\sbox{\\figbox}{%", "\\renewcommand{\\arraystretch}{1.4}%",
        f"\\begin{{tabular}}{{{spec}}}", "\\hline", cab, *linhas, "\\end{tabular}}%",
        "\\begin{minipage}{\\wd\\figbox}", "\\usebox{\\figbox}\\par\\smallskip",
        "\\fonte{Elaborado pelo autor.}", "\\end{minipage}", "\\end{quadro}", "\\FloatBarrier"])


def comparacao_final(df, instancia="W4"):
    # melhor p de cada modelo (maior P(ótima) média) na instância escolhida
    sub = df[df["instancia"] == instancia]
    if sub.empty:
        return pd.DataFrame()
    agg = so_base(agregar(sub))              # só a configuração base de cada modelo; varia p
    if agg.empty:
        return pd.DataFrame()
    melhor = agg.loc[agg.groupby("modelo")["prob_otima_media"].idxmax()].copy()
    melhor["trabalho"] = melhor["modelo"].map(lambda m: MODELOS[m][4])
    cols = ["modelo", "trabalho", "codificacao", "p"] + [m + "_media" for m in METRICAS] + ["n_sementes"]
    return melhor[cols].sort_values("prob_otima_media", ascending=False).reset_index(drop=True)


def graficos(df, pasta=PASTA_RESULTADOS):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pasta_g = os.path.join(pasta, "graficos")
    os.makedirs(pasta_g, exist_ok=True)
    feitos = []
    agg = agregar(df)
    for inst in sorted(agg["instancia"].unique()):
        sub = so_base(agg[agg["instancia"] == inst])
        if sub.empty or sub["p"].nunique() < 2:
            continue
        fig, eixos = plt.subplots(1, 2, figsize=(10, 3.5))
        for modelo, g in sub.groupby("modelo"):
            if g["p"].nunique() < 2:
                continue
            g = g.sort_values("p")
            for eixo, m in zip(eixos, ["prob_otima", "taxa_validas"]):
                eixo.errorbar(g["p"], 100 * g[m + "_media"], yerr=100 * g[m + "_desvio"].fillna(0),
                              marker="o", capsize=3, label=modelo)
        for eixo, t in zip(eixos, ["P(rota ótima) (%)", "Amostras válidas (%)"]):
            eixo.set_xlabel("camadas p"); eixo.set_ylabel(t); eixo.grid(alpha=.3)
        eixos[0].legend(fontsize=8)
        fig.suptitle(f"Instância {inst}")
        arq = os.path.join(pasta_g, f"camadas_{inst}.png")
        fig.tight_layout(); fig.savefig(arq, dpi=150); plt.close(fig)
        feitos.append(arq)
    return feitos


def convergencia(ids, pasta=PASTA_RESULTADOS, rotulos=None):
    # curva de energia por avaliação, a partir dos históricos guardados
    import matplotlib.pyplot as plt
    fig, eixo = plt.subplots(figsize=(6, 3.5))
    for i, k in enumerate(ids):
        h = np.load(os.path.join(arquivos(pasta)["brutos"], k + ".npz"))["historico"]
        eixo.plot(h, label=(rotulos[i] if rotulos else k), lw=1)
    eixo.set_xlabel("avaliação"); eixo.set_ylabel("<H>"); eixo.grid(alpha=.3); eixo.legend(fontsize=7)
    return fig


def relatorio(pasta=PASTA_RESULTADOS):
    # gera todas as tabelas e gráficos com o que já foi rodado
    df = carregar(pasta)
    if df.empty:
        print("nenhum resultado ainda")
        return []
    pasta_t = os.path.join(pasta, "tabelas")
    os.makedirs(pasta_t, exist_ok=True)
    gerados = []
    for nome in baterias():
        tab, ordem = tabela_bateria(df, nome)
        if tab.empty:
            continue
        base = os.path.join(pasta_t, nome)
        tab.to_csv(base + ".csv", index=False)
        resumo = tab[ordem + [m + "_media" for m in METRICAS_QUADRO] + ["n_sementes"]]
        with open(base + ".md", "w", encoding="utf-8") as f:
            f.write(resumo.to_markdown(index=False, floatfmt=".3f"))
        with open(base + ".tex", "w", encoding="utf-8") as f:
            f.write(quadro_latex(tab, ordem, nome))
        gerados += [base + ".csv", base + ".md", base + ".tex"]
    final = comparacao_final(df)
    if not final.empty:
        final.to_csv(os.path.join(pasta_t, "comparacao_final.csv"), index=False)
        gerados.append(os.path.join(pasta_t, "comparacao_final.csv"))
    gerados += graficos(df, pasta)
    return gerados
