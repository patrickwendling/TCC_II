# Gráficos do artigo, gerados a partir de experimentos/resultados/execucoes.csv.
# Saem em PDF (vetorial) na pasta artigo/images, com a fonte Times do artigo.
#
# Uso, de dentro da pasta codigo:
#   python -m qaoa_tsp.figuras

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as tk

from .analise import carregar, agregar, so_base

PASTA_FIG = os.path.join(os.path.dirname(__file__), "..", "..", "artigo", "images")

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["TeX Gyre Termes", "Nimbus Roman", "Times New Roman"],
    "mathtext.fontset": "stix", "font.size": 10, "axes.titlesize": 10, "legend.fontsize": 9,
    "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
})
AZUL, LARANJA, VERDE, ROXO, CINZA, MARROM = "#1f5fa8", "#d9661f", "#2e8b57", "#7b3fa0", "#777777", "#8c5a2b"
virgula = tk.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ","))


def _serie(agg, modelo, inst):
    return agg[(agg["modelo"] == modelo) & (agg["instancia"] == inst)].sort_values("p")


def _linha(ax, g, col, cor, marca, rotulo):
    m, d = 100 * g[col + "_media"], 100 * g[col + "_desvio"].fillna(0)
    ax.plot(g["p"], m, color=cor, marker=marca, lw=1.6, ms=5, label=rotulo)
    ax.fill_between(g["p"], (m - d).clip(lower=0), (m + d).clip(upper=100), color=cor, alpha=0.15, lw=0)


def _referencia(ax, y, texto, x_texto, ha="left", abaixo=False):
    ax.axhline(y, color=CINZA, ls="--", lw=1)
    ax.text(x_texto, y - 1.5 if abaixo else y + 1.5, texto, color=CINZA, fontsize=8.5,
            va="top" if abaixo else "bottom", ha=ha)


def camadas_w3(agg, saida):
    # Experimento 2: rotas válidas no W3 em função de p, nas duas codificações por posições
    fig, eixos = plt.subplots(1, 2, figsize=(6.3, 3.1), sharey=True)
    paineis = [("Posições, $n^2$ (9 $\\mathit{qubits}$)", "farhi_n2", "xy_n2", "M1", "M2", 6 / 512, 6 / 27),
               ("Cidade 0 fixa, $(n-1)^2$ (4 $\\mathit{qubits}$)", "farhi_fixa", "xy_fixa", "M3", "M4", 2 / 16, 2 / 4)]
    for ax, (titulo, mx, mxy, nx, nxy, acaso, sub) in zip(eixos, paineis):
        _linha(ax, _serie(agg, mxy, "W3"), "taxa_validas", LARANJA, "s", "Dicke + XY (M2 e M4)")
        _linha(ax, _serie(agg, mx, "W3"), "taxa_validas", AZUL, "o", "Hadamard + X (M1 e M3)")
        _referencia(ax, 100 * sub, f"sorteio no subespaço ({100 * sub:.1f}%)".replace(".", ","), 8.2, "right", True)
        _referencia(ax, 100 * acaso, f"sorteio entre todas ({100 * acaso:.1f}%)".replace(".", ","), 8.2, "right",
                    abaixo=100 * acaso > 5)
        ax.set_title(titulo)
        ax.set_xlabel("Número de camadas $p$")
        ax.set_xticks([1, 2, 3, 4, 6, 8])
        ax.set_ylim(0, 105)
        ax.yaxis.set_major_formatter(virgula)
        ax.grid(axis="y", alpha=0.3)
    eixos[0].set_ylabel("Rotas válidas medidas (%)")
    h, l = eixos[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(saida)
    plt.close(fig)


def camadas_g5(agg, saida):
    # Experimento 4: P(rota ótima) no G5,1 em função de p, codificação por arestas
    fig, ax = plt.subplots(figsize=(6.3, 2.75))
    for modelo, cor, marca, rotulo in [("arestas_ruan", VERDE, "s", "M7: troca de arestas"),
                                       ("gm_arestas", ROXO, "D", "M8: Grover"),
                                       ("arestas_x", AZUL, "o", "M5: X com penalidades"),
                                       ("arestas_gong", MARROM, "v", "M6: penalidade de Gong")]:
        _linha(ax, _serie(agg, modelo, "G5_1"), "prob_otima", cor, marca, rotulo)
    _referencia(ax, 100 / 12, "sorteio entre as 12 rotas (8,3%)", 4.55)
    ax.text(6, 2.5, "M5 e M6 abaixo de 1%", color=CINZA, fontsize=8.5, ha="right")
    ax.set_xlabel("Número de camadas $p$")
    ax.set_ylabel("Probabilidade da rota ótima (%)")
    ax.set_xticks([1, 2, 3, 4, 6])
    ax.set_ylim(0, 85)
    ax.yaxis.set_major_formatter(virgula)
    ax.grid(axis="y", alpha=0.3)
    ax.legend(loc="upper left", frameon=False, ncol=2)
    fig.tight_layout()
    fig.savefig(saida)
    plt.close(fig)


def comparacao_g5(agg, saida):
    # Experimento 7: melhor p de cada modelo no G5,1, barras horizontais
    nomes = {"arestas_ruan": "M7: troca de arestas", "gm_arestas": "M8: Grover",
             "ws_arestas": "M10: WS-QAOA", "xy_fixa": "M4: XY-QAOA, cidade fixa",
             "arestas_x": "M5: X com penalidades", "arestas_gong": "M6: penalidade de Gong",
             "farhi_fixa": "M3: QAOA, cidade fixa"}
    sub = agg[agg["instancia"] == "G5_1"]
    melhor = sub.loc[sub.groupby("modelo")["prob_otima_media"].idxmax()]
    melhor = melhor[melhor["modelo"].isin(nomes)].sort_values("prob_otima_media")
    fig, ax = plt.subplots(figsize=(6.3, 3.0))
    y = range(len(melhor))
    v, d = 100 * melhor["prob_otima_media"], 100 * melhor["prob_otima_desvio"].fillna(0)
    ax.barh(list(y), v, xerr=d, color="#9bb7d4", edgecolor=AZUL, capsize=3, height=0.6)
    for yi, vi, di, p in zip(y, v, d, melhor["p"]):
        ax.text(vi + di + 1.2, yi, f"{vi:.1f}%  ($p$ = {int(p)})".replace(".", ","), va="center", fontsize=8.5)
    ax.set_yticks(list(y))
    ax.set_yticklabels([nomes[m] for m in melhor["modelo"]])
    ax.axvline(100 / 12, color=CINZA, ls="--", lw=1)
    ax.text(100 / 12 + 0.8, -0.45, "sorteio entre as 12 rotas (8,3%)", color=CINZA, fontsize=8, va="center")
    ax.set_xlabel("Probabilidade da rota ótima (%), melhor $p$ de cada modelo")
    ax.set_xlim(0, 95)
    ax.xaxis.set_major_formatter(virgula)
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(saida)
    plt.close(fig)


def gerar(pasta=PASTA_FIG):
    os.makedirs(pasta, exist_ok=True)
    agg = so_base(agregar(carregar()))
    saidas = {"res_w3_camadas.pdf": camadas_w3, "res_g5_camadas.pdf": camadas_g5,
              "res_g5_comparacao.pdf": comparacao_g5}
    for nome, f in saidas.items():
        f(agg, os.path.join(pasta, nome))
    return list(saidas)


if __name__ == "__main__":
    print(gerar())
