# Outras codificações do TSP, como subclasses de QAOATSP. O fluxo (circuito,
# optimize, get_solution) é o mesmo; muda só como a rota vira qubits.
#
#   QAOATSPPosicaoFixa  Lucas (2014) com a cidade 0 fixa na posição 0: (n-1)² qubits.
#   QAOATSPArestas      um qubit por aresta (Ruan et al., 2020): n(n-1)/2 qubits.

import itertools

import numpy as np
from scipy.optimize import linprog, minimize

from .modelo import QAOATSP
from .polinomio import Polinomio


def processar_generico(modelo, counts):
    # mesmo formato de processar_e_filtrar_resultados, usando modelo.decodificar
    solucoes_validas = []
    total_shots = sum(counts.values())
    shots_validos = 0
    for bitstring, count in counts.items():
        rota = modelo.decodificar(int(bitstring, 2))      # bit q do índice = qubit q
        if rota is None:
            continue
        shots_validos += count
        solucoes_validas.append({
            'bitstring': bitstring,
            'rota': rota,
            'custo': modelo.custo_rota(rota),
            'contagens': count,
            'probabilidade': (count / total_shots) * 100
        })
    solucoes_validas.sort(key=lambda x: (x['custo'], -x['contagens']))
    return solucoes_validas, (shots_validos / total_shots) * 100


class QAOATSPPosicaoFixa(QAOATSP):
    codificacao = "fixa"

    def _numero_qubits(self):
        return (self.n_cidades - 1) ** 2

    def idx(self, cidade, posicao):
        # só cidades 1..n-1 e posições 1..n-1 viram qubits
        return (cidade - 1) * (self.n_cidades - 1) + (posicao - 1)

    @property
    def qubit_de(self):
        n = self.n_cidades
        return {("x", i, t): self.idx(i, t) for i in range(1, n) for t in range(1, n)}

    def grupos_posicao(self):
        n = self.n_cidades
        return [[(c, self.idx(c, t)) for c in range(1, n)] for t in range(1, n)]

    def polinomio(self, nome):
        # o mesmo polinômio de Lucas, trocando as variáveis da cidade 0 e da posição 0
        # pelos valores fixos (x_00 = 1, o resto da linha e da coluna = 0)
        n = self.n_cidades
        fixos = {("x", 0, 0): 1}
        fixos.update({("x", 0, t): 0 for t in range(1, n)})
        fixos.update({("x", i, 0): 0 for i in range(1, n)})
        return super().polinomio(nome).fixar(fixos).limpo()

    def indice_rota(self, rota):
        k = rota.index(0)
        rota = rota[k:] + rota[:k]                 # começa na cidade 0
        return sum(1 << self.idx(cidade, t) for t, cidade in enumerate(rota) if t > 0)

    def decodificar(self, k):
        n = self.n_cidades
        m = np.array([(k >> self.idx(i, t)) & 1 for i in range(1, n) for t in range(1, n)]).reshape(n - 1, n - 1)
        if np.all(m.sum(axis=1) == 1) and np.all(m.sum(axis=0) == 1):
            return [0] + [int(np.argmax(m[:, t])) + 1 for t in range(n - 1)]
        return None

    def processar(self, counts):
        return processar_generico(self, counts)

    def indices_validos(self):
        n = self.n_cidades
        return [self.indice_rota([0] + list(p)) for p in itertools.permutations(range(1, n))]


class QAOATSPArestas(QAOATSP):
    codificacao = "arestas"

    def __init__(self, p_layers, distance, configuration, seed=42, penalidade=True):
        n = len(distance)
        self.arestas = [(u, v) for u in range(n) for v in range(u + 1, n)]
        self._q_aresta = {e: q for q, e in enumerate(self.arestas)}
        configuration = {**configuration, 'hamiltonian': configuration.get('hamiltonian', 'arestas')}
        super().__init__(p_layers, distance, configuration, seed, penalidade)

    def _numero_qubits(self):
        return len(self.arestas)

    def idx_aresta(self, u, v):
        return self._q_aresta[(min(u, v), max(u, v))]

    def idx(self, cidade, posicao):
        raise ValueError("na codificação por arestas não existe (cidade, posição)")

    @property
    def qubit_de(self):
        return {("e", u, v): q for (u, v), q in self._q_aresta.items()}

    def grupos_posicao(self):
        raise ValueError("Dicke e XY dependem de posições; não se aplicam à codificação por arestas")

    @staticmethod
    def ciclos(vertices):
        # todos os ciclos Hamiltonianos de um conjunto de vértices, como listas de arestas
        v0, resto = vertices[0], vertices[1:]
        for p in itertools.permutations(resto):
            if len(p) > 1 and p[0] > p[-1]:
                continue                            # o mesmo ciclo no outro sentido
            seq = (v0,) + p
            yield [tuple(sorted((seq[i], seq[(i + 1) % len(seq)]))) for i in range(len(seq))]

    def polinomio(self, nome):
        n = self.n_cidades
        x = {e: Polinomio.variavel(("e",) + e) for e in self.arestas}
        poli = Polinomio()
        for (u, v) in self.arestas:                                   # custo da rota
            poli = poli + self.B * self.W[u][v] * x[(u, v)]
        if nome == "arestas":
            for v in range(n):                                        # grau 2 em cada cidade
                grau = sum((x[e] for e in self.arestas if v in e), Polinomio())
                poli = poli + self.A * (grau - 2).quadrado()
            # subciclo (Dantzig, Fulkerson e Johnson, 1954): para S com 3 <= |S| <= n/2,
            # soma das arestas dentro de S <= |S| - 1. Com o grau 2 imposto, só é violada
            # quando S tem um ciclo fechado, então a penalidade é C x (produto das arestas
            # de cada ciclo de S). Para n <= 5 não existe subciclo e o termo some.
            for tam in range(3, n // 2 + 1):
                for S in itertools.combinations(range(n), tam):
                    for ciclo in self.ciclos(S):
                        termo = Polinomio.constante(self.C)
                        for e in ciclo:
                            termo = termo * x[e]
                        poli = poli + termo
        elif nome == "arestas_gong":
            # Gong et al. (2022): penalidade no total de arestas, (soma x - n)^2
            total = sum((x[e] for e in self.arestas), Polinomio())
            poli = poli + self.A * (total - n).quadrado()
        elif nome != "custo":
            raise ValueError(f"formulação {nome} não existe na codificação por arestas")
        return poli.limpo()

    def indice_rota(self, rota):
        n = len(rota)
        return sum(1 << self.idx_aresta(rota[t], rota[(t + 1) % n]) for t in range(n))

    def decodificar(self, k):
        n = self.n_cidades
        usadas = [e for q, e in enumerate(self.arestas) if (k >> q) & 1]
        if len(usadas) != n:
            return None
        vizinhos = {v: [] for v in range(n)}
        for u, v in usadas:
            vizinhos[u].append(v)
            vizinhos[v].append(u)
        if any(len(viz) != 2 for viz in vizinhos.values()):
            return None
        rota, anterior = [0], None
        while len(rota) < n:                         # segue o ciclo a partir da cidade 0
            atual = rota[-1]
            prox = [v for v in vizinhos[atual] if v != anterior][0]
            if prox == 0:
                return None                          # fechou antes: subciclo
            anterior = atual
            rota.append(prox)
        return rota

    def processar(self, counts):
        return processar_generico(self, counts)

    def indices_validos(self):
        n = self.n_cidades
        return [sum(1 << self._q_aresta[e] for e in ciclo) for ciclo in self.ciclos(tuple(range(n)))]

    def relaxacao(self, tipo=None):
        # relaxação contínua para o WS-QAOA (Egger et al., 2021), com 0 <= x <= 1:
        #   "qp" (padrão): o próprio QUBO relaxado, custo + A * soma (grau - 2)^2. É convexo
        #                  (soma de quadrados), como pede o artigo, e em geral fracionário.
        #   "lp": min custo com grau = 2 exato. Nas instâncias pequenas já dá a rota ótima
        #         inteira, então o warm start partiria da resposta.
        tipo = tipo or getattr(self, "tipo_relaxacao", "qp")
        n = self.n_cidades
        c = np.array([self.B * self.W[u][v] for u, v in self.arestas], dtype=float)
        M = np.array([[1.0 if v in e else 0.0 for e in self.arestas] for v in range(n)])
        if tipo == "lp":
            res = linprog(c, A_eq=M, b_eq=np.full(n, 2.0), bounds=[(0, 1)] * len(c), method="highs")
            return res.x
        f = lambda x: c @ x + self.A * np.sum((M @ x - 2) ** 2)
        g = lambda x: c + 2 * self.A * M.T @ (M @ x - 2)
        res = minimize(f, np.full(len(c), 0.5), jac=g, bounds=[(0, 1)] * len(c), method="L-BFGS-B",
                       options={"ftol": 1e-12, "gtol": 1e-10})
        return res.x
