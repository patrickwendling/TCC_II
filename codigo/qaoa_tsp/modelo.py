# Classe QAOATSP: mesma interface e mesmo fluxo do código de referência.
#
# As três peças do QAOA (estado inicial, Hamiltoniano de custo e mixer) ficam em
# módulos próprios e são escolhidas pelo nome, pelo mesmo dicionário de configuração
# que o código de referência já usava. Chaves opcionais novas na configuração:
#   'hamiltonian'   formulação (padrão 'lucas', já com o termo linear corrigido)
#   'fator_A'       A = fator_A * max(W) (padrão 1.5, o da referência)
#   'fator_C'       peso da restrição de subciclo na codificação por arestas
#   'epsilon'       regularização do WS-QAOA
#
# Esta classe é a codificação de Lucas com n² qubits (a da referência). As outras
# codificações (posição fixa e arestas) estão em codificacoes.py, como subclasses.

import itertools

import numpy as np
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorEstimator, StatevectorSampler

from .hamiltonianos import HAMILTONIANOS
from .estados_iniciais import ESTADOS_INICIAIS
from .mixers import MIXERS
from .polinomio import Polinomio
from .posprocessamento import processar_e_filtrar_resultados


class QAOATSP:
    codificacao = "n2"

    def __init__(self, p_layers, distance, configuration, seed=42, penalidade=True):
        self.W = distance
        self.p_layers = p_layers
        self.initialize = configuration['initialize']
        self.mixer = configuration['mixer']
        self.shots = configuration['shots']
        self.max_iter = configuration['max_iter']
        self.formulacao = configuration.get('hamiltonian', 'lucas')
        self.fator_A = configuration.get('fator_A', 1.5)
        self.fator_C = configuration.get('fator_C', 1.0)
        self.epsilon = configuration.get('epsilon', 0.25)

        self.semente = seed
        self.n_cidades = len(self.W)

        self.estimator = StatevectorEstimator()
        self.sampler = StatevectorSampler()

        self.n_qubits = self._numero_qubits()

        # Lucas (2014) exige A > B * max(W) para que nenhuma solucao invalida
        # tenha energia menor que a rota otima
        self.A = self.fator_A * self.W.max() if penalidade else 1.0
        self.B = 1.0
        self.C = self.fator_C * self.n_cidades * self.W.max()

        self.linear_terms = []
        self.quadratic_terms = []
        self.termos_altos = []

        self.hamiltonian = self._build_hamiltonian()

        self.historico = []
        self.resultado = None

    # ---------------------------------------------------------------- codificação
    def _numero_qubits(self):
        return self.n_cidades ** 2

    def idx(self, cidade, posicao):
        return cidade * self.n_cidades + posicao

    @property
    def qubit_de(self):
        # variável x_(i,t) -> qubit
        n = self.n_cidades
        return {("x", i, t): self.idx(i, t) for i in range(n) for t in range(n)}

    def grupos_posicao(self):
        # para o Dicke e o XY: em cada posição, a lista (cidade, qubit)
        n = self.n_cidades
        return [[(c, self.idx(c, t)) for c in range(n)] for t in range(n)]

    # ---------------------------------------------------------------- Hamiltoniano
    def _build_hamiltonian(self):
        (operador, self.linear_terms, self.quadratic_terms,
         self.termos_altos) = HAMILTONIANOS[self.formulacao](self)
        return operador

    def definir_penalidade(self, A):
        # troca o A e remonta o Hamiltoniano
        self.A = A
        self.hamiltonian = self._build_hamiltonian()

    def polinomio(self, nome):
        # a formulação escrita em x, como no papel (Lucas, 2014)
        n = self.n_cidades
        x = {(i, t): Polinomio.variavel(("x", i, t)) for i in range(n) for t in range(n)}
        poli = Polinomio()
        for i in range(n):
            for j in range(n):
                if i != j:
                    for t in range(n):
                        poli = poli + self.B * self.W[i][j] * x[i, t] * x[j, (t + 1) % n]
        if nome in ("lucas", "lucas_referencia", "lucas_sem_posicao"):
            for i in range(n):        # cada cidade uma vez
                poli = poli + self.A * (1 - sum((x[i, t] for t in range(n)), Polinomio())).quadrado()
        if nome in ("lucas", "lucas_referencia"):
            for t in range(n):        # uma cidade por posição
                poli = poli + self.A * (1 - sum((x[i, t] for i in range(n)), Polinomio())).quadrado()
        elif nome not in ("lucas_sem_posicao", "custo"):
            raise ValueError(f"formulação {nome} não existe na codificação {self.codificacao}")
        return poli.limpo()

    def custo_qubo(self, k):
        # valor do polinômio (custo + penalidades) no estado da base de índice k
        bits = {v: (k >> q) & 1 for v, q in self.qubit_de.items()}
        return self.polinomio(self.formulacao).avaliar(bits)

    def coeficientes(self):
        return ([(q,) for q, _ in self.linear_terms] + [(a, b) for a, b, _ in self.quadratic_terms]
                + [tuple(t) for t, _ in self.termos_altos],
                [w for _, w in self.linear_terms] + [w for *_, w in self.quadratic_terms]
                + [w for _, w in self.termos_altos])

    def diagonal(self):
        # energia de cada estado da base (só para validação; 2^n_qubits valores)
        k = np.arange(2 ** self.n_qubits)
        d = np.zeros(len(k))
        for qs, w in zip(*self.coeficientes()):
            sinal = np.ones(len(k))
            for q in qs:
                sinal *= 1 - 2 * ((k >> q) & 1)          # Z|0> = +1, Z|1> = -1
            d += w * sinal
        return d

    def constante_energia(self):
        # termo constante descartado na conversão: custo = energia + constante.
        # No estado |0...0> cada Z vale +1, então H = soma dos coeficientes.
        poli = self.polinomio(self.formulacao)
        return poli.termos.get(frozenset(), 0.0) - sum(self.coeficientes()[1])

    # ---------------------------------------------------------------- circuito
    def _estado_inicial(self, qc):
        ESTADOS_INICIAIS[self.initialize](qc, self)

    def _separador_fase(self, qc, gamma):
        # exp(-i gamma H): RZ nos termos Z e CNOT - RZ - CNOT nos termos ZZ
        for q, weight in self.linear_terms:
            qc.rz(2 * gamma * weight, q)

        for q1, q2, weight in self.quadratic_terms:
            qc.cx(q1, q2)
            qc.rz(2 * gamma * weight, q2)
            qc.cx(q1, q2)

        # termos com 3 ou mais Z (subciclo na codificação por arestas): escada de CNOT
        for qs, weight in self.termos_altos:
            for a, b in zip(qs[:-1], qs[1:]):
                qc.cx(a, b)
            qc.rz(2 * gamma * weight, qs[-1])
            for a, b in reversed(list(zip(qs[:-1], qs[1:]))):
                qc.cx(a, b)

    def _mixer(self, qc, beta):
        MIXERS[self.mixer](qc, self, beta)

    def _build_circuit(self, gammas, betas):
        qc = QuantumCircuit(self.n_qubits)
        self._estado_inicial(qc)

        for layer in range(self.p_layers):
            gamma, beta = gammas[layer], betas[layer]
            self._separador_fase(qc, gamma)
            qc.barrier()
            self._mixer(qc, beta)
            qc.barrier()

        return qc

    # ---------------------------------------------------------------- otimização e amostragem
    def optimize(self):
        self.historico = []
        np.random.seed(self.semente)

        def objective_function(params):
            gammas = params[:self.p_layers]
            betas = params[self.p_layers:]

            qc = self._build_circuit(gammas, betas)

            job = self.estimator.run([(qc, self.hamiltonian)])
            result = job.result()[0]
            energy = float(result.data.evs)

            self.historico.append(energy)
            return energy

        # Espaço para mexer
        initial_params = np.random.uniform(-np.pi, np.pi, 2 * self.p_layers)

        res = minimize(
            objective_function,
            initial_params,
            method="COBYLA",
            options={"maxiter": self.max_iter}
        )
        return {
            'optimal_params': res.x,
            'optimal_energy': res.fun,
        }

    def get_solution(self, optimal_gammas, optimal_betas):
        opt_circuit = self._build_circuit(optimal_gammas, optimal_betas)
        opt_circuit.measure_all()

        job_sample = self.sampler.run([opt_circuit], shots=self.shots)
        counts = job_sample.result()[0].data.meas.get_counts()

        return sorted(counts.items(), key=lambda x: x[1], reverse=True)

    # ---------------------------------------------------------------- decodificação (métricas)
    def custo_rota(self, rota):
        n = len(rota)
        return sum(self.W[rota[t]][rota[(t + 1) % n]] for t in range(n))

    def indice_rota(self, rota):
        # estado da base que representa a rota (cidade rota[t] na posição t)
        return sum(1 << self.idx(cidade, t) for t, cidade in enumerate(rota))

    def decodificar(self, k):
        # rota (lista de cidades) se o estado k for válido, senão None
        n = self.n_cidades
        m = np.array([(k >> self.idx(i, t)) & 1 for i in range(n) for t in range(n)]).reshape(n, n)
        if np.all(m.sum(axis=1) == 1) and np.all(m.sum(axis=0) == 1):
            return [int(np.argmax(m[:, t])) for t in range(n)]
        return None

    def processar(self, counts):
        # (soluções válidas, taxa de válidas em %) com a função do código de referência
        return processar_e_filtrar_resultados(counts, self.n_cidades, self.W)

    def indices_validos(self):
        # índices da base computacional que são rota (referência de energia)
        n = self.n_cidades
        return [self.indice_rota(perm) for perm in itertools.permutations(range(n))]

    def nome_modelo(self):
        nomes = {('hadamard', 'X'): "qaoa_farhi", ('dicke', 'XY'): "xy_qaoa"}
        base = nomes.get((self.initialize, self.mixer), f"{self.initialize}_{self.mixer}")
        sufixo = "" if self.formulacao == "lucas" else f"_{self.formulacao}"
        return f"{base}_{self.codificacao}{sufixo}"
