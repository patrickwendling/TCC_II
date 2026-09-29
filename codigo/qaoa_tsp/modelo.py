# Classe QAOATSP: mesma interface e mesmo fluxo do código de referência.
#
# O que mudou foi só a organização. As três peças do QAOA (estado inicial,
# Hamiltoniano de custo e mixer) estão em módulos próprios e são escolhidas pelo
# nome, pelo mesmo dicionário de configuração que o código de referência já usava.
# A chave 'hamiltonian' é opcional; sem ela fica 'lucas', que é o original.
#
# Como evoluir:
#   - novo estado inicial, mixer ou Hamiltoniano -> uma função registrada no módulo certo
#   - nova codificação (arestas, (n-1)²) -> subclasse que sobrescreve _numero_qubits,
#     idx, processar e indices_validos
#
# Nenhuma pendência foi corrigida aqui (ver notebook de evolução).

import itertools

import numpy as np
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorEstimator, StatevectorSampler

from .hamiltonianos import HAMILTONIANOS
from .estados_iniciais import ESTADOS_INICIAIS
from .mixers import MIXERS
from .posprocessamento import processar_e_filtrar_resultados


class QAOATSP:
    def __init__(self, p_layers, distance, configuration, seed=42, penalidade=True):
        self.W = distance
        self.p_layers = p_layers
        self.initialize = configuration['initialize']
        self.mixer = configuration['mixer']
        self.shots = configuration['shots']
        self.max_iter = configuration['max_iter']
        self.formulacao = configuration.get('hamiltonian', 'lucas')

        self.semente = seed
        self.n_cidades = len(self.W)

        self.estimator = StatevectorEstimator()
        self.sampler = StatevectorSampler()            # sem semente (pendência 2)

        self.n_qubits = self._numero_qubits()

        # Lucas (2014) exige A > B * max(W) para que nenhuma solucao invalida
        # tenha energia menor que a rota otima
        self.A = 1.5 * self.W.max() if penalidade else 1.0
        self.B = 1.0

        self.linear_terms = []
        self.quadratic_terms = []

        self.hamiltonian = self._build_hamiltonian()

        self.historico = []
        self.resultado = None

    # ---------------------------------------------------------------- codificação
    def _numero_qubits(self):
        return self.n_cidades ** 2

    def idx(self, cidade, posicao):
        return cidade * self.n_cidades + posicao

    # ---------------------------------------------------------------- Hamiltoniano
    def _build_hamiltonian(self):
        operador, self.linear_terms, self.quadratic_terms = HAMILTONIANOS[self.formulacao](self)
        return operador

    def definir_penalidade(self, A):
        # troca o A e remonta o Hamiltoniano (bateria E3)
        self.A = A
        self.hamiltonian = self._build_hamiltonian()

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
    def processar(self, counts):
        # (soluções válidas, taxa de válidas em %) com a função do código de referência
        return processar_e_filtrar_resultados(counts, self.n_cidades, self.W)

    def indices_validos(self):
        # índices da base computacional que são rota (referência de energia)
        n = self.n_cidades
        return [sum(1 << self.idx(cidade, t) for t, cidade in enumerate(perm))
                for perm in itertools.permutations(range(n))]

    def nome_modelo(self):
        nomes = {('hadamard', 'X'): "qaoa_farhi", ('dicke', 'XY'): "xy_qaoa"}
        base = nomes.get((self.initialize, self.mixer), f"{self.initialize}_{self.mixer}")
        sufixo = "" if self.formulacao == "lucas" else f"_{self.formulacao}"
        return f"{base}_n2{sufixo}"
