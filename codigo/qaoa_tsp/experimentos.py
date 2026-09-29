# Experimentos do código de referência, só organizados para poder crescer.
# Com os valores padrão, rodar_experimentos() faz o mesmo que o bloco de
# experimentos do notebook de referência e imprime a mesma saída.
#
# PARAMETROS: tudo o que o plano vai variar, com o valor que a referência usa.
#   Os que a classe ainda não aceita (otimizador, ponto inicial) ficam só anotados.
# METRICAS: o que vai ser medido. Por enquanto só o que a referência já calcula
#   é preenchido; o resto fica em branco (None).

import numpy as np
from qiskit.primitives import StatevectorSampler

from .modelo import QAOATSP
from .posprocessamento import processar_e_filtrar_resultados, agrupar_rotas_equivalentes

# ------------------------------------------------------------------ instâncias da referência
W3 = np.array([[0, 2, 3],
               [2, 0, 7],
               [3, 7, 0]], dtype=float)

W4 = np.array([[0, 2, 3, 4],
               [2, 0, 7, 5],
               [3, 7, 0, 6],
               [4, 5, 6, 0]], dtype=float)

# ------------------------------------------------------------------ o que a referência roda
experiments = {
    3: {'p_layers': 4, 'distance': W3},
    # 4: {'p_layers': 7, 'distance': W4},
}

configurations = [
    {'initialize': 'hadamard', 'mixer': 'X', 'shots': 8192, 'max_iter': 300},
    {'initialize': 'dicke', 'mixer': 'XY', 'shots': 8192, 'max_iter': 300},
]

# ------------------------------------------------------------------ parâmetros (padrão = referência)
PARAMETROS = {
    'seed': 42,                      # semente do ponto inicial dos ângulos
    'penalidade': True,              # True: A = fator_A * max(W); False: A = 1
    'fator_A': 1.5,
    'hamiltonian': 'lucas',
    'seed_amostragem': None,         # None = sampler sem semente, como na referência
    'otimizador': 'COBYLA',          # ainda fixo no optimize()
    'ponto_inicial': 'uniforme_pi',  # sorteio em [-pi, pi], ainda fixo no optimize()
}

# ------------------------------------------------------------------ métricas
METRICAS = [
    'taxa_validas',           # % de amostras que são rota (referência)
    'rotas',                  # rotas únicas agrupadas (referência)
    'energia',                # <H> final devolvido pelo optimize() (referência)
    'distancia_encontrada',   # (a) a definir
    'taxa_aproximacao',       # (c) a definir
    'prob_melhor_solucao',    # (d) a definir
    'tempo_s',                # (e) a definir
    'n_avaliacoes',           # a definir
]


def rodar(n_vertices, data, configuration, **parametros):
    # um experimento: mesma sequência do bloco da referência
    par = {**PARAMETROS, **parametros}
    p_layers = data['p_layers']
    distance = data['distance']

    configuration = {**configuration, 'hamiltonian': par['hamiltonian']}
    opt = QAOATSP(p_layers=p_layers, distance=distance, configuration=configuration,
                  seed=par['seed'], penalidade=par['penalidade'])
    if par['penalidade'] and par['fator_A'] != 1.5:
        opt.definir_penalidade(par['fator_A'] * distance.max())
    if par['seed_amostragem'] is not None:
        opt.sampler = StatevectorSampler(seed=par['seed_amostragem'])

    results = opt.optimize()

    optimal_gammas = results['optimal_params'][:p_layers]
    optimal_betas = results['optimal_params'][p_layers:]

    counts = opt.get_solution(optimal_gammas, optimal_betas)

    validas, taxa_sucesso = processar_e_filtrar_resultados(dict(counts), n_vertices, distance)
    grupos = agrupar_rotas_equivalentes(validas, simetrica=True)

    resultado = dict.fromkeys(METRICAS)          # tudo em branco
    resultado.update(taxa_validas=taxa_sucesso, rotas=grupos, energia=results['optimal_energy'])
    return resultado


def imprimir(resultado):
    # mesma saída da referência
    print(f"\nATENÇÃO AQUI (COLOCAR INFORMAÇÕES PARA SABER A AMOSTRAGEM): Taxa de Amostras Válidas: {resultado['taxa_validas']:.2f}%")
    print("Rotas Únicas (agrupadas) Encontradas:")
    for g in resultado['rotas'][:5]:
        print(f"Rota: {g['rota_canonica']} | Custo: {g['custo']} | "
              f"Ocorrências totais: {g['contagens_total']} ({g['probabilidade_total']:.2f}%) "
              f"| {len(g['variantes'])} variantes")


def rodar_experimentos(experiments=experiments, configurations=configurations, **parametros):
    # mesmo laço da referência: para cada configuração, cada instância
    resultados = []
    for configuration in configurations:
        for n_vertices, data in experiments.items():
            resultado = rodar(n_vertices, data, configuration, **parametros)
            imprimir(resultado)
            resultados.append({'n_vertices': n_vertices, 'p_layers': data['p_layers'],
                               **configuration, **resultado})
    return resultados
