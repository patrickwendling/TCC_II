# Experimento inicial: a implementação de referência (M1, Farhi et al., 2014) e o
# XY-QAOA (M2) em W3, com a configuração base. Serve para um teste rápido do pacote;
# os experimentos do artigo ficam em cenarios.py e execucao.py.
#
# PARAMETROS: o que o plano varia, com o valor da configuração base.
# METRICAS: o que é medido aqui; o resto fica em branco (None).

import numpy as np
from qiskit.primitives import StatevectorSampler

from .modelo import QAOATSP
from .posprocessamento import processar_e_filtrar_resultados, agrupar_rotas_equivalentes

# ------------------------------------------------------------------ instâncias W3 e W4
W3 = np.array([[0, 2, 3],
               [2, 0, 7],
               [3, 7, 0]], dtype=float)

W4 = np.array([[0, 2, 3, 4],
               [2, 0, 7, 5],
               [3, 7, 0, 6],
               [4, 5, 6, 0]], dtype=float)

# ------------------------------------------------------------------ o que o experimento inicial roda
experiments = {
    3: {'p_layers': 4, 'distance': W3},
    # 4: {'p_layers': 7, 'distance': W4},
}

configurations = [
    {'initialize': 'hadamard', 'mixer': 'X', 'shots': 8192, 'max_iter': 300},
    {'initialize': 'dicke', 'mixer': 'XY', 'shots': 8192, 'max_iter': 300},
]

# ------------------------------------------------------------------ parâmetros (padrão = configuração base)
PARAMETROS = {
    'seed': 42,                      # semente do ponto inicial dos ângulos
    'penalidade': True,              # True: A = fator_A * max(W); False: A = 1
    'fator_A': 1.5,
    'hamiltonian': 'lucas',
    'seed_amostragem': None,         # None = sampler sem semente
    'otimizador': 'COBYLA',          # ainda fixo no optimize()
    'ponto_inicial': 'uniforme_pi',  # sorteio em [-pi, pi], ainda fixo no optimize()
}

# ------------------------------------------------------------------ métricas
METRICAS = [
    'taxa_validas',           # % de amostras que são rota
    'rotas',                  # rotas únicas agrupadas
    'energia',                # <H> final devolvido pelo optimize()
    'distancia_encontrada',   # (a) a definir
    'taxa_aproximacao',       # (c) a definir
    'prob_melhor_solucao',    # (d) a definir
    'tempo_s',                # (e) a definir
    'n_avaliacoes',           # a definir
]


def rodar(n_vertices, data, configuration, **parametros):
    # um experimento: monta o modelo, otimiza, amostra e agrupa as rotas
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
    # resumo de um experimento
    print(f"\nTaxa de amostras válidas: {resultado['taxa_validas']:.2f}%")
    print("Rotas Únicas (agrupadas) Encontradas:")
    for g in resultado['rotas'][:5]:
        print(f"Rota: {g['rota_canonica']} | Custo: {g['custo']} | "
              f"Ocorrências totais: {g['contagens_total']} ({g['probabilidade_total']:.2f}%) "
              f"| {len(g['variantes'])} variantes")


def rodar_experimentos(experiments=experiments, configurations=configurations, **parametros):
    # para cada configuração, cada instância
    resultados = []
    for configuration in configurations:
        for n_vertices, data in experiments.items():
            resultado = rodar(n_vertices, data, configuration, **parametros)
            imprimir(resultado)
            resultados.append({'n_vertices': n_vertices, 'p_layers': data['p_layers'],
                               **configuration, **resultado})
    return resultados
