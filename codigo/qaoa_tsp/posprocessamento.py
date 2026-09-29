# Pós-processamento do código de referência: medições -> rotas válidas -> rotas equivalentes juntas.

import numpy as np


def processar_e_filtrar_resultados(counts, n_cidades, matriz_distancias):
    solucoes_validas = []
    total_shots = sum(counts.values())
    shots_validos = 0

    for bitstring, count in counts.items():
        # Qiskit usa Little-Endian (inverte a string para ler da esquerda p/ direita)
        bits = [int(b) for b in reversed(bitstring)]
        matriz = np.array(bits).reshape((n_cidades, n_cidades))

        # Testa as restrições
        linhas_ok = np.all(matriz.sum(axis=1) == 1)
        colunas_ok = np.all(matriz.sum(axis=0) == 1)

        if linhas_ok and colunas_ok:
            shots_validos += count

            # Reconstrói a rota (qual cidade está em cada instante t)
            rota = [int(np.argmax(matriz[:, t])) for t in range(n_cidades)]

            # Calcula o custo real da rota
            custo_total = 0
            for t in range(n_cidades):
                cidade_atual = rota[t]
                proxima_cidade = rota[(t + 1) % n_cidades]
                custo_total += matriz_distancias[cidade_atual][proxima_cidade]

            solucoes_validas.append({
                'bitstring': bitstring,
                'rota': rota,
                'custo': custo_total,
                'contagens': count,
                'probabilidade': (count / total_shots) * 100
            })

    # Ordena pelo menor custo de rota e depois pela maior contagem
    solucoes_validas.sort(key=lambda x: (x['custo'], -x['contagens']))

    taxa_sucesso = (shots_validos / total_shots) * 100
    return solucoes_validas, taxa_sucesso


def canonicalizar_rota(rota, simetrica=True):
    """
    Retorna uma forma canônica da rota:
    - rotaciona para começar sempre pela menor cidade
    - se simetrica=True, também escolhe entre o sentido original e o invertido
      (já que ida e volta custam o mesmo numa matriz simétrica)
    """
    n = len(rota)
    idx_min = rota.index(min(rota))
    rotacionada = tuple(rota[idx_min:] + rota[:idx_min])

    if not simetrica:
        return rotacionada

    invertida = rota[::-1]
    idx_min_inv = invertida.index(min(invertida))
    rotacionada_inv = tuple(invertida[idx_min_inv:] + invertida[:idx_min_inv])

    return min(rotacionada, rotacionada_inv)


def agrupar_rotas_equivalentes(solucoes_validas, simetrica=True):
    grupos = {}

    for sol in solucoes_validas:
        chave = canonicalizar_rota(sol['rota'], simetrica=simetrica)

        if chave not in grupos:
            grupos[chave] = {
                'rota_canonica': list(chave),
                'custo': sol['custo'],
                'contagens_total': 0,
                'probabilidade_total': 0.0,
                'variantes': []
            }

        grupos[chave]['contagens_total'] += sol['contagens']
        grupos[chave]['probabilidade_total'] += sol['probabilidade']
        grupos[chave]['variantes'].append({
            'rota': sol['rota'],
            'bitstring': sol['bitstring'],
            'contagens': sol['contagens'],
            'probabilidade': sol['probabilidade']
        })

    resultado = sorted(
        grupos.values(),
        key=lambda g: (g['custo'], -g['contagens_total'])
    )
    return resultado
