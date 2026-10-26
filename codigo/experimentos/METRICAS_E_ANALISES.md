# Métricas e análises

O que é medido em cada execução e como vira tabela. As funções estão em
`qaoa_tsp/execucao.py` (métricas) e `qaoa_tsp/analise.py` (tabelas e gráficos). As baterias já
rodaram (934 execuções, outubro de 2026); a conferência dos resultados contra a teoria está em
`qaoa_tsp/validacao.py` e no fim do notebook de evolução.

## Critérios do trabalho

| | Critério | Coluna | Como calcula | Ideal |
|---|---|---|---|---|
| (a) | Distância | `distancia_encontrada`, `distancia_media_validas` | menor custo entre as rotas válidas amostradas; média ponderada pelas contagens | igual ao ótimo |
| (b) | Rotas únicas | `rotas_unicas` | rotas diferentes depois de juntar giros e sentido | -- |
| (c) | Taxa de aproximação | `taxa_aproximacao`, `taxa_aproximacao_media` | distância ÷ ótimo (força bruta) | 1,0 |
| (d) | P(melhor solução) | `prob_otima`, `prob_otima_exata`, `moda_e_otima` | contagens da rota ótima ÷ *shots*; o mesmo pelo vetor de estado; a rota mais amostrada é a ótima? | 1,0 |
| (e) | Tempo | `tempo_otimizacao_s`, `tempo_amostragem_s` | relógio em volta da otimização e da amostragem | menor |

## Métricas extras

- Viabilidade: `taxa_validas` (pelos *shots*), `prob_valida_exata` (pelo vetor de estado) e
  `prob_valida_acaso` (chance de uma cadeia sorteada ser rota), sempre lidas juntas.
- Custo da otimização: `nfev`, número de avaliações do circuito (é o que se compara entre
  otimizadores).
- Energia: `energia_final` ($\langle H\rangle$ exato), `custo_esperado` (energia + a constante
  descartada na conversão para $Z$, ou seja, o custo esperado com as penalidades),
  `erro_absoluto` = custo esperado − ótimo e `erro_relativo` = erro absoluto ÷ ótimo. Com o
  Hamiltoniano corrigido, o erro absoluto só fica negativo se $A$ for pequeno demais para que o
  mínimo do Hamiltoniano seja uma rota (aconteceu no W3 com $A = 0{,}5\max(W)$ no XY-QAOA).
- Circuito: `n_qubits`, `profundidade` e `portas_2q` depois de transpilar para cx, rz, sx e x.
  Os *mixers* montados como matriz cheia (Grover, Ruan) ficam sem esses valores.
- WS-QAOA: `relaxacao_inteira` e `relaxacao_otima` (a relaxação arredondada já é a rota ótima?).
- Histórico: a energia de cada avaliação fica em `brutos/<id>.npz`, para as curvas de
  convergência.

## Como vira tabela

1. agrupa por todos os parâmetros menos a semente: média, desvio e número de sementes;
2. uma tabela por bateria, com uma linha por valor do fator que ela varia, separada por modelo e
   instância (`tabelas/<bateria>.csv` completa, `.md` resumida, `.tex` no formato de quadro do
   artigo, com válidas, P(ótima), aproximação média, avaliações e tempo);
3. comparação final: melhor $p$ de cada modelo no W4, na configuração base de cada um;
4. gráficos de P(ótima) e válidas por camada, por instância.

## Cuidados

- Com 3 cidades só existe uma rota: taxa de aproximação e rotas únicas dão sempre 1 e P(ótima) é
  igual à taxa de válidas. Esses critérios só servem a partir de 4 cidades.
- Com 8192 *shots* a rota ótima quase sempre aparece pelo menos uma vez; a taxa de aproximação
  pela média é a que separa as configurações.
- No GM-QAOA e no *mixer* de Ruan toda amostra é válida por construção; lá a taxa de válidas é só
  conferência e a métrica principal é P(ótima).
- Distância e taxa de aproximação só existem quando aparece pelo menos uma rota válida nos
  *shots*. Em 3 das 934 execuções (Farhi no W3 e no W4) nenhuma apareceu; a média dessas colunas
  é feita só com as sementes que acharam rota, então ela deve ser lida junto com a taxa de válidas.
- No WS-QAOA, ver `relaxacao_otima` antes de comparar: se a relaxação já aponta a rota ótima, o
  ganho vem dela.
