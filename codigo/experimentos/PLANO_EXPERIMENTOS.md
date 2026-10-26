# Plano de experimentos

O que vai ser medido e comparado, e por quê. O passo a passo de execução (cenários, arquivos,
comandos e tempo) está em `ROTEIRO_TESTES.md`; as métricas em `METRICAS_E_ANALISES.md`. As baterias
já rodaram (934 execuções, outubro de 2026); os resultados estão em `resultados/`.

## Regras

- um fator por vez; o resto fica no padrão da referência ($p = 4$, $A = 1{,}5\max(W)$, COBYLA com
  300 avaliações, sorteio em $[-\pi, \pi]$, 8192 *shots*);
- 5 sementes por configuração (42, 7, 13, 21, 99) no ponto inicial e na amostragem; resultado em
  média e desvio;
- otimizadores e modelos comparados pelo mesmo número de avaliações;
- simulação exata (`StatevectorEstimator`), *shots* só na amostragem final;
- Farhi (Hadamard + X) e XY-QAOA (Dicke + XY) são trabalhos diferentes: cada um tem as suas
  baterias e é analisado separado;
- o Hamiltoniano de Lucas já está com o termo linear das restrições corrigido.

## Instâncias

W3 e W4 vêm do código de referência; G4, G5 e G6 (três de cada) foram geradas com semente, com
ótimo único e diferença de pelo menos 1 para a segunda melhor rota. W4 é a instância principal; W3 só tem uma rota e serve para testes rápidos.
A fase 1 roda quase toda no W3 porque, com $n^2$, o W4 tem 16 *qubits* e cada
execução leva minutos; as conclusões no W4 vêm da E7 e, depois, da fase 3, com a
cidade 0 fixa (9 *qubits*). As de 6 cidades entram só na codificação por arestas,
onde aparece a restrição de subciclo.

| Codificação | Qubits (3 / 4 / 5 / 6 cidades) |
|---|---|
| $n^2$ (referência) | 9 / 16 / 25 / 36 |
| cidade 0 fixa, $(n-1)^2$ | 4 / 9 / 16 / 25 |
| arestas, $n(n-1)/2$ | 3 / 6 / 10 / 15 |

O limite aqui é 16 *qubits* (e 10 para os *mixers* montados como matriz cheia).

## Análises

| Análise | Pergunta | Baterias |
|---|---|---|
| 1. Mixer, estado inicial e camadas | De onde vem o ganho? Melhora sempre com $p$? | E1, E2, E7, F2, F3_camadas, EXY |
| 2. Otimizadores e avaliações | Qual otimizador rende mais? Quantas avaliações bastam? O ponto inicial importa? | E4a, E4b, E5, F3_* |
| 3. Energia | Quão perto o custo esperado chega do ótimo, variando $p$ e $A$? | E1, E3, E7, F3_penalidade |
| 4. Codificação e evoluções | Qual formulação do TSP (posição, cidade fixa, arestas) e qual variação rende mais por *qubit*? | F2, ER, EG, GM, WS |

## Fases

1. Referência (n², W3 e W4): E1 a E7.
2. Cidade 0 fixa contra n², nas mesmas condições da E1 e da E7.
3. Fatores no W4 com a cidade 0 fixa (o W4 cai de 16 para 9 *qubits*). Roda junto com o resto;
   as conclusões só valem para o $n^2$ se a fase 2 mostrar que fixar a cidade não muda o
   comportamento.
4. Evoluções: variantes do XY-QAOA (anel, simultâneo, rota clássica, sem a penalidade de
   posição), codificação por arestas com penalidades (grau e subciclo), Gong et al., *mixer* de Ruan
   et al., GM-QAOA e WS-QAOA.
5. Comparação final: melhor $p$ de cada modelo no W4, na configuração base de cada um.

## Comparação final

| Modelo | Qubits | Profundidade | Portas 2q | Válidas | P(ótima) | Aprox. média | Avaliações | Tempo |
|---|---|---|---|---|---|---|---|---|
| Farhi, $n^2$ | | | | | | | | |
| XY-QAOA, $n^2$ | | | | | | | | |
| Farhi, cidade fixa | | | | | | | | |
| XY-QAOA, cidade fixa | | | | | | | | |
| Arestas com penalidades | | | | | | | | |
| Gong | | | | | | | | |
| Arestas, *mixer* de Ruan | | | | | | | | |
| GM-QAOA | | | | | | | | |
| WS-QAOA | | | | | | | | |

Essa tabela sai pronta de `analise.comparacao_final()`.
