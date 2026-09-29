# Plano de experimentos

Levantamento do que vai ser medido e testado. Nada foi rodado: depende da correção do
Hamiltoniano (ver a validação em `evolucao/qaoa_tsp_evolucao.ipynb`). Este arquivo é o mesmo
plano do fim do notebook.

## Regras

- um fator por vez; o resto fica no padrão da referência;
- 5 sementes por configuração (42, 7, 13, 21, 99) no ponto inicial, e a mesma semente na
  amostragem (`seed_amostragem`), para dar para repetir qualquer execução;
- resultado em média e desvio nas sementes;
- otimizadores e modelos comparados pelo mesmo número de avaliações;
- simulação exata (`StatevectorEstimator`), shots só na amostragem final;
- Farhi (Hadamard + X) e XY-QAOA (Dicke + XY) são trabalhos diferentes: cada um tem as suas
  baterias e é analisado separado. Na referência eles rodam juntos só porque o bloco de
  experimentos foi montado assim.

## Instâncias

| | Cidades | Ótimo | Rotas | Qubits $n^2$ | Qubits $(n-1)^2$ | Qubits arestas | Válida por sorteio ($n^2$ / $(n-1)^2$) |
|---|---:|---:|---|---:|---:|---:|---:|
| W3 | 3 | 12 | 1 | 9 | 4 | 3 | 1,17% / 12,5% |
| W4 | 4 | 16 | 3 (16, 19, 19) | 16 | 9 | 6 | 0,037% / 1,17% |
| W5 | 5 | a definir | 12 | 25 | 16 | 10 | 0,0004% / 0,037% |

- **W4 é a instância principal.** W3 só tem uma rota (taxa de aproximação e rotas únicas dão
  sempre 1), então serve só para testes rápidos e varreduras longas.
- **W5** entra com $(n-1)^2$ ou com arestas; com $n^2$ são 25 qubits, lento demais aqui.

## Seleção e ampliação das instâncias

Uma matriz só por tamanho não basta para tirar conclusão. Critérios para as novas:

- simétricas, com pesos inteiros (mantém o período de $2\pi$ em $\gamma$) e sem zero fora da
  diagonal;
- ótimo único e diferença clara para a segunda melhor rota (no W4: 16 contra 19), senão a taxa de
  aproximação não separa as configurações;
- geradas com semente (pontos sorteados no plano, distâncias arredondadas), 3 matrizes por
  tamanho além das atuais;
- ótimo sempre conferido por força bruta ($5! = 120$ rotas no W5).

## Métricas

| | Métrica | Como |
|---|---|---|
| (a) | Distância encontrada | menor custo entre as rotas válidas medidas (e a média ponderada) |
| (b) | Rotas únicas | rotas diferentes depois de agrupar as equivalentes |
| (c) | Taxa de aproximação | distância ÷ ótimo |
| (d) | P(melhor solução) | contagens da rota ótima ÷ shots |
| (e) | Tempo | otimização e amostragem |
| + | Taxa de amostras válidas | sempre junto da chance por sorteio |
| + | Número de avaliações | tamanho do histórico |
| + | Energia final e erro | contra a energia da melhor rota (ou somando o termo constante descartado) |
| + | Recursos do circuito | qubits, profundidade, portas de 2 qubits |
| + | Histórico de energia | curvas de convergência |

## Análises

| Análise | Pergunta | Baterias |
|---|---|---|
| 1. Mixer, estado inicial e camadas | De onde vem o ganho? Melhora sempre com $p$? | E1, E2, E7 |
| 2. Otimizadores e avaliações | Qual otimizador rende mais? Quantas avaliações bastam? O ponto inicial importa? | E4a, E4b, E5 |
| 3. Energia | Quão perto a energia chega da melhor rota, variando $p$ e $A$? | E1, E3, E7 |

## Custo e como reduzir

O tempo de uma avaliação depende quase só do número de qubits (medido com $p = 3$):

| Instância | Qubits | Hadamard + X | Dicke + XY |
|---|---:|---:|---:|
| W3 | 9 | ~17 ms | ~19 ms |
| W4 | 16 | ~400 ms | ~440 ms |

Com $n^2$, o W4 (16 qubits) é umas 20 vezes mais lento que o W3 (9 qubits): todas as baterias
no W4 passariam de 10 horas, contra uns 26 minutos no W3.

**Fixar a cidade 0 na posição 0** resolve boa parte disso. Toda rota pode ser girada para
começar na cidade 0, então nenhuma solução se perde. O que muda:

- qubits: $n^2 \to (n-1)^2$, o W4 fica com 9 qubits (o mesmo custo por avaliação do W3 hoje);
- cada rota deixa de aparecer em $2n$ cadeias diferentes (giros e sentido) e passa a aparecer
  em 2 (só o sentido);
- a chance de uma amostra válida por sorteio no W4 sobe de 0,037% para 1,17%.

O número de execuções das baterias continua o mesmo; o que cai é o tempo de cada uma. Por isso
a E(n-1)² é a primeira evolução: se ela der o mesmo resultado que o $n^2$, as outras evoluções e
as baterias no W4 (e algumas no W5) passam a usar $(n-1)^2$.

O *warm start* (WS-QAOA) não muda o número de qubits; ele pode reduzir as avaliações até
convergir, mas é uma evolução separada (bateria WS).

## Baterias da referência

Rodam para Farhi e XY-QAOA separados. Base: W3, $p = 4$, $A = 1{,}5 \cdot \max(W)$, COBYLA com
300 avaliações, sorteio em $[-\pi, \pi]$, 8192 shots.

| Bateria | Varia | Valores | Execuções | Tempo (min) |
|---|---|---|---:|---:|
| E1 | camadas $p$ | 1, 2, 3, 4, 6, 8 | 60 | 7,4 |
| E2 | estado inicial × mixer (combinações cruzadas, só para ver de onde vem o ganho) | as 4 combinações | 20 | 1,2 |
| E3 | $A / \max(W)$ | 0,5; 1,0; 1,5; 2,0; 3,0; sem penalidade | 60 | 6,2 |
| E4a | otimizador | COBYLA, Nelder-Mead, Powell, SPSA, ADAM | 50 | 5,0 |
| E4b | avaliações | 50, 100, 300, 600 | 40 | 3,1 |
| E5 | ponto inicial | sorteio, domínios do TCC, incremental, rampa, constante | 34 | 3,0 |
| E6 | shots | 1024 a 16384 (reamostra os ângulos da E1) | — | — |
| E7 | instância | W4 com $p$ = 1, 3, 5 e 3 sementes | 18 | 40,5 |

Tirando as repetições da base, são 232 execuções, uns 66 minutos.

## Baterias das evoluções

| Bateria | Trabalho | O que muda | Varia | Qubits (3/4/5) |
|---|---|---|---|---|
| E(n-1)² | Lucas (2014) | cidade 0 fixa na posição 0 | $p$, instância (até W5) | 4 / 9 / 16 |
| EXY | Wang et al. (2020) | mixer XY em anel × completo, simultâneo × particionado, estado inicial Dicke × rota clássica, com e sem a penalidade "uma cidade por posição" | essas escolhas e $p$ | 9 / 16 / 25 |
| ER | Ruan et al. (2020) | um qubit por aresta, restrições no mixer, sem $A$ | $p$, instância (até W5) | 3 / 6 / 10 |
| EG | Gong et al. (2022) | penalidade $(\sum x - n)^2$ com mixer X | forma e peso da penalidade, $p$ | 9 / 16 / 25 |
| GM | Bärtschi e Eidenbenz (2020) | começa só nas rotas válidas, mixer de Grover, sem penalidade | $p$, instância | depende da preparação |
| WS | Egger et al. (2021) | estado inicial de uma relaxação contínua, mixer adaptado | $\varepsilon$ = 0; 0,1; 0,25; 0,5 e $p$ | 9 / 16 / 25 |

Os qubits de EXY, EG e WS caem para 4 / 9 / 16 se a E(n-1)² for adotada. Além das métricas
padrão:

- **E(n-1)²:** comparação direta com o $n^2$ (mesmas métricas, tempo por execução).
- **EXY:** profundidade e portas de 2 qubits (no Dicke + XY a penalidade "uma cidade por posição"
  é sempre zero, então dá para tirar essas portas).
- **ER:** custo da checagem de validade; comparação de recursos com $n^2$.
- **GM:** custo de preparar o estado inicial. Toda amostra deveria ser válida, então a métrica
  principal vira P(ótima).
- **WS:** qualidade da relaxação. Antes precisa escolher qual relaxação usar no TSP.

Combinações (arestas + WS, XY em anel + $(n-1)^2$...) só depois das individuais.

## Comparação final

W4, melhor $p$ de cada modelo, mesmo orçamento, média nas sementes e nas instâncias:

| Modelo | Qubits | Profundidade | Portas 2q | Válidas | P(ótima) | Aprox. média | Avaliações | Tempo |
|---|---|---|---|---|---|---|---|---|
| Farhi (Hadamard + X) | | | | | | | | |
| XY-QAOA (Dicke + XY) | | | | | | | | |
| Cidade fixa $(n-1)^2$ | | | | | | | | |
| XY em anel | | | | | | | | |
| Arestas (Ruan) | | | | | | | | |
| Gong | | | | | | | | |
| GM-QAOA | | | | | | | | |
| WS-QAOA | | | | | | | | |

E um gráfico de P(ótima) × $p$ com uma curva por modelo.

## Ordem

1. Decidir a correção do Hamiltoniano, aplicar e rodar de novo a comparação com a referência.
2. E1 a E6 no W3, E7 no W4 (referência, Farhi e XY-QAOA separados).
3. Escolher a configuração que vai para as evoluções (otimizador, avaliações, ponto inicial).
4. E(n-1)²; se confirmar, repetir as baterias principais no W4 com $(n-1)^2$.
5. Demais evoluções: EXY, ER, EG, GM, WS.
6. Comparação final.
