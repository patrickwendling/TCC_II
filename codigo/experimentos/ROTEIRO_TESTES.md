# Roteiro dos testes

Passo a passo de como os testes vão ser rodados: o que é cada bloco, quais cenários existem,
onde os resultados ficam e como eles viram as tabelas do artigo. Tudo isso já foi rodado (934
execuções, outubro de 2026, em 2 processos em paralelo); os resultados estão em `resultados/`.

O código está em `codigo/qaoa_tsp/` (`cenarios.py`, `execucao.py`, `analise.py`) e o notebook que
chama tudo é `codigo/evolucao/qaoa_tsp_evolucao.ipynb`.

## 0. Antes de rodar

1. Instalar as dependências nas versões testadas (`pip install -r requirements.txt`, de dentro
   da pasta `codigo`). O código usa a API do Qiskit 2.x.
2. Conferir o pacote (uns 15 segundos), de dentro da pasta `codigo`:

   ```
   python -m pytest testes -q
   ```

   Os testes conferem, entre outras coisas: que o pacote reproduz a classe do notebook de
   referência quando usa o Hamiltoniano antigo; que em todas as formulações o Hamiltoniano é o
   custo (com penalidades) mais uma constante, em todos os estados; que o estado de menor energia é
   a rota ótima; que os *mixers* XY, Grover e de Ruan não saem do subespaço que deveriam
   preservar; que o estado inicial do WS-QAOA tem as probabilidades da relaxação; e que a
   execução, a retomada e a análise funcionam numa bateria em miniatura.
3. Rodar `base_orientador/qaoa_fahri_adjusted_2_PACOTE.ipynb` se o pacote tiver mudado: a
   comparação com a referência tem que dar tudo igual (com `'lucas_referencia'`).

## 1. Correção aplicada no Hamiltoniano

O termo linear das duas restrições de Lucas entrava como $-A$ direto no coeficiente de $Z$. O
correto, com $x = (1 - Z)/2$, é $+A/2$. A correção está em `hamiltonianos.lucas`. A versão antiga
continua com o nome `'lucas_referencia'`, só para a comparação com o notebook de referência.

## 2. Instâncias (`cenarios.carregar_instancias`)

| Instância | Cidades | Ótimo | Segunda melhor | Rotas distintas | Origem |
|---|---:|---:|---:|---:|---|
| W3 | 3 | 12 | -- | 1 | código de referência |
| W4 | 4 | 16 | 19 | 3 | código de referência |
| G4_1, G4_2, G4_3 | 4 | 21, 22, 22 | 22, 23, 23 | 3 | geradas |
| G5_1, G5_2, G5_3 | 5 | 18, 24, 13 | 19, 25, 14 | 12 | geradas |
| G6_1, G6_2, G6_3 | 6 | 27, 18, 28 | 30, 19, 29 | 60 | geradas |

As geradas usam pontos inteiros num quadrado 10 × 10 com distância arredondada. Critérios:
simétrica, inteira, sem zero fora da diagonal, ótimo único e diferença de pelo menos 1 para a
segunda melhor rota. A semente de cada uma é $1000n + k$, então dá para gerar de novo
(`cenarios.criar_instancias()`); o arquivo fica em `experimentos/instancias.json`.

As de 6 cidades só entram na codificação por arestas (15 *qubits*): é onde a restrição de subciclo
aparece de verdade (dois triângulos).

## 3. Modelos (`cenarios.MODELOS`)

| Modelo | Codificação | Estado inicial | *Mixer* | Hamiltoniano | Trabalho |
|---|---|---|---|---|---|
| farhi_n2 | $n^2$ | hadamard | X | lucas | Farhi et al. (2014), referência |
| xy_n2 | $n^2$ | dicke | XY | lucas | Wang et al. (2020), referência |
| farhi_fixa | $(n-1)^2$ | hadamard | X | lucas | Farhi, cidade 0 fixa |
| xy_fixa | $(n-1)^2$ | dicke | XY | lucas | Wang, cidade 0 fixa |
| arestas_x | $n(n-1)/2$ | hadamard | X | arestas | Ruan et al. (2020), com penalidades |
| arestas_gong | $n(n-1)/2$ | hadamard | X | arestas_gong | Gong et al. (2022) |
| arestas_ruan | $n(n-1)/2$ | viaveis | ruan | custo | Ruan et al. (2020), restrições no mixer |
| gm_arestas | $n(n-1)/2$ | viaveis | grover | custo | Bärtschi e Eidenbenz (2020) |
| gm_fixa | $(n-1)^2$ | viaveis | grover | custo | Bärtschi e Eidenbenz (2020) |
| ws_arestas | $n(n-1)/2$ | warm_start | warm_start | arestas | Egger et al. (2021) |

Detalhes que vale saber:

- Codificação por arestas (`codificacoes.QAOATSPArestas`): um *qubit* por aresta. O
  Hamiltoniano `arestas` segue a imagem enviada pelo orientador: custo $\sum w_{ij}x_{ij}$, grau 2 em cada
  cidade, $A\sum_i(\sum_{j}x_{ij} - 2)^2$, e subciclo. A restrição de subciclo de Dantzig,
  Fulkerson e Johnson ($\sum_{i,j \in S} x_{ij} \le |S| - 1$) é uma desigualdade; com o grau 2
  imposto, ela só é violada quando $S$ fecha um ciclo, então a penalidade usada é
  $C \times$ (produto das arestas de cada ciclo de $S$), para $3 \le |S| \le n/2$, com
  $C = n\max(W)$. Isso gera termos com 3 ou mais $Z$, que o separador de fase implementa com uma
  escada de CNOT. Com 4 ou 5 cidades não existe subciclo com grau 2, e o termo some sozinho.
- Cidade 0 fixa (`codificacoes.QAOATSPPosicaoFixa`): o mesmo polinômio de Lucas trocando as
  variáveis da cidade 0 e da posição 0 pelos valores fixos. $(n-1)^2$ *qubits*.
- Mixers de matriz cheia (`viaveis`, `grover`, `ruan`): são montados como matriz, por isso só
  até 10 *qubits*. Não dá para medir profundidade deles (a coluna fica vazia).
- WS-QAOA: como em Egger et al., a relaxação é o próprio QUBO com $0 \le x \le 1$ (custo +
  penalidade de grau, que é convexo), resolvido pelo SciPy (`relaxacao()`). Os ângulos são
  $\theta_i = 2\arcsin\sqrt{c_i}$, com $c_i$ limitado a $[\varepsilon, 1 - \varepsilon]$. A relaxação
  linear com grau 2 exato também existe (`relaxacao("lp")`), mas nas instâncias pequenas ela já dá a
  rota ótima inteira e o WS-QAOA partiria da resposta. Mesmo com a do QUBO, arredondar a solução
  contínua dá a rota ótima em W4, G4_1, G5_1, G5_2 e G6_1; por isso cada execução grava
  `relaxacao_inteira` e `relaxacao_otima`, para a análise separar esse efeito.

## 4. Baterias (`cenarios.baterias`)

Base de todas: $p = 4$, $A = 1{,}5\max(W)$, COBYLA com 300 avaliações, sorteio dos ângulos em
$[-\pi, \pi]$, 8192 *shots*, sementes 42, 7, 13, 21 e 99 (no ponto inicial e na amostragem).
Cada bateria muda um fator só.

| Fase | Bateria | Modelos | Instância | Varia | Valores | Execuções |
|---:|---|---|---|---|---|---:|
| 1 | E1_camadas | farhi_n2, xy_n2 | W3 | $p$ | 1, 2, 3, 4, 6, 8 | 60 |
| 1 | E2_cruzado | n² | W3 | estado inicial × *mixer* | as 4 combinações | 20 |
| 1 | E3_penalidade | farhi_n2, xy_n2 | W3 | $A/\max(W)$ | 0,5; 1; 1,5; 2; 3 | 50 |
| 1 | E4a_otimizador | farhi_n2, xy_n2 | W3 | otimizador | COBYLA, Nelder-Mead, Powell, SPSA, ADAM | 50 |
| 1 | E4b_avaliacoes | farhi_n2, xy_n2 | W3 | avaliações | 50, 100, 300, 600 | 40 |
| 1 | E5_ponto_inicial | farhi_n2, xy_n2 | W3 | ponto inicial | sorteio, domínios, incremental, rampa, constante | 34 |
| 1 | E6 (reamostragem) | farhi_n2, xy_n2 | W3 | *shots* | 1024 a 16384 | sem otimizar |
| 1 | E7_W4 | farhi_n2, xy_n2 | W4 | $p$ | 1, 3, 5 (3 sementes) | 18 |
| 2 | F2_fixa | farhi_fixa, xy_fixa | W3, W4 | $p$ | as mesmas da E1 e da E7 | 78 |
| 3 | F3_* | farhi_fixa, xy_fixa | W4 | os fatores da fase 1 | os mesmos | 234 |
| 3 | F3_instancias | farhi_fixa, xy_fixa | W4, G4_*, G5_* | instância | 7 instâncias (3 sementes) | 42 |
| 4 | EXY_variantes | xy_fixa | G5_1 | *mixer*, estado inicial, Hamiltoniano | XY, XY_anel, XY_simultaneo × dicke, rota_classica × lucas, lucas_sem_posicao (3 sementes) | 36 |
| 4 | ER_arestas | arestas_x, arestas_ruan | W4, G5_1 | $p$ | 1, 2, 3, 4, 6 | 100 |
| 4 | ER_subciclo | arestas_x | G6_1, G6_2, G6_3 | instância | $p$ = 2 e 4 (3 sementes) | 18 |
| 4 | EG_gong | arestas_gong | W4, G5_1 | $p$ e $A$ | $p$ 1 a 6; $A/\max(W)$ 0,5 a 3 | 70 |
| 4 | GM_grover | gm_arestas, gm_fixa | W4, G5_1 | $p$ | 1, 2, 3, 4, 6 | 75 |
| 4 | WS_warm_start | ws_arestas | W4, G5_1 | $\varepsilon$ e $p$ | $\varepsilon$ 0; 0,1; 0,25; 0,5 × $p$ 1, 2, 4 | 120 |

Depois de tirar as repetições (a base aparece em várias baterias), são 934 execuções. O tempo
estimado no pior caso (todas as avaliações usadas), com o tempo por avaliação medido nesta máquina,
é de uns 4,6 horas: fase 1 ≈ 1 h (a maior parte é a E7, 16 *qubits*), fase 2 ≈ 3 min, fase 3
≈ 1,1 h, fase 4 ≈ 2,4 h (a EXY no G5_1, com 16 *qubits*, é 1,5 h). O notebook recalcula isso na
máquina em que for rodar.

A fase 3 roda de qualquer forma, logo depois da fase 2. A ideia inicial era só rodá-la se a
fase 2 mostrasse que fixar a cidade 0 não muda o comportamento em relação ao $n^2$, mas isso
exigiria um critério decidido no meio da execução. Como ela custa pouco mais de uma hora, a
comparação entre fase 2 e fase 3 fica para a análise: se a cidade fixa se comportar diferente do
$n^2$, os resultados da fase 3 valem só para a codificação com a cidade fixa.

## 5. Como rodar

No notebook `evolucao/qaoa_tsp_evolucao.ipynb`, bloco "Execução":

```python
RODAR = True
FASES = (1,)
BATERIAS = None        # ou ["E1_camadas", "E7_W4"]; com lista, FASES é ignorado
PRAZO_MIN = 120        # opcional
```

Ou no terminal, de dentro de `codigo`:

```
python -m qaoa_tsp.execucao --fases 1 --prazo-min 120
python -m qaoa_tsp.execucao --baterias ER_arestas GM_grover
```

Para usar mais de um núcleo, abre-se um terminal por parte. Cada parte pega um pedaço fixo dos
cenários (pelo id), e todas gravam no mesmo `execucoes.csv`, com uma trava na escrita:

```
python -m qaoa_tsp.execucao --fases 1 2 3 4 --parte 0 --partes 2
python -m qaoa_tsp.execucao --fases 1 2 3 4 --parte 1 --partes 2
```

Nesse caso convém limitar o NumPy a uma *thread* por processo (`OMP_NUM_THREADS=1`), senão os
processos disputam os mesmos núcleos e o tempo medido fica distorcido. O número de processos e
de *threads* fica registrado no `ambiente.json`, junto com o commit do código.

O que acontece em cada execução (`execucao.executar`):

1. monta o modelo pelo cenário (codificação, estado inicial, *mixer*, Hamiltoniano, $A$, $\varepsilon$);
2. otimiza: COBYLA com sorteio em $[-\pi,\pi]$ usa o `optimize()` da própria classe; os outros
   otimizadores e pontos iniciais usam a mesma função objetivo;
3. amostra o circuito final com 8192 *shots* (sampler com a semente da execução);
4. calcula as métricas (seção 6) e grava uma linha em `execucoes.csv` e um `.npz` em `brutos/`.

A retomada é automática: antes de rodar, o código olha os ids que já estão em `execucoes.csv`. Se
um cenário der erro, ele vai para `erros.csv` e o resto continua. Com prazo, a execução pode parar
no meio de um cenário: as avaliações já feitas ficam em `parciais/<id>.json` e, na vez seguinte,
o otimizador parte do mesmo ponto inicial e recebe essas avaliações na mesma ordem (a simulação é
exata, então ele pede exatamente os mesmos ângulos), seguindo de onde parou. O resultado é igual
ao de uma execução sem parada; o teste `test_retomada_no_meio_do_cenario_da_o_mesmo_resultado`
confere isso. A coluna `blocos` diz em quantas vezes o cenário rodou, e o tempo de otimização soma
o de todos os blocos.

A E6 (*shots*) roda depois da E1, sem otimizar de novo: `execucao.reamostrar("E1_camadas", p=4)`
reamostra os ângulos guardados com 1024 a 16384 *shots*.

## 6. O que é gravado

`experimentos/resultados/`:

| Arquivo | Conteúdo |
|---|---|
| `ambiente.json` | versões de Python, Qiskit, SciPy e NumPy, sistema, processador, processos em paralelo e commit do código |
| `cenarios.csv` | todos os cenários planejados (id, parâmetros, fase e baterias) |
| `execucoes.csv` | uma linha por execução (parâmetros + métricas) |
| `erros.csv` | cenários que falharam, com a mensagem |
| `parciais/<id>.json` | avaliações de um cenário interrompido pelo prazo (apagado quando ele termina) |
| `brutos/<id>.npz` | histórico de energia, ângulos finais e contagens |
| `reamostragem.csv` | resultados da E6 |
| `tabelas/`, `graficos/` | saída da análise |

Métricas de cada execução (colunas de `execucoes.csv`):

| Grupo | Colunas |
|---|---|
| (a) distância | `distancia_encontrada` (melhor rota válida amostrada), `distancia_media_validas` |
| (b) rotas únicas | `rotas_unicas` |
| (c) aproximação | `taxa_aproximacao`, `taxa_aproximacao_media` |
| (d) melhor solução | `prob_otima` (pelos *shots*), `prob_otima_exata` (pelo vetor de estado), `moda_e_otima` |
| (e) tempo | `tempo_otimizacao_s`, `tempo_amostragem_s`, `nfev` (avaliações), `blocos` |
| viabilidade | `taxa_validas`, `prob_valida_exata`, `prob_valida_acaso` (sorteio uniforme) |
| energia | `energia_final`, `custo_esperado` (energia + constante descartada), `erro_absoluto`, `erro_relativo` |
| circuito | `n_qubits`, `profundidade`, `portas_2q` (transpilado para cx, rz, sx, x) |
| WS-QAOA | `relaxacao_inteira`, `relaxacao_otima` |
| instância | `otimo`, `segunda`, `rotas_distintas` |

Como o Hamiltoniano corrigido é o custo mais uma constante, `custo_esperado` é o valor esperado do
custo com as penalidades. Com $A$ suficiente, o mínimo é a rota ótima e `erro_absoluto` não fica
negativo (com o erro antigo ficava). Na E3, com $A = 0{,}5\max(W)$, ele fica negativo no XY-QAOA:
é o sinal de que a penalidade ficou fraca e o mínimo do Hamiltoniano deixou de ser uma rota.

## 7. Análise (`analise.relatorio()`)

1. junta `execucoes.csv` com `cenarios.csv` (para saber a que bateria cada linha pertence);
2. agrupa por todos os parâmetros menos a semente e tira média, desvio e número de sementes;
3. para cada bateria, monta uma tabela com uma linha por valor do fator que ela varia, separada
   por modelo e instância (as colunas do fator são as que mudam dentro da bateria; na EG, por
   exemplo, $p$ e $A$);
4. grava `tabelas/<bateria>.csv` (tudo), `.md` (resumo) e `.tex` (quadro no formato do artigo, com
   válidas, P(ótima), aproximação média, avaliações e tempo);
5. monta a comparação final (`tabelas/comparacao_final.csv`): para cada modelo, na sua
   configuração base, o $p$ com a maior P(ótima) média no W4;
6. gera os gráficos de P(ótima) e de válidas por camada para cada instância
   (`graficos/camadas_<instância>.png`) e, sob demanda, as curvas de convergência
   (`analise.convergencia(ids)`).

Assim cada quadro do artigo responde a uma pergunta (um fator) e o volume de combinações fica nos
`.csv`, que podem ir para o apêndice.

## 8. Ordem sugerida

1. `pytest` e o notebook PACOTE.
2. Fase 1 (≈ 1 h) e a E6.
3. Fase 2 (≈ 3 min).
4. Fase 3 (≈ 1,1 h).
5. Fase 4 (≈ 2,4 h), podendo ir por bateria.
6. Na análise, conferir se a cidade fixa dá o mesmo comportamento que $n^2$ (fase 2) antes de
   usar as conclusões da fase 3.
7. `analise.relatorio()` e escolha dos quadros que vão para o artigo.
