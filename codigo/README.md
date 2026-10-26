# Código da etapa prática: o que é o quê

```
codigo/
├── base_orientador/  ← CÓDIGO DE REFERÊNCIA (NÃO ALTERAR)
├── qaoa_tsp/         ← pacote com o código de referência organizado, as evoluções e os testes
├── testes/           ← testes do pacote (pytest)
├── evolucao/         ← notebook de trabalho
└── experimentos/     ← instâncias, roteiro, plano, métricas e resultados
```

## base_orientador

| Arquivo | Papel |
|---|---|
| `qaoa_fahri_adjusted_2_REFERENCIA.ipynb` | Código de referência (classe `QAOATSP`). Não é editado. |
| `qaoa_fahri_adjusted_2_PACOTE.ipynb` | O mesmo notebook com a classe vindo do pacote `qaoa_tsp`. Roda o mesmo experimento (já com o Hamiltoniano corrigido) e compara lado a lado com a classe carregada do notebook de referência, usando `'lucas_referencia'` (tudo sai igual). No fim mostra o que a correção muda. |

## qaoa_tsp

O código de referência separado por assunto, mais as evoluções. As peças do QAOA (estado inicial,
Hamiltoniano de custo e *mixer*) são escolhidas pelo nome no mesmo dicionário de configuração que o
código de referência já usava.

| Arquivo | Papel |
|---|---|
| `modelo.py` | Classe `QAOATSP`: codificação de Lucas com $n^2$ qubits, mesma interface e fluxo da referência |
| `codificacoes.py` | `QAOATSPPosicaoFixa` (cidade 0 fixa, $(n-1)^2$ qubits) e `QAOATSPArestas` (um qubit por aresta) |
| `hamiltonianos.py` | `lucas` (corrigido), `lucas_referencia` (o antigo), `lucas_sem_posicao`, `custo`, `arestas` (grau + subciclo), `arestas_gong` |
| `polinomio.py` | Polinômio em x e conversão $x = (1 - Z)/2$ de qualquer grau, usada pelas formulações novas |
| `estados_iniciais.py` | `hadamard`, `dicke`, `rota_classica`, `viaveis`, `warm_start` |
| `mixers.py` | `X`, `XY`, `XY_anel`, `XY_simultaneo`, `grover`, `ruan`, `warm_start` |
| `posprocessamento.py` | As três funções de pós-processamento do código de referência |
| `registro.py` | Liga o nome da configuração à função de cada peça |
| `experimentos.py` | O experimento da referência, com os parâmetros do plano no valor padrão |
| `cenarios.py` | Instâncias, modelos e baterias; gera todos os cenários de teste |
| `execucao.py` | Roda um cenário, calcula as métricas, grava os resultados (com retomada) |
| `analise.py` | Média e desvio nas sementes, tabela por bateria, quadros em LaTeX e gráficos |
| `validacao.py` | Conferência dos resultados contra a teoria (amostragem, acaso, mínimo do Hamiltoniano, equivalências, portas) |

A correção do termo linear das restrições (o código de referência usava $-A$ no lugar de $+A/2$)
já está aplicada em `lucas`.

Como evoluir:

- estado inicial, *mixer* ou Hamiltoniano novo: uma função registrada no módulo certo, usada pelo
  nome na configuração;
- codificação nova: subclasse de `QAOATSP` com `_numero_qubits`, `qubit_de`, `polinomio`,
  `decodificar`, `indice_rota` e `indices_validos` próprios.

Dependências nas versões testadas: `pip install -r requirements.txt`. Depois de mexer no pacote:
`python -m pytest testes -q` (de dentro de `codigo`) e o notebook PACOTE.

## evolucao

`qaoa_tsp_evolucao.ipynb`: organização do pacote, experimento da referência e os blocos dos testes
(instâncias, modelos, baterias com tempo estimado, execução e análise), seguidos dos resultados e da
conferência contra a teoria. A execução só recomeça com `RODAR = True`.

## experimentos

| Arquivo | Papel |
|---|---|
| `ROTEIRO_TESTES.md` | Passo a passo de como os testes são rodados, gravados e analisados |
| `PLANO_EXPERIMENTOS.md` | O que vai ser comparado e por quê |
| `METRICAS_E_ANALISES.md` | O que é medido e como vira tabela |
| `instancias.json` | Matrizes de distância (W3, W4 e as geradas) |
| `resultados/` | Resultados das 934 execuções: `execucoes.csv`, dados brutos, tabelas e gráficos |
