# Código da etapa prática: o que é o quê

```
codigo/
├── base_orientador/  ← CÓDIGO DE REFERÊNCIA (NÃO ALTERAR)
├── qaoa_tsp/         ← pacote com o código de referência organizado + experimentos
├── evolucao/         ← notebook de trabalho
└── experimentos/     ← plano, métricas e (depois) resultados
```

## base_orientador

| Arquivo | Papel |
|---|---|
| `qaoa_fahri_adjusted_2_REFERENCIA.ipynb` | Código de referência (classe `QAOATSP`). Toda evolução é comparada com ele, nas mesmas instâncias e sementes. Não é editado. |
| `qaoa_fahri_adjusted_2_PACOTE.ipynb` | O mesmo notebook, com a classe e as funções vindo do pacote `qaoa_tsp`. Roda o mesmo experimento e, no fim, compara lado a lado com a classe carregada do notebook de referência (tudo sai igual). |

## qaoa_tsp

O código de referência separado por assunto. A divisão segue as peças do QAOA (estado
inicial, Hamiltoniano de custo e mixer), que são escolhidas pelo nome no mesmo dicionário de
configuração que o código de referência já usava.

| Arquivo | Papel |
|---|---|
| `modelo.py` | Classe `QAOATSP`, com a mesma interface e o mesmo fluxo do original |
| `hamiltonianos.py` | Hamiltoniano de custo (`'lucas'`, o do código de referência) |
| `estados_iniciais.py` | `'hadamard'` e `'dicke'` |
| `mixers.py` | `'X'` e `'XY'` |
| `posprocessamento.py` | As três funções de pós-processamento do código de referência |
| `registro.py` | Liga o nome da configuração à função de cada peça |
| `experimentos.py` | O experimento da referência (`experiments`, `configurations`), com os parâmetros do plano no valor padrão da referência e os campos das métricas novas em branco |

Como evoluir:

- estado inicial, mixer ou Hamiltoniano novo: uma função registrada no módulo certo, usada
  pelo nome na configuração (ex.: `'mixer': 'XY_anel'`);
- codificação nova (arestas, $(n-1)^2$): subclasse de `QAOATSP` com `_numero_qubits`, `idx`,
  `processar` e `indices_validos` próprios.

Depois de mexer no pacote, rodar de novo o `base_orientador/qaoa_fahri_adjusted_2_PACOTE.ipynb`.
Enquanto a correção do Hamiltoniano não for aplicada, a comparação tem que dar tudo igual à referência.

## evolucao

`qaoa_tsp_evolucao.ipynb`, em três partes:

1. a organização do pacote e o experimento da referência, chamado por `qaoa_tsp/experimentos.py`;
2. validação: o código de referência foi conferido contra o Qiskit e os artigos; sobrou 1 erro
   (termo linear do Hamiltoniano), mostrado lado a lado com a versão correta. Nada foi corrigido;
3. plano de experimentos: métricas, análises, baterias do modelo atual e das evoluções
   (arestas, GM-QAOA, XY-QAOA, WS-QAOA, Gong). Nada foi rodado.

## experimentos

| Arquivo | Papel |
|---|---|
| `PLANO_EXPERIMENTOS.md` | O que variar, com quais valores e em que ordem |
| `METRICAS_E_ANALISES.md` | O que medir, como calcular e como guardar |
| `resultados/` | Vazia até a correção do Hamiltoniano ser decidida |
