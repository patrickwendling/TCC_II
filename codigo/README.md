# Código da etapa prática

```
codigo/
├── qaoa_tsp/         pacote com os modelos (M1 é a implementação de referência) e as variações
├── testes/           testes do pacote
├── evolucao/         notebook de trabalho, com os resultados
└── experimentos/     instâncias e resultados
```

## Como usar

De dentro da pasta `codigo`:

```
pip install -r requirements.txt
python -m pytest testes -q
python -m qaoa_tsp.execucao --fases 1 2 3 4
```

O último comando roda todos os experimentos e continua de onde parou se for interrompido. Os resultados
ficam em `experimentos/resultados/` (`execucoes.csv`, dados brutos, tabelas e gráficos), e a
análise e a conferência com a teoria estão no fim de `evolucao/qaoa_tsp_evolucao.ipynb`. Os gráficos do artigo são gerados por
`python -m qaoa_tsp.figuras`.

No Hamiltoniano de Lucas, o termo linear das restrições entra como $+A/2$ no coeficiente de $Z$,
pela substituição $x = (1 - Z)/2$.
