# Código da etapa prática

```
codigo/
├── base_orientador/  código de referência (não alterar) e a versão que usa o pacote
├── qaoa_tsp/         código de referência organizado e as evoluções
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

A correção do termo linear das restrições de Lucas ($-A$ para $+A/2$) já está aplicada. A versão
antiga continua como `lucas_referencia`, só para comparar com o código de referência.
