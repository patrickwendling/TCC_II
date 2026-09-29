# Métricas e análises

O que medir em cada execução, como calcular e onde guardar. O plano de quais execuções fazer
está em `PLANO_EXPERIMENTOS.md`. Nada disso está implementado ainda: `qaoa_tsp/experimentos.py`
só tem o experimento da referência, com os nomes das métricas reservados em `METRICAS`. Hoje
vêm preenchidas só a taxa de válidas, as rotas agrupadas e a energia; o resto fica em branco até
o plano ser aprovado.

## Critérios

| | Critério | Como calcula | Ideal |
|---|---|---|---|
| (a) | Distância | menor custo entre as rotas válidas medidas; também a média ponderada pelas contagens | igual ao ótimo |
| (b) | Rotas únicas | rotas diferentes depois de juntar as equivalentes (`agrupar_rotas_equivalentes`) | — |
| (c) | Taxa de aproximação | distância encontrada ÷ ótimo; também a versão com a média | 1,0 |
| (d) | P(melhor solução) | contagens da rota ótima ÷ total de shots | 1,0 |
| (e) | Tempo | `perf_counter_ns` em volta da otimização e da amostragem, em ms | menor |

Métricas que não estavam na lista e entram:

- **Taxa de amostras válidas**, sempre ao lado da chance por sorteio (1,17% no W3, 0,037%
  no W4), senão o número não diz nada.
- **Número de avaliações (`nfev`)**, que é o custo real. Vem do tamanho do histórico, porque
  o `optimize()` não devolve.
- **Histórico de energia e ângulos finais**, um `.npz` por execução. Serve para as curvas de
  convergência e para reamostrar sem otimizar de novo (E6).
- **Recursos do circuito**: qubits, profundidade e portas de 2 qubits depois de transpilar
  para `cx`, `rz`, `sx`, `x`. É o que compara as evoluções entre si.

## Energia (análise 3)

- `energia_final`: $\langle H\rangle$ exato nos ângulos finais.
- `energia_rota_otima`: menor energia do $H$ entre as cadeias que são rota.
- `erro_absoluto` = `energia_final` − `energia_rota_otima`.
- `erro_relativo` = `erro_absoluto` ÷ |`energia_rota_otima`|.

Dois cuidados:

- **Hamiltoniano.** Com o termo linear atual (erro do código de referência) a energia pode
  ficar abaixo da melhor rota (erro negativo), porque existem cadeias inválidas com energia
  menor. Só faz sentido depois da correção.
- **Termo constante.** As constantes do $H$ são descartadas (convenção do Qiskit), então o zero
  da energia é arbitrário. O erro relativo tem que usar a energia da melhor rota como referência,
  ou somar o deslocamento para comparar com o custo esperado.

Também ficam guardados `energia_minima_H`, `fundamental_e_rota` e `menor_energia_invalida`,
que mostram se a condição de Lucas vale.

## As três análises

| Análise | Pergunta | Baterias | O que sai |
|---|---|---|---|
| 1. Mixer, inicializador e camadas | O ganho vem do estado inicial, do mixer ou das camadas? Melhora sempre com $p$? | E1, E2, E7 | válidas e P(ótima) × $p$; tabela das 4 combinações |
| 2. Otimizadores e avaliações | Qual otimizador rende mais por avaliação? Quantas bastam? O ponto inicial importa? | E4a, E4b, E5 | curvas energia × avaliações; tabela por otimizador |
| 3. Energia | Quão perto a energia chega da melhor rota, em função de $p$ e de $A$? | E1, E3, E7 | erro absoluto e relativo × $p$ e × $A$ |

Nas evoluções as mesmas três análises se repetem, e a comparação final junta todos os
modelos numa tabela só.

## Onde fica (proposta)

`experimentos/resultados/`, vazia por enquanto. A ideia é gravar uma linha por execução num CSV
(parâmetros + métricas) e o histórico de energia de cada execução num arquivo separado, com uma
coluna `modelo` para separar as evoluções. Ainda não implementado.

Colunas previstas:

| Grupo | Colunas |
|---|---|
| identificação | `modelo`, `instancia`, `n_cidades`, `semente` |
| parâmetros | `p_layers`, `initialize`, `mixer`, `hamiltonian`, `fator_A`, `otimizador`, `max_iter`, `ponto_inicial`, `shots` |
| referência | ótimo por força bruta, rotas possíveis, chance de rota válida por sorteio |
| (a)–(d) | distância encontrada, rotas únicas, taxa de aproximação, P(melhor solução), taxa de válidas |
| energia | energia final, energia da melhor rota, erro absoluto e relativo |
| custo e (e) | número de avaliações, tempo, qubits, profundidade, portas de 2 qubits |

## Cuidados

- Com 3 cidades a taxa de aproximação é sempre 1,0, rotas únicas é sempre 1 e P(ótima) é
  igual à taxa de válidas. Esses critérios só servem a partir do W4.
- Mesmo no W4, com 8192 shots a rota ótima quase sempre aparece, então a taxa de
  aproximação pela melhor rota tende a 1,0. A versão pela média é a que separa.
- No GM-QAOA toda amostra deveria ser válida, então lá a taxa de válidas é só teste de
  sanidade.

## Antes de rodar uma bateria

- [ ] a correção do Hamiltoniano já foi aplicada?
- [ ] a semente vai para a classe e para o sampler?
- [ ] a coluna `modelo` foi trocada, se for outra evolução?
- [ ] a referência clássica da instância foi conferida?
- [ ] a validação do notebook rodou de novo depois das mudanças?
