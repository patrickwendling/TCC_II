# QAOA para o TSP, a partir do código de referência, separado por assunto:
#   modelo.py            classe QAOATSP (codificação de Lucas com n² qubits, mesma interface
#                        e mesmo fluxo da referência)
#   codificacoes.py      outras codificações: cidade 0 fixa ((n-1)² qubits) e arestas
#   hamiltonianos.py     formulações do Hamiltoniano de custo
#   polinomio.py         polinômio em x e conversão para Z (usado pelas formulações novas)
#   estados_iniciais.py  hadamard, dicke, rota_classica, viaveis, warm_start
#   mixers.py            X, XY, XY_anel, XY_simultaneo, grover, ruan, warm_start
#   posprocessamento.py  rotas válidas e rotas equivalentes
#   registro.py          escolha das peças pelo nome
#   experimentos.py      experimentos da referência, com os parâmetros e métricas do plano
#   cenarios.py          instâncias, modelos e baterias: gera todos os cenários de teste
#   execucao.py          roda um cenário, calcula as métricas e grava os resultados
#   analise.py           junta os resultados e monta as tabelas e os gráficos
#   validacao.py         confere os resultados contra a teoria

from .modelo import QAOATSP
from .codificacoes import QAOATSPPosicaoFixa, QAOATSPArestas
from .posprocessamento import processar_e_filtrar_resultados, canonicalizar_rota, agrupar_rotas_equivalentes
from .hamiltonianos import HAMILTONIANOS
from .estados_iniciais import ESTADOS_INICIAIS
from .mixers import MIXERS

CODIFICACOES = {"n2": QAOATSP, "fixa": QAOATSPPosicaoFixa, "arestas": QAOATSPArestas}
