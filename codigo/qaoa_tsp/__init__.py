# QAOA para o TSP, a partir do código de referência, separado por assunto:
#   modelo.py            classe QAOATSP (mesma interface e mesmo fluxo do original)
#   hamiltonianos.py     Hamiltoniano de custo (Lucas, 2014)
#   estados_iniciais.py  hadamard e dicke
#   mixers.py            X e XY
#   posprocessamento.py  rotas válidas e rotas equivalentes
#   registro.py          escolha das peças pelo nome
#   experimentos.py      experimentos da referência, com os parâmetros e métricas do plano

from .modelo import QAOATSP
from .posprocessamento import processar_e_filtrar_resultados, canonicalizar_rota, agrupar_rotas_equivalentes
from .hamiltonianos import HAMILTONIANOS
from .estados_iniciais import ESTADOS_INICIAIS
from .mixers import MIXERS
