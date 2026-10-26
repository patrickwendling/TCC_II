# Execução dos cenários: roda um cenário, calcula as métricas e grava tudo.
#
# Arquivos em experimentos/resultados/ (criados na primeira execução):
#   ambiente.json       versões do Python, Qiskit, SciPy, NumPy e a máquina
#   cenarios.csv        todos os cenários planejados (id, parâmetros, baterias)
#   execucoes.csv       uma linha por cenário rodado (parâmetros + métricas)
#   erros.csv           cenários que deram erro (com a mensagem), para não travar o resto
#   brutos/<id>.npz     histórico de energia, ângulos finais e contagens de cada execução
#   reamostragem.csv    bateria de shots (E6), feita sem otimizar de novo
#   parciais/<id>.json  avaliações de um cenário interrompido pelo prazo (some quando ele termina)
#
# Uso no terminal (de dentro da pasta codigo):
#   python -m qaoa_tsp.execucao --fases 1 --prazo-min 120
# Se parar no meio, é só rodar de novo: o que já está em execucoes.csv é pulado. Um cenário
# interrompido pelo prazo continua de onde parou (ver EstimadorRetomavel).
# Para usar mais de um núcleo, abrir um terminal por parte (cada uma pega um pedaço fixo
# dos cenários e todas gravam no mesmo execucoes.csv):
#   python -m qaoa_tsp.execucao --fases 1 2 3 4 --parte 0 --partes 2
#   python -m qaoa_tsp.execucao --fases 1 2 3 4 --parte 1 --partes 2

import argparse
import gc
import json
import os
import platform
import subprocess
import time
import traceback
from datetime import datetime
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from qiskit import transpile
from qiskit.primitives import StatevectorSampler
from qiskit.quantum_info import Statevector

from . import CODIFICACOES
from .cenarios import PASTA_EXPERIMENTOS, carregar_instancias, id_cenario, matriz, todos_os_cenarios

PASTA_RESULTADOS = os.path.join(PASTA_EXPERIMENTOS, "resultados")


def arquivos(pasta=PASTA_RESULTADOS):
    return {k: os.path.join(pasta, v) for k, v in {
        "ambiente": "ambiente.json", "cenarios": "cenarios.csv", "execucoes": "execucoes.csv",
        "erros": "erros.csv", "reamostragem": "reamostragem.csv", "brutos": "brutos"}.items()}


# ------------------------------------------------------------------ montar o modelo
def montar_modelo(c):
    cfg = {"initialize": c["initialize"], "mixer": c["mixer"], "shots": int(c["shots"]),
           "max_iter": int(c["max_aval"]), "hamiltonian": c["hamiltonian"],
           "fator_A": float(c["fator_A"]), "fator_C": float(c["fator_C"]), "epsilon": float(c["epsilon"])}
    Classe = CODIFICACOES[c["codificacao"]]
    m = Classe(p_layers=int(c["p"]), distance=matriz(c["instancia"]), configuration=cfg,
               seed=int(c["semente"]))
    m.sampler = StatevectorSampler(seed=int(c["semente"]))      # amostragem reproduzível
    return m


# ------------------------------------------------------------------ retomada no meio de um cenário
# Com prazo, um cenário pode ser interrompido no meio da otimização. As avaliações já feitas
# (ângulos -> energia) ficam guardadas em parciais/<id>.json. Na próxima vez o otimizador começa
# do mesmo ponto inicial (mesma semente) e, como a simulação é exata e determinística, pede as
# mesmas avaliações na mesma ordem: as guardadas são devolvidas na hora e ele segue de onde
# parou. O resultado é o mesmo de uma execução sem interrupção.
class Interrompido(Exception):
    pass


def _job(energia):
    # imita o retorno do StatevectorEstimator: job.result()[0].data.evs
    return SimpleNamespace(result=lambda: [SimpleNamespace(data=SimpleNamespace(evs=np.float64(energia)))])


class EstimadorRetomavel:
    def __init__(self, opt, prazo=None, salvas=None):
        self.opt, self.base, self.prazo = opt, opt.estimator, prazo
        self.salvas = salvas or {}            # chave -> [energia, segundos]
        self.novas = {}
        self.tempo_reaproveitado = 0.0
        # circuitos com matriz cheia (Grover, Ruan, estado das rotas válidas) ficam presos em
        # referências circulares e o coletor do Python demora a soltar: com 10 qubits a memória
        # sobe uns 100 MB por avaliação. Nesses modelos a coleta é forçada a cada avaliação
        # (inclusive nas reaproveitadas, sem contar o tempo dela duas vezes).
        self.coletar = opt.mixer in ("grover", "ruan") or opt.initialize == "viaveis"
        construir = opt._build_circuit
        def construir_e_lembrar(gammas, betas):
            opt._ultimos_angulos = np.concatenate([np.asarray(gammas, float), np.asarray(betas, float)])
            return construir(gammas, betas)
        opt._build_circuit = construir_e_lembrar

    def run(self, pubs):
        chave = self.opt._ultimos_angulos.tobytes().hex()
        if chave in self.salvas:
            energia, segundos = self.salvas[chave]
            self.tempo_reaproveitado += segundos     # já inclui a coleta feita no bloco original
            if self.coletar:
                t0 = time.perf_counter()
                gc.collect()
                self.tempo_reaproveitado -= time.perf_counter() - t0
            return _job(energia)
        if self.prazo and time.time() > self.prazo:
            raise Interrompido
        t0 = time.perf_counter()
        energia = float(self.base.run(pubs).result()[0].data.evs)
        if self.coletar:
            gc.collect()
        self.novas[chave] = [energia, time.perf_counter() - t0]
        return _job(energia)


def _parcial(pasta, k):
    return os.path.join(pasta, "parciais", k + ".json")


# ------------------------------------------------------------------ otimizadores
def funcao_objetivo(opt):
    p = opt.p_layers
    def f(params):
        qc = opt._build_circuit(params[:p], params[p:])
        energia = float(opt.estimator.run([(qc, opt.hamiltonian)]).result()[0].data.evs)
        opt.historico.append(energia)
        return energia
    return f


def ponto_inicial(opt, tipo, semente):
    p = opt.p_layers
    if tipo == "uniforme_pi":                  # o mesmo sorteio da classe
        np.random.seed(semente)
        return np.random.uniform(-np.pi, np.pi, 2 * p)
    if tipo == "dominios":                     # gamma em [0, 2pi) e beta em [0, pi), como no TCC
        rng = np.random.default_rng(semente)
        return np.concatenate([rng.uniform(0, 2 * np.pi, p), rng.uniform(0, np.pi, p)])
    if tipo == "rampa":                        # gamma sobe e beta desce (evolução adiabática)
        coefs = [abs(w) for w in opt.coeficientes()[1]]
        dg = 0.7 / np.mean(coefs)
        return np.array([(k + 1) / p * dg for k in range(p)] + [(1 - k / p) * 0.7 for k in range(p)])
    if tipo == "constante":
        return np.full(2 * p, 0.5)
    raise ValueError(tipo)


def spsa(f, x0, n_aval, a=0.3, c=0.1, semente=0):
    # gradiente estimado com 2 avaliações por passo, numa direção sorteada
    rng = np.random.default_rng(semente)
    x = np.array(x0, dtype=float)
    passos = max((n_aval - 1) // 2, 1)
    for k in range(passos):
        ak = a / (k + 1 + 0.1 * passos) ** 0.602
        ck = c / (k + 1) ** 0.101
        d = rng.choice([-1.0, 1.0], size=len(x))
        x = x - ak * (f(x + ck * d) - f(x - ck * d)) / (2 * ck) * d
    return x


def adam(f, x0, n_aval, passo=0.1, h=1e-3):
    # gradiente por diferenças finitas: 2 avaliações por parâmetro em cada passo
    x = np.array(x0, dtype=float)
    m, v = np.zeros_like(x), np.zeros_like(x)
    for k in range(1, max(n_aval // (2 * len(x)), 1) + 1):
        g = np.array([(f(x + h * e) - f(x - h * e)) / (2 * h) for e in np.eye(len(x))])
        m = 0.9 * m + 0.1 * g
        v = 0.999 * v + 0.001 * g * g
        x = x - passo * (m / (1 - 0.9 ** k)) / (np.sqrt(v / (1 - 0.999 ** k)) + 1e-8)
    return x


def otimizar(opt, otimizador, n_aval, tipo_inicio, semente):
    if otimizador == "COBYLA" and tipo_inicio == "uniforme_pi":
        opt.max_iter = n_aval
        return opt.optimize()["optimal_params"]        # optimize() da classe, sem mudança
    opt.historico = []
    if tipo_inicio == "incremental":
        # p parte da solução de p-1, com uma camada nova de ângulos zero
        p_total, x, historico = opt.p_layers, None, []
        for p in range(1, p_total + 1):
            opt.p_layers = p
            x0 = ponto_inicial(opt, "uniforme_pi", semente) if x is None else \
                np.concatenate([x[:p - 1], [0.0], x[p - 1:], [0.0]])
            x = minimize(funcao_objetivo(opt), x0, method="COBYLA",
                         options={"maxiter": max(n_aval // p_total, 1)}).x
        opt.p_layers = p_total
        return x
    f = funcao_objetivo(opt)
    x0 = ponto_inicial(opt, tipo_inicio, semente)
    if otimizador == "SPSA":
        return spsa(f, x0, n_aval, semente=semente)
    if otimizador == "ADAM":
        return adam(f, x0, n_aval)
    limite = "maxiter" if otimizador == "COBYLA" else "maxfev"
    return minimize(f, x0, method=otimizador, options={limite: n_aval}).x


# ------------------------------------------------------------------ métricas
def metricas_amostragem(opt, counts, otimo):
    validas, taxa = opt.processar(counts)
    total = sum(counts.values())
    if validas:
        cont_val = sum(s["contagens"] for s in validas)
        dist = min(s["custo"] for s in validas)
        media = sum(s["custo"] * s["contagens"] for s in validas) / cont_val
        mais_frequente = max(validas, key=lambda s: s["contagens"])
        rotas = {tuple(_canonica(s["rota"])) for s in validas}
    else:
        dist = media = np.nan
        mais_frequente, rotas = None, set()
    cont_ot = sum(s["contagens"] for s in validas if abs(s["custo"] - otimo) < 1e-9)
    return {
        "taxa_validas": taxa / 100,
        "distancia_encontrada": dist,                                  # (a)
        "distancia_media_validas": media,
        "rotas_unicas": len(rotas),                                    # (b)
        "taxa_aproximacao": dist / otimo,                              # (c)
        "taxa_aproximacao_media": media / otimo,
        "prob_otima": cont_ot / total,                                 # (d)
        "moda_e_otima": bool(mais_frequente and abs(mais_frequente["custo"] - otimo) < 1e-9),
    }


def _canonica(rota):
    k = rota.index(min(rota))
    r = rota[k:] + rota[:k]
    inv = [r[0]] + r[1:][::-1]
    return min(r, inv)


def metricas_estado(opt, params, otimo):
    # sem ruído de amostragem: tiradas direto do vetor de estado final
    p = opt.p_layers
    psi = Statevector.from_instruction(opt._build_circuit(params[:p], params[p:]))
    probs = psi.probabilities()
    validos = opt.indices_validos()
    otimos = [k for k in validos if abs(opt.custo_rota(opt.decodificar(k)) - otimo) < 1e-9]
    energia = float(np.real(psi.expectation_value(opt.hamiltonian)))
    constante = opt.constante_energia()
    custo_esperado = energia + constante
    return {
        "energia_final": energia,
        "custo_esperado": custo_esperado,                        # <C> com penalidades
        "erro_absoluto": custo_esperado - otimo,
        "erro_relativo": (custo_esperado - otimo) / otimo,
        "prob_valida_exata": float(probs[validos].sum()),
        "prob_otima_exata": float(probs[otimos].sum()),
    }


def recursos(opt):
    # qubits, profundidade e portas de 2 qubits depois de transpilar para cx/rz/sx/x.
    # Mixers com matriz cheia (grover, ruan, viaveis) não são decompostos: ficam vazios.
    p = opt.p_layers
    qc = opt._build_circuit(np.full(p, 0.1), np.full(p, 0.1))
    grandes = [i for i in qc.data if i.operation.name == "unitary" and i.operation.num_qubits > 5]
    if grandes:
        return {"profundidade": np.nan, "portas_2q": np.nan}
    qt = transpile(qc, basis_gates=["cx", "rz", "sx", "x"], optimization_level=0)
    return {"profundidade": qt.depth(lambda i: i.operation.name != "barrier"),
            "portas_2q": qt.count_ops().get("cx", 0)}


def info_relaxacao(opt, otimo):
    # só no WS-QAOA: a relaxação já é a rota ótima? (se for, o warm start parte da resposta)
    if opt.initialize != "warm_start":
        return {"relaxacao_inteira": np.nan, "relaxacao_otima": np.nan}
    c = opt.relaxacao()
    inteira = bool(np.all(np.isclose(c, 0) | np.isclose(c, 1)))
    k = sum(1 << q for q, v in enumerate(c) if v > 0.5)
    rota = opt.decodificar(k)
    return {"relaxacao_inteira": inteira,
            "relaxacao_otima": bool(rota is not None and abs(opt.custo_rota(rota) - otimo) < 1e-9)}


# ------------------------------------------------------------------ uma execução
def executar(c, pasta=PASTA_RESULTADOS, prazo=None):
    # prazo: instante (time.time()) a partir do qual não começa avaliação nova
    arq = arquivos(pasta)
    os.makedirs(arq["brutos"], exist_ok=True)
    inst = carregar_instancias()[c["instancia"]]
    otimo = inst["otimo"]
    opt = montar_modelo(c)
    k = id_cenario(c)

    parcial = _parcial(pasta, k)
    anterior = {"avaliacoes": {}, "blocos": 0}
    if os.path.exists(parcial):
        with open(parcial, encoding="utf-8") as f:
            anterior = json.load(f)
    est = EstimadorRetomavel(opt, prazo, anterior["avaliacoes"])
    opt.estimator = est
    t0 = time.perf_counter()
    try:
        params = otimizar(opt, c["otimizador"], int(c["max_aval"]), c["ponto_inicial"], int(c["semente"]))
    except Interrompido:
        os.makedirs(os.path.dirname(parcial), exist_ok=True)
        with open(parcial, "w", encoding="utf-8") as f:
            json.dump({"avaliacoes": {**anterior["avaliacoes"], **est.novas},
                       "blocos": anterior["blocos"] + 1}, f)
        raise
    # tempo de otimização como se tivesse rodado de uma vez: o deste bloco mais o das
    # avaliações reaproveitadas dos blocos anteriores
    t_otim = time.perf_counter() - t0 + est.tempo_reaproveitado
    historico = np.array(opt.historico)
    p = opt.p_layers
    t0 = time.perf_counter()
    counts = dict(opt.get_solution(params[:p], params[p:]))
    t_amos = time.perf_counter() - t0

    chaves = np.array([int(b, 2) for b in counts], dtype=np.int64)
    np.savez_compressed(os.path.join(arq["brutos"], k + ".npz"), historico=historico, params=params,
                        contagens_k=chaves, contagens_v=np.array(list(counts.values())))
    linha = {"id": k, **{key: c[key] for key in c if key not in ("id", "baterias", "fase")},
             "data_hora": datetime.now().isoformat(timespec="seconds"),
             "n_qubits": opt.n_qubits, "otimo": otimo, "segunda": inst["segunda"],
             "rotas_distintas": inst["rotas_distintas"],
             "prob_valida_acaso": len(opt.indices_validos()) / 2 ** opt.n_qubits,
             **metricas_amostragem(opt, counts, otimo), **metricas_estado(opt, params, otimo),
             "nfev": len(historico), "tempo_otimizacao_s": t_otim, "tempo_amostragem_s": t_amos,
             "blocos": anterior["blocos"] + 1, **recursos(opt), **info_relaxacao(opt, otimo)}
    anexar_csv([linha], arq["execucoes"])
    if os.path.exists(parcial):
        os.remove(parcial)
    return linha


# ------------------------------------------------------------------ gravação com trava
# Com mais de um processo gravando no mesmo csv, cada linha é escrita com uma trava
# (arquivo .trava criado de forma exclusiva), para não misturar linhas nem repetir o cabeçalho.
def _travar(arquivo, espera=60):
    trava = arquivo + ".trava"
    fim = time.time() + espera
    while True:
        try:
            return os.open(trava, os.O_CREAT | os.O_EXCL | os.O_WRONLY), trava
        except FileExistsError:
            if time.time() > fim:                    # trava esquecida por um processo morto
                os.remove(trava)
            time.sleep(0.05)


def _soltar(fd, trava):
    os.close(fd)
    os.remove(trava)


def anexar_csv(linhas, arquivo):
    fd, trava = _travar(arquivo)
    try:
        pd.DataFrame(linhas).to_csv(arquivo, mode="a", header=not os.path.exists(arquivo), index=False)
    finally:
        _soltar(fd, trava)


# ------------------------------------------------------------------ várias execuções
def versao_codigo():
    # commit do repositório e se havia mudança não commitada no código
    raiz = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    try:
        rodar = lambda *a: subprocess.run(["git", *a], cwd=raiz, capture_output=True, text=True,
                                          timeout=20).stdout.strip()
        commit = rodar("rev-parse", "--short", "HEAD")
        sujo = bool(rodar("status", "--porcelain", "--", "qaoa_tsp"))
        return {"commit": commit or None, "codigo_alterado_sem_commit": sujo}
    except Exception:
        return {"commit": None, "codigo_alterado_sem_commit": None}


def registrar_ambiente(pasta=PASTA_RESULTADOS, partes=1):
    # a primeira execução fica registrada; as seguintes só atualizam a data da última
    import qiskit, scipy
    os.makedirs(pasta, exist_ok=True)
    arq = arquivos(pasta)["ambiente"]
    agora = datetime.now().isoformat(timespec="seconds")
    if os.path.exists(arq):
        with open(arq, encoding="utf-8") as f:
            info = json.load(f)
    else:
        info = {"python": platform.python_version(), "qiskit": qiskit.__version__, "scipy": scipy.__version__,
                "numpy": np.__version__, "sistema": platform.platform(), "processador": platform.processor(),
                "cpus": os.cpu_count(), "threads_blas": os.environ.get("OMP_NUM_THREADS"),
                "processos_em_paralelo": partes, **versao_codigo(), "inicio": agora}
    v = versao_codigo()                      # se o código mudou no meio, o commit novo fica anotado
    if v["commit"] and v["commit"] != info.get("commit") and v["commit"] not in info.get("commits_seguintes", []):
        info.setdefault("commits_seguintes", []).append(v["commit"])
    info["ultima_execucao"] = agora
    with open(arq, "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1)
    return info


def salvar_cenarios(cenarios, pasta=PASTA_RESULTADOS):
    os.makedirs(pasta, exist_ok=True)
    df = pd.DataFrame(cenarios)
    df["baterias"] = df["baterias"].apply(lambda b: ";".join(b))
    df.to_csv(arquivos(pasta)["cenarios"], index=False)
    return df


def feitos(pasta=PASTA_RESULTADOS):
    arq = arquivos(pasta)["execucoes"]
    if not os.path.exists(arq):
        return set()
    fd, trava = _travar(arq)                         # não ler no meio de uma gravação
    try:
        return set(pd.read_csv(arq, usecols=["id"])["id"])
    finally:
        _soltar(fd, trava)


def da_parte(c, parte, partes):
    # divisão fixa pelo id: a mesma em qualquer retomada, sem dois processos no mesmo cenário
    return int(c["id"], 16) % partes == parte


def executar_lista(cenarios, prazo_min=None, pasta=PASTA_RESULTADOS, mostrar=True, parte=0, partes=1):
    # roda só o que falta; para quando passar do prazo e continua de onde parou na próxima vez
    # (inclusive no meio de um cenário)
    registrar_ambiente(pasta, partes)
    ja = feitos(pasta)
    faltam = []
    for c in cenarios:                               # sem repetir (nem o que já está no csv)
        if c["id"] not in ja and da_parte(c, parte, partes):
            faltam.append(c)
            ja.add(c["id"])
    inicio = time.time()
    prazo = inicio + 60 * prazo_min if prazo_min else None
    for i, c in enumerate(faltam):
        try:
            if prazo and time.time() > prazo:
                raise Interrompido
            executar(c, pasta, prazo)
        except Interrompido:
            if mostrar:
                print(f"parou pelo prazo: faltam {len(faltam) - i} de {len(faltam)}")
            return False
        except Exception as e:                       # registra e segue para o próximo
            anexar_csv([{"id": c["id"], "erro": repr(e), "detalhe": traceback.format_exc()[-800:],
                         "data_hora": datetime.now().isoformat(timespec="seconds")}], arquivos(pasta)["erros"])
        if mostrar and (i + 1) % 10 == 0:
            print(f"{i + 1}/{len(faltam)} ({(time.time() - inicio) / 60:.1f} min)")
    if mostrar:
        print(f"concluído: {len(faltam)} rodados agora")
    return True


def executar_baterias(nomes=None, fases=(1,), prazo_min=None, pasta=PASTA_RESULTADOS, parte=0, partes=1):
    # com nomes de baterias, roda essas (de qualquer fase); sem nomes, roda as fases pedidas
    todos = todos_os_cenarios((1, 2, 3, 4))
    if parte == 0:
        salvar_cenarios(todos, pasta)
    if nomes:
        cenarios = [c for c in todos if set(c["baterias"]) & set(nomes)]
    else:
        cenarios = [c for c in todos if c["fase"] in fases]
    return executar_lista(cenarios, prazo_min, pasta, parte=parte, partes=partes)


# ------------------------------------------------------------------ E6: shots (sem otimizar de novo)
def reamostrar(bateria_origem="E1_camadas", p=4, shots=(1024, 2048, 4096, 8192, 16384),
               pasta=PASTA_RESULTADOS):
    arq = arquivos(pasta)
    df = pd.read_csv(arq["execucoes"])
    cen = pd.read_csv(arq["cenarios"])
    ids = set(cen[cen["baterias"].str.contains(bateria_origem)]["id"])
    base = df[df["id"].isin(ids) & (df["p"] == p)]
    linhas = []
    for _, r in base.iterrows():
        c = r.to_dict()
        params = np.load(os.path.join(arq["brutos"], c["id"] + ".npz"))["params"]
        for s in shots:
            opt = montar_modelo({**c, "shots": s})
            counts = dict(opt.get_solution(params[:p], params[p:]))
            linhas.append({"id_origem": c["id"], "modelo": c["modelo"], "instancia": c["instancia"],
                           "semente": c["semente"], "shots": s, **metricas_amostragem(opt, counts, c["otimo"])})
    out = pd.DataFrame(linhas)
    out.to_csv(arq["reamostragem"], index=False)
    return out


# ------------------------------------------------------------------ estimativa de tempo
TEMPO_REF = {}      # (codificação, n, mixer) -> (segundos com p=1, segundos a mais por camada)


def _chave_tempo(c):
    return (c["codificacao"], int(c["n"]), c["mixer"], c["initialize"])


def calibrar(cenarios, repeticoes=2):
    # mede o tempo de uma avaliação com p = 1 e p = 3 para cada tipo de circuito
    for c in cenarios:
        chave = _chave_tempo(c)
        if chave in TEMPO_REF:
            continue
        t = []
        for p in (1, 3):
            opt = montar_modelo({**c, "p": p})
            g = np.full(p, 0.3)
            run = lambda: opt.estimator.run([(opt._build_circuit(g, g), opt.hamiltonian)]).result()
            run()
            t0 = time.perf_counter()
            for _ in range(repeticoes):
                run()
            t.append((time.perf_counter() - t0) / repeticoes)
        TEMPO_REF[chave] = (t[0], max((t[1] - t[0]) / 2, 0.0))
    return TEMPO_REF


def estimar(c):
    # segundos de uma execução: avaliações x tempo por avaliação (calibrar antes)
    t1, dt = TEMPO_REF[_chave_tempo(c)]
    return int(c["max_aval"]) * (t1 + (int(c["p"]) - 1) * dt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="roda as baterias de teste")
    ap.add_argument("--fases", type=int, nargs="+", default=[1])
    ap.add_argument("--baterias", nargs="*", default=None)
    ap.add_argument("--prazo-min", type=float, default=None)
    ap.add_argument("--parte", type=int, default=0)
    ap.add_argument("--partes", type=int, default=1)
    a = ap.parse_args()
    executar_baterias(a.baterias, tuple(a.fases), a.prazo_min, parte=a.parte, partes=a.partes)
