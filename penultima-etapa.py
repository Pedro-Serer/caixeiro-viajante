from collections import defaultdict, deque
from itertools import combinations, permutations
import itertools


def is_valid_path(perm, adj):
    """Retorna True se todos os vertices consecutivos em perm forem adjacentes em adj."""
    for a, b in zip(perm, perm[1:]):
        if b not in adj[a]:
            return False
    return True


def construct_j_set(graph):
    """Constroi J: todas as trincas ordenadas (u, v, w) de vertices distintos com u->v e v->w."""
    adj = {idx: viz for _, idx, viz in graph}
    valid_triplets = []
    indices = [idx for _, idx, _ in graph]

    for comb in combinations(indices, 3):
        for perm in permutations(comb):
            if is_valid_path(perm, adj):
                valid_triplets.append(list(perm))

    return valid_triplets


def build_adj(triples, adj):
    """Constroi os arcos de ADJ entre indices de trincas em J."""
    adj_triples = {i: [] for i in range(len(triples))}

    for i, j in itertools.product(range(len(triples)), repeat=2):
        if i == j:
            continue

        t1, t2 = triples[i], triples[j]
        if t1[1] == t2[0] and t1[2] == t2[1] and t2[2] not in t1:
            if t2[2] in adj[t1[2]]:
                adj_triples[i].append(j)

    return adj_triples


def build_pred(adj_triples):
    """Constroi PRED[u] (arestas reversas em ADJ)."""
    m = len(adj_triples)
    pred = {u: [] for u in range(m)}
    for v, succs in adj_triples.items():
        for u in succs:
            pred[u].append(v)
    return pred


def bfs_alcancavel(start, grafo_dirigido):
    """Retorna o conjunto de vertices alcancaveis a partir de `start` (incluindo `start`)."""
    visitado = {start}
    fila = deque([start])
    while fila:
        atual = fila.popleft()
        for viz in grafo_dirigido.get(atual, []):
            if viz not in visitado:
                visitado.add(viz)
                fila.append(viz)
    return visitado


def dp_camadas_e_segmentos(adj_triples, pred, K):
    """Calcula F_i(x), B_r(x) e W_d(x, y) sobre ADJ para cadeias de K trincas."""
    m = len(adj_triples)

    F_curr = {x: 1 for x in range(m)}
    camadas_F = {1: F_curr}
    for i in range(1, K):
        F_next = {u: 0 for u in range(m)}
        for u in range(m):
            for v in pred[u]:
                F_next[u] += F_curr[v]
        F_curr = F_next
        camadas_F[i + 1] = F_curr

    B_curr = {x: 1 for x in range(m)}
    camadas_B = {1: B_curr}
    for r in range(1, K):
        B_next = {x: 0 for x in range(m)}
        for x, succs in adj_triples.items():
            for y in succs:
                B_next[x] += B_curr[y]
        B_curr = B_next
        camadas_B[r + 1] = B_curr

    W = {}
    W[0] = [[1 if x == y else 0 for y in range(m)] for x in range(m)]
    for d in range(K - 1):
        W_next = [[0 for _ in range(m)] for _ in range(m)]
        for x, succs in adj_triples.items():
            for z in succs:
                for y in range(m):
                    W_next[x][y] += W[d][z][y]
        W[d + 1] = W_next

    return camadas_F, camadas_B, W


def incompatibilidade_trincas(t1, t2):
    """Indicador Gamma(t1, t2): 1 se a ultima coordenada de t2 pertence a t1."""
    return 1 if t2[2] in t1 else 0


def r_da_cadeia(cadeia, triples):
    """Calcula r(C) = sum_{1 <= i < j <= K} Gamma(T_i, T_j) diretamente sobre uma cadeia C."""
    conflitos = 0
    k_len = len(cadeia)
    for i in range(k_len):
        for j in range(i + 1, k_len):
            conflitos += incompatibilidade_trincas(triples[cadeia[i]], triples[cadeia[j]])
    return conflitos


def menor_distancia_arcos(adj_triples, u, t, S_permitidos):
    """Menor quantidade de arcos de u ate t no subdigrafo induzido por S_permitidos U {u, t}."""
    J_prime = set(S_permitidos) | {u, t}
    if u not in J_prime or t not in J_prime:
        return None
    if u == t:
        return 0

    dist = {u: 0}
    fila = deque([u])
    while fila:
        atual = fila.popleft()
        for prox in adj_triples.get(atual, []):
            if prox in J_prime and prox not in dist:
                dist[prox] = dist[atual] + 1
                if prox == t:
                    return dist[prox]
                fila.append(prox)
    return None


def bifurcacoes_no_intervalo(origem, destino, alc_direta, alc_reversa, bifurcacoes_set):
    """Bifurcacoes alcancaveis a partir de `origem` que alcancam `destino`."""
    if destino not in alc_direta[origem]:
        return []
    alc_orig = alc_direta[origem]
    alc_dest = alc_reversa[destino]
    return [
        f"b_{b}"
        for b in sorted(bifurcacoes_set)
        if b in alc_orig and b in alc_dest
    ]


def construir_A_R(
    m,
    u,
    t,
    K,
    pos_i,
    x,
    pos_j,
    y,
    S_permitidos=None,
    restricoes_passo=None,
):
    """Constroi A_R[r] (1-indexado em r = 1..K) respeitando as restricoes do registro R."""
    base = set(range(m)) if S_permitidos is None else set(S_permitidos)
    base.update({u, t, x, y})

    A_R = {}
    for r in range(1, K + 1):
        permitidos = set(base)
        if restricoes_passo and r in restricoes_passo:
            permitidos &= set(restricoes_passo[r])
        if r == 1:
            permitidos &= {u}
        if r == K:
            permitidos &= {t}
        if r == pos_i:
            permitidos &= {x}
        if r == pos_j:
            permitidos &= {y}
        A_R[r] = permitidos
    return A_R


def construir_dag_e_testemunha_R(adj_triples, u, t, K, A_R):
    """
    Primeira DP: calcula F_R[r, v] e G_R[r, v], extrai a primeira testemunha C_0
    e constroi o DAG compacto de R representando exatamente F_R.
    """
    m = len(adj_triples)
    if K < 1 or u not in A_R.get(1, set()) or t not in A_R.get(K, set()):
        return None

    F = {r: {v: 0 for v in range(m)} for r in range(1, K + 1)}
    pai_F = {r: {v: None for v in range(m)} for r in range(1, K + 1)}

    F[1][u] = 1
    for r in range(1, K):
        for v in range(m):
            if F[r][v] == 0:
                continue
            for w in adj_triples.get(v, []):
                if w in A_R[r + 1] and F[r + 1][w] == 0:
                    F[r + 1][w] = 1
                    pai_F[r + 1][w] = v

    if F[K][t] == 0:
        return None

    cadeia_0 = [None] * K
    cadeia_0[K - 1] = t
    for r in range(K, 1, -1):
        ant = pai_F[r][cadeia_0[r - 1]]
        if ant is None:
            return None
        cadeia_0[r - 2] = ant
    if cadeia_0[0] != u:
        return None

    G = {r: {v: 0 for v in range(m)} for r in range(1, K + 1)}
    G[K][t] = 1
    for r in range(K - 1, 0, -1):
        for v in range(m):
            if v not in A_R[r]:
                continue
            for w in adj_triples.get(v, []):
                if w in A_R[r + 1] and G[r + 1][w] == 1:
                    G[r][v] = 1
                    break

    if G[1][u] == 0:
        return None

    estados_ativos = defaultdict(set)
    succs_dag = defaultdict(list)

    for r in range(1, K + 1):
        for v in range(m):
            if F[r][v] == 1 and G[r][v] == 1:
                estados_ativos[r].add(v)

    for r in range(1, K):
        for v in estados_ativos[r]:
            for w in adj_triples.get(v, []):
                if w in estados_ativos[r + 1]:
                    succs_dag[(r, v)].append(w)

    return {
        "u": u,
        "t": t,
        "K": K,
        "cadeia_0": cadeia_0,
        "estados_ativos": dict(estados_ativos),
        "succs_dag": dict(succs_dag),
    }


def contar_cadeias_dag(dag_R):
    """Conta |F_R| (total de cadeias completas de u ate t no DAG de R) em O(K(m + a))."""
    K = dag_R["K"]
    u = dag_R["u"]
    t = dag_R["t"]
    succs_dag = dag_R["succs_dag"]
    estados_ativos = dag_R["estados_ativos"]

    if u not in estados_ativos.get(1, set()) or t not in estados_ativos.get(K, set()):
        return 0

    dp_cnt = {r: defaultdict(int) for r in range(1, K + 1)}
    dp_cnt[1][u] = 1

    for r in range(1, K):
        for v, ways in dp_cnt[r].items():
            if ways == 0:
                continue
            for w in succs_dag.get((r, v), []):
                dp_cnt[r + 1][w] += ways

    return dp_cnt[K][t]


def extrair_bifurcacoes_dag(dag_R, pos_i, pos_j, bifurcacoes_set):
    """Extrai B^- (antes de pos_i) e B^+ (depois de pos_j) a partir do DAG de R."""
    K = dag_R["K"]
    ativos = dag_R["estados_ativos"]

    antes_set = set()
    depois_set = set()

    for r in range(1, K + 1):
        for v in ativos.get(r, set()):
            if v in bifurcacoes_set:
                if r < pos_i:
                    antes_set.add(f"b_{v}")
                elif r > pos_j:
                    depois_set.add(f"b_{v}")

    b_antes = sorted(antes_set, key=lambda s: int(s.split("_")[1]))
    b_depois = sorted(depois_set, key=lambda s: int(s.split("_")[1]))
    return b_antes, b_depois


def dp_divergencia_em_R(dag_R, cadeia_ref):
    """
    Segunda DP sobre o DAG de R:
    H_R[r, v, d] com d in {0, 1} detecta se existe cadeia distinta de cadeia_ref.
    """
    K = dag_R["K"]
    u = dag_R["u"]
    t = dag_R["t"]
    succs_dag = dag_R["succs_dag"]
    estados_ativos = dag_R["estados_ativos"]

    if u not in estados_ativos.get(1, set()) or t not in estados_ativos.get(K, set()):
        return False, None

    H = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    pai = {}

    d0 = 0 if u == cadeia_ref[0] else 1
    H[1][u][d0] = 1
    pai[(1, u, d0)] = None

    for r in range(1, K):
        alvo_prox = cadeia_ref[r]
        for v in estados_ativos.get(r, set()):
            for d_ant in (0, 1):
                if H[r][v][d_ant] == 0:
                    continue
                for w in succs_dag.get((r, v), []):
                    delta = 0 if w == alvo_prox else 1
                    d_prox = d_ant | delta
                    if H[r + 1][w][d_prox] == 0:
                        H[r + 1][w][d_prox] = 1
                        pai[(r + 1, w, d_prox)] = (r, v, d_ant)

    if H[K][t][1] == 0:
        return False, None

    cadeia_1 = [None] * K
    estado_atual = (K, t, 1)
    while estado_atual is not None:
        r_curr, v_curr, _ = estado_atual
        cadeia_1[r_curr - 1] = v_curr
        estado_atual = pai.get(estado_atual)

    if None in cadeia_1 or cadeia_1 == cadeia_ref:
        return False, None

    return True, cadeia_1


def reconhecer_paralelas_por_grupo(registros_completos):
    """
    Agrupa registros por (u, t), aplica a segunda DP para decidir |U_{u,t}| >= 2
    e monta Paralelas no mesmo formato do Suporte.
    """
    grupos = defaultdict(list)
    for reg in registros_completos:
        grupos[(reg["u"], reg["t"])].append(reg)

    paralelas_K = defaultdict(list)
    grupos_paralelos = {}

    for (u, t), regs_grupo in grupos.items():
        if not regs_grupo:
            continue

        C_0 = regs_grupo[0]["cadeia_0"]
        C_1 = None

        for reg in regs_grupo:
            tem_div, cand_1 = dp_divergencia_em_R(reg["dag"], C_0)
            if tem_div and cand_1 is not None and cand_1 != C_0:
                C_1 = cand_1
                break

        if C_1 is not None:
            grupos_paralelos[(u, t)] = {
                "C_0": C_0,
                "C_1": C_1,
                "registros": regs_grupo,
            }
            for reg in regs_grupo:
                paralelas_K[f"v{u}"].append(
                    (
                        reg["evento_nome"],
                        reg["b_antes"],
                        f"v{reg['par'][1]}",
                        reg["b_depois"],
                        f"v{reg['t']}",
                        reg["cadeia_0"],
                        C_1,
                    )
                )

    return dict(paralelas_K), grupos_paralelos


def construir_suporte_e_eventos(
    triples,
    adj_triples,
    pred,
    camadas_F,
    camadas_B,
    W,
    K,
    S=None,
    restricoes_passo=None,
):
    """
    Responsabilidade 1: constroi os eventos posicionais e os registros estruturais
    por (u, t, evento) sobre ADJ.
    """
    m = len(triples)
    S_set = set(range(m)) if S is None else set(S)
    max_arcos = max(0, K - 1)

    bifurcacoes_set = {v for v, succs in adj_triples.items() if len(succs) > 1}
    alc_direta = {v: bfs_alcancavel(v, adj_triples) for v in range(m)}
    alc_reversa = {v: bfs_alcancavel(v, pred) for v in range(m)}

    eventos = []
    idx_ev = 1
    for i in range(1, K + 1):
        for j in range(i + 1, K + 1):
            d = j - i
            for x in range(m):
                f_ix = camadas_F[i][x]
                if f_ix == 0:
                    continue
                for y in range(m):
                    if not incompatibilidade_trincas(triples[x], triples[y]):
                        continue
                    w_d_xy = W[d][x][y]
                    if w_d_xy == 0:
                        continue
                    b_suf_y = camadas_B[K - j + 1][y]
                    ocorr = f_ix * w_d_xy * b_suf_y
                    if ocorr > 0:
                        eventos.append(
                            {
                                "nome": f"par{idx_ev}",
                                "x": x,
                                "y": y,
                                "pos": (i, j),
                                "ocorr": ocorr,
                            }
                        )
                        idx_ev += 1

    cache_dist = {}

    def dist_minima_ok(u, v_fim):
        chave = (u, v_fim)
        if chave not in cache_dist:
            d_min = menor_distancia_arcos(adj_triples, u, v_fim, S_set)
            cache_dist[chave] = d_min is not None and d_min <= max_arcos
        return cache_dist[chave]

    suporte_K = {}
    registros_completos = []

    for u in range(m):
        itens_u = []
        for ev in eventos:
            x, y = ev["x"], ev["y"]
            pos_i, pos_j = ev["pos"]

            if W[pos_i - 1][u][x] == 0:
                continue

            arcos_restantes = K - pos_j
            finais_y = [t for t in range(m) if W[arcos_restantes][y][t] > 0]

            b_antes_base = sorted(
                (
                    set(bifurcacoes_no_intervalo(u, x, alc_direta, alc_reversa, bifurcacoes_set))
                    | set(bifurcacoes_no_intervalo(u, y, alc_direta, alc_reversa, bifurcacoes_set))
                )
                - {f"b_{y}"},
                key=lambda s: int(s.split("_")[1]),
            )

            for v_fim in finais_y:
                if not dist_minima_ok(u, v_fim):
                    continue

                A_R = construir_A_R(
                    m=m,
                    u=u,
                    t=v_fim,
                    K=K,
                    pos_i=pos_i,
                    x=x,
                    pos_j=pos_j,
                    y=y,
                    S_permitidos=S_set,
                    restricoes_passo=restricoes_passo,
                )
                dag_R = construir_dag_e_testemunha_R(
                    adj_triples=adj_triples,
                    u=u,
                    t=v_fim,
                    K=K,
                    A_R=A_R,
                )
                if dag_R is None:
                    continue

                b_antes_dag, b_depois_dag = extrair_bifurcacoes_dag(
                    dag_R, pos_i, pos_j, bifurcacoes_set
                )
                b_antes = b_antes_dag if b_antes_dag else b_antes_base
                b_depois = (
                    b_depois_dag
                    if b_depois_dag
                    else bifurcacoes_no_intervalo(
                        y, v_fim, alc_direta, alc_reversa, bifurcacoes_set
                    )
                )

                cadeia_C = dag_R["cadeia_0"]
                qtd_cadeias_dag = contar_cadeias_dag(dag_R)

                itens_u.append(
                    (
                        ev["nome"],
                        b_antes,
                        f"v{y}",
                        b_depois,
                        f"v{v_fim}",
                        cadeia_C,
                    )
                )

                registros_completos.append(
                    {
                        "u": u,
                        "t": v_fim,
                        "evento_nome": ev["nome"],
                        "par": (x, y),
                        "pos": (pos_i, pos_j),
                        "A_R": A_R,
                        "b_antes": b_antes,
                        "b_depois": b_depois,
                        "cadeia_0": cadeia_C,
                        "qtd_cadeias_dag": qtd_cadeias_dag,
                        "dag": dag_R,
                    }
                )

        suporte_K[f"v{u}"] = itens_u

    paralelas_K, grupos_paralelos = reconhecer_paralelas_por_grupo(registros_completos)
    return suporte_K, eventos, paralelas_K, grupos_paralelos, registros_completos


def construir_suporte2(registros_completos):
    """
    Responsabilidade 2 (exclusiva do Suporte 2):
    Consolida registros_completos por (u, t) em tempo estritamente polinomial:
    (u, Bif_Antes_Unidas, Eventos_Posicionais, Distribuicao_Qtd_k, Bif_Depois_Unidas, t)
    """
    grupos = defaultdict(list)
    for reg in registros_completos:
        grupos[(reg["u"], reg["t"])].append(reg)

    suporte2_K = defaultdict(list)
    registros_consolidados = []

    for (u, t), regs_grupo in grupos.items():
        if not regs_grupo:
            continue

        K = regs_grupo[0]["dag"]["K"]
        b_antes_set = set()
        b_depois_set = set()
        eventos_grupo = []
        marcadores_camada = defaultdict(set)

        estados_unificados = defaultdict(set)
        succs_unificados = defaultdict(set)

        for reg in regs_grupo:
            b_antes_set.update(reg["b_antes"])
            b_depois_set.update(reg["b_depois"])

            pos_i, pos_j = reg["pos"]
            x, y = reg["par"]
            eventos_grupo.append((reg["evento_nome"], (pos_i, pos_j), (x, y)))

            marcadores_camada[pos_i].add(x)
            marcadores_camada[pos_j].add(y)

            dag = reg["dag"]
            for r, nos in dag["estados_ativos"].items():
                estados_unificados[r].update(nos)
            for (r, v), vizs in dag["succs_dag"].items():
                succs_unificados[(r, v)].update(vizs)

        b_antes_unidas = sorted(b_antes_set, key=lambda s: int(s.split("_")[1]))
        b_depois_unidas = sorted(b_depois_set, key=lambda s: int(s.split("_")[1]))
        eventos_ordenados = sorted(eventos_grupo, key=lambda item: (item[1], item[2]))

        # DP polinomial por camadas no DAG unificado: dp[r][v][k] (k <= K)
        dp = {r: defaultdict(lambda: defaultdict(int)) for r in range(1, K + 1)}
        ev_inicial = 1 if u in marcadores_camada[1] else 0
        dp[1][u][ev_inicial] = 1

        for r in range(1, K):
            for v in estados_unificados[r]:
                dist_k = dp[r][v]
                if not dist_k:
                    continue
                for w in succs_unificados.get((r, v), ()):
                    inc = 1 if w in marcadores_camada[r + 1] else 0
                    for k, qtd in dist_k.items():
                        dp[r + 1][w][k + inc] += qtd

        distribuicao_k = dict(dp[K][t])
        nomes_eventos = [ev[0] for ev in eventos_ordenados]

        registros_consolidados.append(
            {
                "u": u,
                "b_antes": b_antes_unidas,
                "eventos": nomes_eventos,
                "distribuicao_k": distribuicao_k,
                "b_depois": b_depois_unidas,
                "t": t,
                "total_cadeias_dag_unificado": sum(distribuicao_k.values()),
                "cadeia_testemunha": regs_grupo[0]["cadeia_0"],
            }
        )

        suporte2_K[f"v{u}"].append(
            (b_antes_unidas, nomes_eventos, distribuicao_k, b_depois_unidas, f"v{t}")
        )

    return dict(suporte2_K), registros_consolidados


def calcular_ik_polinomial_sem_cruzamento(adj_triples, m, K, registros_completos):
    """
    Responsabilidade 3 (exclusiva das cadeias unicas):
    Estima/calcula I_K de forma 100% polinomial no pior caso (sem estados exponenciais),
    somando |F_R| de cada registro e subtraindo a intersecao par-a-par exata entre
    registros do mesmo grupo (u, t) via DAG de intersecao A_{R1} & A_{R2}.
    """
    grupos = defaultdict(list)
    for reg in registros_completos:
        grupos[(reg["u"], reg["t"])].append(reg)

    soma_registros = 0
    desconto_pares = 0
    ik_por_grupo = {}

    for (u, t), regs_grupo in grupos.items():
        soma_grupo = sum(reg["qtd_cadeias_dag"] for reg in regs_grupo)
        inter_grupo = 0
        q = len(regs_grupo)

        for idx1 in range(q):
            r1 = regs_grupo[idx1]
            a1 = r1.get("A_R")
            if a1 is None:
                continue
            for idx2 in range(idx1 + 1, q):
                r2 = regs_grupo[idx2]
                a2 = r2.get("A_R")
                if a2 is None:
                    continue
                a_inter = {r: (a1[r] & a2[r]) for r in range(1, K + 1)}
                dag_inter = construir_dag_e_testemunha_R(adj_triples, u, t, K, a_inter)
                if dag_inter is not None:
                    inter_grupo += contar_cadeias_dag(dag_inter)

        val_grupo = soma_grupo - inter_grupo
        ik_por_grupo[(u, t)] = {
            "soma_registros": soma_grupo,
            "desconto_pares": inter_grupo,
            "ik_estimado": val_grupo,
        }
        soma_registros += soma_grupo
        desconto_pares += inter_grupo

    ik_polinomial = soma_registros - desconto_pares
    return ik_polinomial, soma_registros, desconto_pares, ik_por_grupo


def calcular_rk_exato_suporte_e_paralelas(registros_completos):
    """
    Calcula o R_K exato a partir das estruturas de Suporte + Paralelas somando
    |F_R| (contagem de cadeias do DAG de cada registro, incluindo grupos paralelos)
    em tempo polinomial sem enumerar cadeias extras.
    """
    r_k_total = sum(reg["qtd_cadeias_dag"] for reg in registros_completos)
    r_k_paralelos = sum(
        reg["qtd_cadeias_dag"]
        for reg in registros_completos
        if reg.get("eh_paralelo", False)
    )
    return r_k_total, r_k_paralelos


def main():
    graph_selected = [
        ["A", 1, {2, 3, 4, 8}],
        ["B", 2, {1, 5, 6}],
        ["C", 3, {1, 6, 7}],
        ["D", 4, {1, 5, 11}],
        ["E", 5, {2, 4, 9}],
        ["F", 6, {2, 3, 9, 10}],
        ["G", 7, {3, 8, 10}],
        ["H", 8, {1, 11}],
        ["I", 9, {5, 6, 11}],
        ["J", 10, {6, 7, 11}],
        ["K", 11, {4, 9, 10, 8}],
    ]

    n = len(graph_selected)
    K = max(1, n - 2)
    adj = {idx: viz for _, idx, viz in graph_selected}

    triples = construct_j_set(graph_selected)
    m = len(triples)
    adj_triples = build_adj(triples, adj)
    pred = build_pred(adj_triples)

    camadas_F, camadas_B, W = dp_camadas_e_segmentos(adj_triples, pred, K)
    N_K = sum(camadas_F[K].values())
    S_permitidos = set(range(m))

    suporte_K, eventos, paralelas_K, grupos_paralelos, registros_completos = (
        construir_suporte_e_eventos(
            triples, adj_triples, pred, camadas_F, camadas_B, W, K, S=S_permitidos
        )
    )

    for reg in registros_completos:
        reg["eh_paralelo"] = (reg["u"], reg["t"]) in grupos_paralelos

    # Responsabilidade exclusiva do Suporte 2
    suporte2_K, registros_consolidados = construir_suporte2(registros_completos)

    # Responsabilidade exclusiva de cadeias unicas (100% polinomial no pior caso)
    ik_pol, soma_regs, desc_pares, ik_por_grupo = calcular_ik_polinomial_sem_cruzamento(
        adj_triples, m, K, registros_completos
    )

    R_K_dp = sum(ev["ocorr"] for ev in eventos)
    R_K_suporte_paralelas, R_K_apenas_paralelos = calcular_rk_exato_suporte_e_paralelas(
        registros_completos
    )

    print(f"n = {n}, K = {K} trincas ({K - 1} arcos), |J| = {m}, N_K = {N_K}")
    print(f"R_K (DP) = {R_K_dp}")
    print(f"R_K (suporte + paralelas via DAGs) = {R_K_suporte_paralelas}")
    print(f"R_K apenas paralelas = {R_K_apenas_paralelos}")
    print(f"Batem? {R_K_dp == R_K_suporte_paralelas}")
    print(f"Grupos paralelos (|U_{{u,t}}| >= 2): {len(grupos_paralelos)}")
    print(f"Grupos consolidados (Suporte 2): {len(registros_consolidados)}")
    print(f"Soma registros (com sobreposicoes): {soma_regs}")
    print(f"Desconto intersecoes par-a-par: {desc_pares}")
    print(f"I_K (polinomial sem cruzamento): {ik_pol}")
    print(f"H_K (N_K - I_K): {N_K - ik_pol}")

    return {
        "suporte_K": suporte_K,
        "suporte2_K": suporte2_K,
        "registros_consolidados": registros_consolidados,
        "ik_polinomial": ik_pol,
        "ik_por_grupo": ik_por_grupo,
        "paralelas_K": paralelas_K,
        "grupos_paralelos": grupos_paralelos,
        "eventos": eventos,
    }


if __name__ == "__main__":
    main()
