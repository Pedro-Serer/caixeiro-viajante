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
    """Passo 1a: Constroi J: trincas ordenadas (u, v, w) distintas com u->v e v->w."""
    adj = {idx: viz for _, idx, viz in graph}
    valid_triplets = []
    indices = [idx for _, idx, _ in graph]

    for comb in combinations(indices, 3):
        for perm in permutations(comb):
            if is_valid_path(perm, adj):
                valid_triplets.append(list(perm))

    return valid_triplets


def build_adj(triples, adj):
    """Passo 1b: Constroi os arcos de ADJ entre indices de trincas em J."""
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
    """Passo 1c: Constroi PRED[u] (arestas reversas em ADJ)."""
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
    """Passo 2: Calcula F_i(x), B_r(x) e W_d(x, y) sobre ADJ para cadeias de K trincas."""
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


def defeito_cadeia_indices(cadeia_indices, triples):
    """Calcula r(C) = sum_{1 <= a < b <= K} Gamma(T_{i_a}, T_{i_b}) sobre indices de trincas."""
    defeito = 0
    k_len = len(cadeia_indices)
    for a in range(k_len):
        t_a = triples[cadeia_indices[a]]
        for b in range(a + 1, k_len):
            if triples[cadeia_indices[b]][2] in t_a:
                defeito += 1
    return defeito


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
    Calcula F_R[r, v] e G_R[r, v], extrai a primeira testemunha C_0
    e constroi o DAG compacto de R.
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
    DP sobre o DAG de R:
    H_R[r, v, d] com d in {0, 1} detecta se existe cadeia paralela distinta de cadeia_ref.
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


def reconhecer_paralelas_por_grupo(registros_grupo_base):
    """Passo 4: Agrupa registros por (u, t) e identifica cadeias paralelas."""
    grupos = defaultdict(list)
    for reg in registros_grupo_base:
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


def materializar_cadeia_indices_uniao(u, t, K, estados_unificados, succs_unificados):
    """
    Passo 7: Materializa uma cadeia de indices de trincas (i_1, ..., i_K)
    diretamente do DAG unificado (u, t) em tempo O(K).
    """
    if u not in estados_unificados.get(1, set()) or t not in estados_unificados.get(K, set()):
        return None

    cadeia_indices = [u]
    atual = u
    for r in range(1, K):
        prox_camada = estados_unificados.get(r + 1, set())
        escolhido = None
        for w in succs_unificados.get((r, atual), ()):
            if w in prox_camada:
                escolhido = w
                break
        if escolhido is None:
            return None
        cadeia_indices.append(escolhido)
        atual = escolhido

    if cadeia_indices[-1] != t:
        return None
    return cadeia_indices


def contar_originais_por_vale(u, t, K, regs_grupo, estados_unificados, succs_unificados):
    """
    Usa intersecao bit-a-bit de cobertura por arco e retorna o numero de cadeias
    que chegam em `t` com `mask != 0` (cobertas por pelo menos um registro).
    """
    if not regs_grupo:
        return 0
    if u not in estados_unificados.get(1, set()) or t not in estados_unificados.get(K, set()):
        return 0

    cobertura_arco = defaultdict(int)
    for idx, reg in enumerate(regs_grupo):
        bit = 1 << idx
        d = reg["dag"]
        for (r, v), ws in d.get("succs_dag", {}).items():
            for w in ws:
                cobertura_arco[(r, v, w)] |= bit

    todos_regs_mask = (1 << len(regs_grupo)) - 1
    dp = {(u, todos_regs_mask): 1}

    for r in range(1, K):
        ndp = defaultdict(int)
        prox_ativos = estados_unificados.get(r + 1, set())

        for (v, mask_vivos), qtd in dp.items():
            for w in succs_unificados.get((r, v), ()):
                if w not in prox_ativos:
                    continue
                nova_mask = mask_vivos & cobertura_arco[(r, v, w)]
                ndp[(w, nova_mask)] += qtd

        dp = ndp
        if not dp:
            return 0

    return sum(qtd for (v, mask), qtd in dp.items() if v == t and mask != 0)


def construir_suporte2(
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
    Executa os Passos 3 a 9 e retorna apenas o total de originais (`mask != 0`).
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
                if camadas_F[i][x] == 0:
                    continue
                for y in range(m):
                    if not incompatibilidade_trincas(triples[x], triples[y]):
                        continue
                    if W[d][x][y] == 0 or camadas_B[K - j + 1][y] == 0:
                        continue
                    eventos.append(
                        {
                            "nome": f"par{idx_ev}",
                            "x": x,
                            "y": y,
                            "pos": (i, j),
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

    registros_brutos = []

    for u in range(m):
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

                registros_brutos.append(
                    {
                        "u": u,
                        "t": v_fim,
                        "evento_nome": ev["nome"],
                        "par": (x, y),
                        "pos": (pos_i, pos_j),
                        "b_antes": b_antes,
                        "b_depois": b_depois,
                        "cadeia_0": dag_R["cadeia_0"],
                        "dag": dag_R,
                    }
                )

    grupos = defaultdict(list)
    for reg in registros_brutos:
        grupos[(reg["u"], reg["t"])].append(reg)

    total_originais = 0

    for (u, t), regs_grupo in grupos.items():
        if not regs_grupo:
            continue

        estados_unificados = defaultdict(set)
        succs_unificados = defaultdict(set)

        for reg in regs_grupo:
            dag = reg["dag"]
            for r, nos in dag["estados_ativos"].items():
                estados_unificados[r].update(nos)
            for (r, v), vizs in dag["succs_dag"].items():
                succs_unificados[(r, v)].update(vizs)

        total_originais += contar_originais_por_vale(
            u, t, K, regs_grupo, estados_unificados, succs_unificados
        )

    return total_originais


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
    adj_triples = build_adj(triples, adj)
    pred = build_pred(adj_triples)

    camadas_F, camadas_B, W = dp_camadas_e_segmentos(adj_triples, pred, K)
    S_permitidos = set(range(len(triples)))

    total_originais = construir_suporte2(
        triples,
        adj_triples,
        pred,
        camadas_F,
        camadas_B,
        W,
        K,
        S=S_permitidos,
    )

    print(f"Originais (mask != 0, cobertas por >=1 registro): {total_originais}")


if __name__ == "__main__":
    main()
