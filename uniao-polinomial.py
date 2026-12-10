"""
Suporte 2 corrigido: conta cadeias distintas por testemunha (registro),
sem o achatamento que produzia cadeias cruzadas na camada ceil(K/2).

Correcao central: em vez de unificar estados_ativos/succs_dag por camada
(trocando "existe registro para todas as camadas" por "existe registro por
camada"), as cadeias sao enumeradas DENTRO do DAG de cada registro e
unidas depois. A uniao das cadeias por registro e exatamente o conjunto
de cadeias legitimas do grupo.
"""

from collections import defaultdict, deque
from itertools import combinations, permutations
import itertools


# ----------------------------------------------------------------------------
# Camada 1: grafo de vertices -> conjunto J de trincas validas e digrafo ADJ
# ----------------------------------------------------------------------------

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
    pred = {u: [] for u in range(len(adj_triples))}
    for v, succs in adj_triples.items():
        for u in succs:
            pred[u].append(v)
    return pred


# ----------------------------------------------------------------------------
# Camada 2: DPs sobre ADJ (F, B, W) e utilidades
# ----------------------------------------------------------------------------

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


# ----------------------------------------------------------------------------
# Camada 3: registros individuais (u, t, evento, pos, par, ...)
# ----------------------------------------------------------------------------

def construir_A_R(m, u, t, K, pos_i, x, pos_j, y, S_permitidos=None, restricoes_passo=None):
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
    """Calcula F_R e G_R, extrai a testemunha cadeia_0 e constroi o DAG compacto de R."""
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
        "estados_ativos": {r: set(v) for r, v in estados_ativos.items()},
        "succs_dag": {k: list(v) for k, v in succs_dag.items()},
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

    chave = lambda s: int(s.split("_")[1])
    return sorted(antes_set, key=chave), sorted(depois_set, key=chave)


def coletar_registros_por_par(triples, adj_triples, pred, camadas_F, camadas_B, W, K,
                              S=None, restricoes_passo=None):
    """Coleta os registros individuais (u, t, evento, pos, par, b_antes, b_depois, dag)."""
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
                    if f_ix * w_d_xy * b_suf_y > 0:
                        eventos.append({
                            "nome": f"par{idx_ev}",
                            "x": x,
                            "y": y,
                            "pos": (i, j),
                        })
                        idx_ev += 1

    cache_dist = {}

    def dist_minima_ok(u, v_fim):
        chave = (u, v_fim)
        if chave not in cache_dist:
            d_min = menor_distancia_arcos(adj_triples, u, v_fim, S_set)
            cache_dist[chave] = d_min is not None and d_min <= max_arcos
        return cache_dist[chave]

    registros = []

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
                    m=m, u=u, t=v_fim, K=K,
                    pos_i=pos_i, x=x, pos_j=pos_j, y=y,
                    S_permitidos=S_set, restricoes_passo=restricoes_passo,
                )
                dag_R = construir_dag_e_testemunha_R(
                    adj_triples=adj_triples, u=u, t=v_fim, K=K, A_R=A_R,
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
                    else bifurcacoes_no_intervalo(y, v_fim, alc_direta, alc_reversa, bifurcacoes_set)
                )

                registros.append({
                    "u": u,
                    "t": v_fim,
                    "evento_nome": ev["nome"],
                    "par": (x, y),
                    "pos": (pos_i, pos_j),
                    "b_antes": b_antes,
                    "b_depois": b_depois,
                    "dag": dag_R,
                })

    return registros


# ----------------------------------------------------------------------------
# Camada 4: Suporte 2
# ----------------------------------------------------------------------------

def caminhos_no_dag(u, t, estados_ativos, succs_dag, K):
    """
    Enumera os caminhos u -> t de exatamente K vertices DENTRO de um unico DAG.
    Retorna um set de tuplas ((1, v1), ..., (K, vK)) — assinatura unica por cadeia.
    """
    acc = defaultdict(set)
    if u in estados_ativos.get(1, set()):
        acc[1].add(((1, u),))

    for r in range(1, K):
        if not acc[r]:
            continue
        nxt = defaultdict(set)
        for cam in acc[r]:
            v = cam[-1][1]
            for w in succs_dag.get((r, v), ()):
                if w in estados_ativos.get(r + 1, set()):
                    nxt[w].add(cam + ((r + 1, w),))
        for w, s in nxt.items():
            acc[r + 1] |= s

    return {c for c in acc[K] if c[-1][1] == t}


def construir_suporte2(registros_completos):
    """
    Consolida registros_completos por (u, t), contando cadeias distintas.

    As cadeias sao enumeradas DENTRO do DAG de cada registro e unidas depois:
    uma cadeia so entra no resultado se existir um unico registro que a
    contenha inteira. Isso elimina as cadeias cruzadas que apareciam quando
    estados_ativos/succs_dag eram unificados por camada (trocando "existe
    registro para todas as camadas" por "existe registro por camada").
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

        cadeias_por_registro = []

        for reg in regs_grupo:
            b_antes_set.update(reg["b_antes"])
            b_depois_set.update(reg["b_depois"])

            pos_i, pos_j = reg["pos"]
            x, y = reg["par"]
            marcadores_camada[pos_i].add(x)
            marcadores_camada[pos_j].add(y)
            eventos_grupo.append((reg["evento_nome"], (pos_i, pos_j), (x, y)))

            dag = reg["dag"]
            cadeias_por_registro.append(
                caminhos_no_dag(u, t, dag["estados_ativos"], dag["succs_dag"], K)
            )

        cadeias_validas = set()
        for cams in cadeias_por_registro:
            cadeias_validas |= cams

        distribuicao_k = defaultdict(int)
        for cam in cadeias_validas:
            k = sum(1 for (r, v) in cam if v in marcadores_camada.get(r, set()))
            distribuicao_k[k] += 1

        chave = lambda s: int(s.split("_")[1])
        b_antes_unidas = sorted(b_antes_set, key=chave)
        b_depois_unidas = sorted(b_depois_set, key=chave)
        eventos_ordenados = sorted(eventos_grupo, key=lambda item: (item[1], item[2]))

        registros_consolidados.append({
            "u": u,
            "b_antes": b_antes_unidas,
            "eventos": [ev[0] for ev in eventos_ordenados],
            "distribuicao_k": dict(sorted(distribuicao_k.items())),
            "b_depois": b_depois_unidas,
            "t": t,
            "total_cadeias_unicas": len(cadeias_validas),
            "cadeia_testemunha": regs_grupo[0]["dag"]["cadeia_0"],
        })

        suporte2_K[f"v{u}"].append(
            (b_antes_unidas, [ev[0] for ev in eventos_ordenados],
             dict(sorted(distribuicao_k.items())), b_depois_unidas, f"v{t}")
        )

    return dict(suporte2_K), registros_consolidados


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------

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

    registros_completos = coletar_registros_por_par(
        triples=triples, adj_triples=adj_triples, pred=pred,
        camadas_F=camadas_F, camadas_B=camadas_B, W=W, K=K, S=S_permitidos,
    )

    suporte2_K, registros_consolidados = construir_suporte2(registros_completos)

    total_consolidados = sum(item["total_cadeias_unicas"] for item in registros_consolidados)

    dist_global_k = defaultdict(int)
    for item in registros_consolidados:
        for k, qtd in item["distribuicao_k"].items():
            dist_global_k[k] += qtd

    print(f"n = {n}, K = {K}, |J| = {len(triples)}")
    print(f"Registros individuais coletados: {len(registros_completos)}")
    print(f"Grupos (u, t) consolidados no Suporte 2: {len(registros_consolidados)}")
    print(f"Quantidade total de cadeias (por registro, distintas): {total_consolidados}")
    print(f"Distribuicao global por k: {dict(sorted(dist_global_k.items()))}")


if __name__ == "__main__":
    main()
