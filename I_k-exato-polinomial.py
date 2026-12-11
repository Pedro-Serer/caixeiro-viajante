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


def calcular_N_K(camadas_F, K):
    """Calcula N_K: total de cadeias validas de comprimento K em ADJ."""
    return sum(camadas_F[K].values())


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


def coletar_registros_por_par(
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

                registros.append(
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

    return registros


def construir_suporte2(registros_completos):
    """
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

        # DP polinomial por camadas no DAG unificado: dp[r][v][k]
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
                "total_cadeias_unicas": sum(distribuicao_k.values()),
                "cadeia_testemunha": regs_grupo[0]["cadeia_0"],
            }
        )

        suporte2_K[f"v{u}"].append(
            (b_antes_unidas, nomes_eventos, distribuicao_k, b_depois_unidas, f"v{t}")
        )

    return dict(suporte2_K), registros_consolidados


# ==============================================================================
# DP DA COSTURA CENTRAL EXCLUSIVA E SIMETRIA DE REVERSÃO (POLINOMIAL NO PIOR CASO)
# ==============================================================================


def construir_mapa_reverso_trincas(triples):
    """
    Mapeia cada índice de trinca `idx` em J para o índice da trinca reversa (c, b, a)^<-.
    Como o grafo base G é não direcionado, toda trinca em J possui reversa em J.
    """
    indice_por_tupla = {tuple(t): idx for idx, t in enumerate(triples)}
    rev_idx = {}
    for idx, t in enumerate(triples):
        t_rev = (t[2], t[1], t[0])
        rev_idx[idx] = indice_por_tupla.get(t_rev)
    return rev_idx


def eh_grupo_canonico(u, t, rev_idx):
    """
    Quebra de simetria sob reversão (Proposição de Bijeção entre DAGs individuais):
    processa apenas (u, t) <= (t^<-, u^<-).
    """
    u_rev = rev_idx.get(u)
    t_rev = rev_idx.get(t)
    if u_rev is None or t_rev is None:
        return True
    return (u, t) <= (t_rev, u_rev)


def eh_grupo_autossimetrico(u, t, rev_idx):
    """Verifica se (u, t) == (t^<-, u^<-)."""
    u_rev = rev_idx.get(u)
    t_rev = rev_idx.get(t)
    if u_rev is None or t_rev is None:
        return False
    return (u, t) == (t_rev, u_rev)


def gerar_pares_simetricos_janela(K):
    """
    Gera os pares simétricos (p_R, s_Q) da Lei Geral da Janela Central:
        5 <= s_Q <= p_R <= K - 4   e   p_R + s_Q == K + 1.

    - Regime I   (1 <= K <= 8): [] (Impossibilidade estrutural)
    - Regime II  (K == 9):      [(5, 5)] (Colapso pontual, eixo r* = 5)
    - Regime III (K >= 10):
        * K = 2m + 1 (ímpar): (m + 1 + d, m + 1 - d) para d = 0 .. m - 4
        * K = 2m     (par):   (m + 1 + d, m - d)     para d = 0 .. m - 5
    """
    if K <= 8:
        return []

    if K == 9:
        return [(5, 5)]

    pares = []
    if K % 2 == 1:
        # K = 2m + 1 -> eixo único r* = m + 1
        m = K // 2
        eixo = m + 1
        max_delta = (K - 4) - eixo  # == m - 4
        for delta in range(0, max_delta + 1):
            p_R = eixo + delta
            s_Q = eixo - delta
            pares.append((p_R, s_Q))
    else:
        # K = 2m -> núcleo central duplo {m, m + 1}
        m = K // 2
        max_delta = (K - 4) - (m + 1)  # == m - 5
        for delta in range(0, max_delta + 1):
            p_R = (m + 1) + delta
            s_Q = m - delta
            pares.append((p_R, s_Q))

    return pares


def converter_dag_para_camadas(dag_R):
    """Adapta `dag_R` (formato construir_dag_e_testemunha_R) para dag_layers[r][v] -> [w]."""
    K = dag_R["K"]
    succs_dag = dag_R["succs_dag"]
    dag_layers = {r: defaultdict(list) for r in range(1, K)}
    for (r, v), vizs in succs_dag.items():
        dag_layers[r][v].extend(vizs)
    return dag_layers


def analisar_costura_central_exclusiva_global(registros_completos, triples, K):
    """
    Distingue a costura central exclusiva na janela 5 <= s_Q <= p_R <= K - 4
    com p_R + s_Q == K + 1 e quebra de simetria (u, t) <= (t^<-, u^<-):
    - Evita contar a mesma cadeia física múltiplas vezes por pares (R, Q) redundantes;
    - Exige que a transição na costura central seja estritamente cruzada
      (nenhum DAG individual isolado sustenta a passagem completa pela janela central).
    """
    rev_idx = construir_mapa_reverso_trincas(triples)
    pares_simetricos = gerar_pares_simetricos_janela(K)
    paridade = "PAR" if K % 2 == 0 else "IMPAR"

    if K <= 8 or not pares_simetricos:
        return {
            "K": K,
            "k_paridade": paridade,
            "pares_simetricos": [],
            "grupos_canonicos_avaliados": 0,
            "grupos_canonicos_ativos": 0,
            "total_global_cruzadas": 0,
            "total_por_par_global": {},
        }

    dags_por_grupo = defaultdict(list)
    for reg in registros_completos:
        dags_por_grupo[(reg["u"], reg["t"])].append(reg["dag"])

    grupos_canonicos_avaliados = 0
    grupos_canonicos_ativos = 0
    total_global_cruzadas = 0
    total_por_par_global = {par: 0 for par in pares_simetricos}

    for (u, t), dags_grupo in sorted(dags_por_grupo.items()):
        if not eh_grupo_canonico(u, t, rev_idx):
            continue

        grupos_canonicos_avaliados += 1
        if len(dags_grupo) < 2:
            continue

        # 1. Constrói a união U(u, t) por camadas (estados e arcos presentes em ao menos um DAG)
        estados_U = {r: set() for r in range(1, K + 1)}
        arcos_U = {r: defaultdict(set) for r in range(1, K)}
        dags_layers = []

        for dag in dags_grupo:
            layers = converter_dag_para_camadas(dag)
            dags_layers.append(layers)
            for r, nos in dag["estados_ativos"].items():
                estados_U[r].update(nos)
            for r in range(1, K):
                for v, vizs in layers[r].items():
                    arcos_U[r][v].update(vizs)

        # 2. DP direta e reversa na UNIÃO U(u, t) (conta cada cadeia física de U uma única vez)
        dp_U_pref = {r: defaultdict(int) for r in range(1, K + 1)}
        dp_U_pref[1][u] = 1
        for r in range(1, K):
            for v, qtd in dp_U_pref[r].items():
                if qtd:
                    for w in arcos_U[r][v]:
                        dp_U_pref[r + 1][w] += qtd

        dp_U_suf = {r: defaultdict(int) for r in range(1, K + 1)}
        dp_U_suf[K][t] = 1
        for r in range(K - 1, 0, -1):
            for v, vizs in arcos_U[r].items():
                soma = sum(dp_U_suf[r + 1][w] for w in vizs)
                if soma:
                    dp_U_suf[r][v] = soma

        # 3. Avalia costura central exclusiva nos pares simétricos (p_R, s_Q)
        fator_espelho = 1 if eh_grupo_autossimetrico(u, t, rev_idx) else 2
        grupo_teve_cruzamento = False

        for p_R, s_Q in pares_simetricos:
            if s_Q == p_R:
                r_star = p_R
                arcos_entrada_por_v = defaultdict(set)
                arcos_saida_por_v = defaultdict(set)
                pares_arcos_mesmo_dag = set()

                for layers in dags_layers:
                    entradas_dag = defaultdict(set)
                    for a, vizs in layers[r_star - 1].items():
                        for v in vizs:
                            arcos_entrada_por_v[v].add(a)
                            entradas_dag[v].add(a)
                    for v, vizs in layers[r_star].items():
                        for b in vizs:
                            arcos_saida_por_v[v].add(b)
                            for a in entradas_dag.get(v, ()):
                                pares_arcos_mesmo_dag.add((a, v, b))

                soma_par = 0
                for v in estados_U[r_star]:
                    for a in arcos_entrada_por_v[v]:
                        qtd_pref_a = dp_U_pref[r_star - 1][a]
                        if qtd_pref_a == 0:
                            continue
                        for b in arcos_saida_por_v[v]:
                            if (a, v, b) in pares_arcos_mesmo_dag:
                                continue
                            qtd_suf_b = dp_U_suf[r_star + 1][b]
                            if qtd_suf_b > 0:
                                soma_par += qtd_pref_a * qtd_suf_b

                if soma_par > 0:
                    grupo_teve_cruzamento = True
                    total_por_par_global[(p_R, s_Q)] += soma_par * fator_espelho
                    total_global_cruzadas += soma_par * fator_espelho
            else:
                # Caso K >= 10 com sobreposição simétrica [s_Q, p_R] (p_R + s_Q == K + 1):
                # Verifica caminhos em U(u,t) que atravessam [s_Q - 1, p_R + 1] mas
                # não são sustentados de ponta a ponta nesse intervalo por nenhum DAG individual.
                soma_par = 0
                caminhos_mesmo_dag = defaultdict(int)
                for layers in dags_layers:
                    for a in layers[s_Q - 1]:
                        alc_dag = {a: 1}
                        for r in range(s_Q - 1, p_R + 1):
                            prox_dag = defaultdict(int)
                            for v, c in alc_dag.items():
                                for w in layers[r].get(v, ()):
                                    prox_dag[w] += c
                            alc_dag = prox_dag
                            if not alc_dag:
                                break
                        for b, ways_d in alc_dag.items():
                            if ways_d > 0:
                                caminhos_mesmo_dag[(a, b)] = max(
                                    caminhos_mesmo_dag[(a, b)], ways_d
                                )

                for a, vizs_a in arcos_U[s_Q - 1].items():
                    qtd_pref_a = dp_U_pref[s_Q - 1][a]
                    if qtd_pref_a == 0:
                        continue
                    alc_U = {v_s: 1 for v_s in vizs_a}
                    for r in range(s_Q, p_R):
                        prox_U = defaultdict(int)
                        for v, c in alc_U.items():
                            for w in arcos_U[r][v]:
                                prox_U[w] += c
                        alc_U = prox_U
                        if not alc_U:
                            break
                    for v_p, ways_seg in alc_U.items():
                        if ways_seg == 0:
                            continue
                        for b in arcos_U[p_R][v_p]:
                            qtd_suf_b = dp_U_suf[p_R + 1][b]
                            if qtd_suf_b == 0:
                                continue
                            if (a, b) in caminhos_mesmo_dag:
                                continue
                            soma_par += qtd_pref_a * ways_seg * qtd_suf_b

                if soma_par > 0:
                    grupo_teve_cruzamento = True
                    total_por_par_global[(p_R, s_Q)] += soma_par * fator_espelho
                    total_global_cruzadas += soma_par * fator_espelho

        if grupo_teve_cruzamento:
            grupos_canonicos_ativos += 1

    return {
        "K": K,
        "k_paridade": paridade,
        "pares_simetricos": pares_simetricos,
        "grupos_canonicos_avaliados": grupos_canonicos_avaliados,
        "grupos_canonicos_ativos": grupos_canonicos_ativos,
        "total_global_cruzadas": total_global_cruzadas,
        "total_por_par_global": total_por_par_global,
    }


def calcular_metricas_finais(N_K, I_hat_K, Z_K):
    """
    Calcula I_K e H_K descontando obrigatoriamente as cadeias cruzadas de defeito zero Z_K:
        I_K = I_hat_K - Z_K
        H_K = N_K - I_K
    """
    I_K = max(0, I_hat_K - Z_K)
    H_K = N_K - I_K
    return {
        "N_K": N_K,
        "I_hat_K": I_hat_K,
        "Z_K": Z_K,
        "I_K": I_K,
        "H_K": H_K,
    }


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
    N_K = calcular_N_K(camadas_F, K)
    S_permitidos = set(range(len(triples)))

    registros_completos = coletar_registros_por_par(
        triples=triples,
        adj_triples=adj_triples,
        pred=pred,
        camadas_F=camadas_F,
        camadas_B=camadas_B,
        W=W,
        K=K,
        S=S_permitidos,
    )

    suporte2_K, registros_consolidados = construir_suporte2(registros_completos)

    I_hat_K = sum(
        item["total_cadeias_unicas"] for item in registros_consolidados
    )

    dist_global_k = defaultdict(int)
    for item in registros_consolidados:
        for k, qtd in item["distribuicao_k"].items():
            dist_global_k[k] += qtd

    # Execução da DP da Costura Central Exclusiva com Simetria de Reversão
    res_dp_exclusiva = analisar_costura_central_exclusiva_global(
        registros_completos=registros_completos,
        triples=triples,
        K=K,
    )

    Z_K = res_dp_exclusiva["total_global_cruzadas"]
    metricas = calcular_metricas_finais(N_K=N_K, I_hat_K=I_hat_K, Z_K=Z_K)

    print(f"n = {n}, K = {K}, |J| = {len(triples)}")
    print(f"Registros individuais coletados: {len(registros_completos)}")
    print(f"Grupos (u, t) consolidados no Suporte 2: {len(registros_consolidados)}")
    print(f"Distribuição global por k (bruta): {dict(sorted(dist_global_k.items()))}")
    print("-" * 65)
    print(f"DP Costura Central Exclusiva | K = {K} ({res_dp_exclusiva['k_paridade']})")
    print(f"Pares simétricos da janela [5, {K - 4}]: {res_dp_exclusiva['pares_simetricos']}")
    print(f"Grupos canônicos avaliados: {res_dp_exclusiva['grupos_canonicos_avaliados']}")
    print(f"Grupos canônicos com costura central exclusiva: {res_dp_exclusiva['grupos_canonicos_ativos']}")
    print(f"Distribuição por par (p_R, s_Q): {res_dp_exclusiva['total_por_par_global']}")
    print("-" * 65)
    print(f"N_K (cadeias válidas totais em ADJ): {metricas['N_K']}")
    print(f"I_hat_K (consolidadas no Suporte 2): {metricas['I_hat_K']}")
    print(f"Z_K (cruzadas de defeito zero descontadas): {metricas['Z_K']}")
    print(f"I_K = I_hat_K - Z_K (inválidas reais): {metricas['I_K']}")
    print(f"H_K = N_K - I_K (caminhos Hamiltonianos): {metricas['H_K']}")


if __name__ == "__main__":
    main()
