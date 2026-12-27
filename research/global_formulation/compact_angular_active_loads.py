"""Active ridges, developed tree components and one oriented edge per nonroot."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_incenter_example
from . import compact_angular_min_vertices as minima
from .compact_angular_links import am, curv, join
from .compact_angular_product_counts import MARK, PRODUCT
from .compact_angular_sections8 import A2, A3, B3, H3, combine, pair, single

sec = minima.sections
DESCRIPTION = "research/global_formulation/compact_angular_active_loads.md"
SUPPLEMENTS = (minima.DESCRIPTION, *minima.SUPPLEMENTS,
               "research/global_formulation/compact_angular_min_vertices.py",
               "research/global_formulation/compact_angular_small_facets.md",
               "research/global_formulation/compact_inradius_moments.md",
               "research/global_formulation/compact_incenter_example.py",
               "research/global_formulation/compact_angular_walks.md",
               "research/global_formulation/compact_angular_model.md",
               "research/global_formulation/compact_angular_model.py")
LABELS = {3: A2, 5: curv.I5}
RHO = Q(1, 232)


def key(*args):
    return join("active_load", *args)


def ridge_minima(n, m):
    """Facet and vertex minima on active ridges, then vertices per attached side."""
    if n == 8:
        return (8, 15, 10) if m == 3 else (9, 20, 10)
    if n == 9:
        return (10, 32, 15 if m == 3 else 20)
    return (12, 64, 32)


def linked(n, m, multiplicity=False):
    """Count each odd pair with at least one incident attachment, or all witnesses."""
    row = {}
    for T in curv.schema(n):
        if T[1] < 3:
            continue
        G = curv.weights(T)
        value = sum((len(G[i])+len(G[j])-2 if multiplicity else 1)
                    for i in G for j, label in G[i].items() if i < j and label == m)
        if value:
            row[single(n, T)] = value
    return row


def vertex_loss(n):
    """Part of the singleton walk mass unavailable for weighted tree vertices."""
    row = {}
    for c, types in am.scope(n, False).items():
        for T in types:
            if T[1] < 3:
                continue
            G = curv.weights(T)
            seams = [(i, j) for i in G for j, m in G[i].items() if i < j and m in LABELS]
            for group in sec.components(G, seams):
                lost = 1 if T[0] == "A" else 1-Q(1, len(group))
                if lost:
                    for i in group:
                        row[join("wall", c, T, i, i)] = lost
    return row


def pair_floor(n, index):
    """Incenter contribution of all nonright pairs, with the same incidence count."""
    r = (2, 3, n)[index]
    prices = {3: 2, 4: Q(24, 5), 5: Q(67, 8), 6: 12, 7: 12}
    row = {}
    for T in curv.schema(n):
        if 2 <= T[1] <= r:
            G = curv.weights(T)
            row[single(r, T)] = sum(prices[m] for i in G for j, m in G[i].items() if i < j)
    return row


def triple_floor(n, r):
    row = {}
    for T in curv.schema(n):
        if 3 <= T[1] <= r:
            row[single(r, T)] = 3*sum(comb(len(N), 2) for N in curv.weights(T).values())
    return row


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []

    def variable(*args):
        v = key(*args)
        columns.append(v)
        return {v: 1}

    def put(label, *terms, kind="ge"):
        row = combine(*terms)
        assert row
        rows.append((kind, key("row", label), row))

    trees = variable("trees")
    root = variable("roots")
    active, isolated, marked, source, assigned = {}, {}, {}, {}, {}
    triples = {3: {single(3, A3): 2, single(3, B3): 1, single(3, H3): 1},
               5: {single(3, H3): 1}}
    a, d = n-1, n-2
    va = 130 if n == 10 else sec.VERTICES[a]
    vd = 64 if n == 10 else sec.VERTICES[d]
    bd = 12 if n == 10 else sec.FACETS[d]
    for m, D in LABELS.items():
        e = active[m] = variable("edges", m)
        assigned[m] = variable("assigned", m)
        x = isolated[m] = variable("isolated", m)
        source[m] = variable("sources", m)
        l = marked[m] = variable("marks", m) if n == 10 else {}
        inactive = combine((1, {single(2, D): 1}), (-1, e))
        perpendicular = {pair(3, sec.A1, D): 1}
        sides, vertices, attached = ridge_minima(n, m)
        put(join("inactive", m), (1, inactive), (-1, l))
        put(join("capacity", m), (1, e), (-1, assigned[m]))
        put(join("witness", m), (1, triples[m]), (-1, e))
        put(join("sides", m), (1, perpendicular), (1, triples[m]), (-sides, e),
            (-bd, inactive), (1, l))
        if m == 5:
            minimum = sec.FACETS[d] if d == 8 else sec.FACETS[d-1]
            put("perpendicular", (1, perpendicular), (-minimum, e),
                (-bd, inactive), (1, l))
        put(join("inactive_vertices", m), (1, {single(n, D): 1}), (-1, x),
            (-vd, inactive), (23, l))
        put(join("active_vertices", m), (1, linked(n, m)), (1, x), (-vertices, e))
        put(join("linked", m), (1, linked(n, m)), (-attached, e))
        heavy = ridge_minima(n, 5)[2]
        put(join("attachment_vertices", m), (1, linked(n, m, True)), (-heavy, triples[m]),
            (2*(heavy-attached) if m == 3 else 0, {single(3, A3): 1}))
        if m == 3 and heavy > attached:
            put("linked_heavy", (1, linked(n, m)), (-heavy, e),
                (2*(heavy-attached), {single(3, A3): 1}))
    e = combine(*((1, q) for q in active.values()))
    x = combine(*((1, q) for q in isolated.values()))
    if n == 10:
        l = combine(*((1, q) for q in marked.values()))
        put("mark_budget", (1, {MARK: 1}), (-1, l))
        # A product has at most one eight-parent on a nonright pair.
        exceptional = {"link_g_8_4_0": 1, "eight_with_product_10_4": -1,
                       PRODUCT: 1, MARK: -2}
        all_odd = combine(*((1, linked(n, m)) for m in LABELS),
                          (1, {single(n, D): 1 for D in LABELS.values()}))
        put("odd_vertices", (1, all_odd), (31, l), (8, exceptional),
            (-72, {single(2, D): 1 for D in LABELS.values()}))
        put("active_surplus", (1, x), (8, exceptional), (-72, e),
            *((1, linked(n, m)) for m in LABELS))

    panels, nonright, vertices = sec.tree_terms(n)
    put("forest", (1, trees), (1, assigned[3]), (1, assigned[5]),
        (-1, {"face_units_1": 1}), kind="eq")
    put("panels", (1, panels), (-2, e), (-sec.FACETS[a], trees))
    put("nonright", (1, nonright), (-a, trees))
    put("vertices", (1, vertices), (-2, x), (-va, trees))

    def walk(k, j=None):
        r = n-k
        return {join("walk_vertex", r) if j == 0 else join("walks", r, "face", j or r): 1}

    p, q = source[3], source[5]
    u, v = ridge_minima(n, 3), ridge_minima(n, 5)
    rest = combine((1, root), (-RHO, trees))
    left = combine((1, p), (-RHO, assigned[3]))
    right = combine((1, q), (-RHO, assigned[5]))
    for name, excess in (("tree", rest), ("three", left), ("five", right)):
        put("excess_"+name, (1, excess))
    put("source_split", (1, walk(1)), (-1, root), (-1, p), (-1, q), kind="eq")
    put("weighted_panels", (1, walk(1, d)), (-2*RHO, {"face_units_2": 1}),
        (-sec.FACETS[a], rest), (-1, left), (-1, right))
    put("weighted_sink", (1, walk(1, 0)), (-n*RHO, {join("face_units", n): 1}),
        (-va, rest), (-u[1], left), (-v[1], right))
    put("weighted_groups", (1, walk(1, 0)), (-va, root), (-1, vertex_loss(n)))
    for index, j in enumerate((None, d-1, 0)):
        i, h = ((1, 1), (u[0], v[0]), (u[1], v[1]))[index]
        put(join("pair", index), (24, walk(2, j)), (-24*RHO, pair_floor(n, index)),
            (-8*i, left), (-45*h, right))
        if n == 10:
            put(join("outside_mark", index), (24, walk(2, j)),
                (-24*(1, 11, 41)[index], {"walks_8_"+MARK: 1}), (-8*i, p), (-45*h, q))
    put("triple", (6, walk(3)), (-6*RHO, triple_floor(n, 3)), (-1, left), (-24, right))
    put("triple_vertices", (6, walk(3, 0)), (-6*RHO, triple_floor(n, n)),
        (-u[2], left), (-24*v[2], right))
    assert len(columns) == len(set(columns))
    assert len(rows) == len(set(t for _, t, _ in rows))
    return columns, rows


def control(fixture):
    """Reconstruct the graph and exact walk weights of the eight-dimensional example."""
    sample = fixture.example()
    F, _, dot, walls, gram, vertices, *_ = sample
    n = 8
    columns, rows = extension(n)
    graph = {i: {} for i in range(len(walls))}
    faces = Counter(frozenset(J) for I in vertices for k in range(n+1)
                    for J in combinations(I, k))
    for i, j in combinations(graph, 2):
        if frozenset((i, j)) not in faces or gram[i][j] == 0:
            continue
        u = -gram[i][j]
        assert u == 1 or u*u == 1+u
        graph[i][j] = graph[j][i] = 3 if u == 1 else 5
    counts = Counter()
    active = set()
    for J in faces:
        r = len(J)
        types = Counter(curv.split(graph, J))
        counts[join("face_units", r)] += 1
        for T, k in types.items():
            counts[single(r, T)] += k
        for T, U in combinations_with_replacement(sorted(types), 2):
            counts[pair(r, T, U)] += types[T]*(types[U]-(T == U))
        if r == 3 and sum(types.values()) == 1:
            active.update((i, j) for i in J for j in J if i < j and graph[i].get(j) in LABELS)
    for i, j in active:
        m = graph[i][j]
        counts[key("edges", m)] += 1
        counts[key("isolated", m)] += sum(i in I and j in I and
            all(h in (i, j) or (h not in graph[i] and h not in graph[j]) for h in I)
            for I in vertices)
    parts = list(sec.components(graph, active))
    assert all(sum(i in C for i, j in active) == len(C)-1 for C in parts)
    counts[key("trees")] = len(parts)
    developed = sec.development(n, graph, faces, vertices, counts)
    assert developed["trees"] == len(parts)
    allowed = sorted(set().union(*am.scope(n, False).values()))
    labels = [am.match_components(I, gram, allowed) for I in vertices]
    ordinary = set(counts)
    allkeys = set(columns) | {s for _, _, row in rows for s in row}
    z, _ = compact_incenter_example.center(sample)
    def check_center():
        delta = -dot(z, z)
        point = {s: F(0) for s in allkeys}
        point.update({s: delta*counts[s] for s in ordinary})
        f = [-dot(z, wall) for wall in walls]
        square = [x*x/2 for x in f]
        assert all((s-RHO*delta).sign() >= 0 for s in square)
        for C in parts:
            root = min(C)
            for i in C:
                if (square[i]-square[root]).sign() < 0:
                    root = i
            point[key("roots")] += square[root]
            seen, todo = {root}, [root]
            for i in todo:
                for edge in active:
                    if i not in edge:
                        continue
                    child = edge[0]+edge[1]-i
                    if child not in seen:
                        seen.add(child)
                        todo.append(child)
                        m = graph[i][child]
                        point[key("sources", m)] += square[child]
                        point[key("assigned", m)] += delta
            assert seen == C
        for pieces in labels:
            for T, I in pieces:
                for i, h in enumerate(I):
                    s = join("wall", len(pieces), T, i, i)
                    if s in point:
                        point[s] += square[h]
        weights = {}
        for J in sorted((J for J in faces if 1 <= len(J) <= 3), key=len):
            I = sorted(J)
            C = fixture.inverse([[gram[i][j]/2 for j in I] for i in I], F)
            value = sum((f[i]*f[j]*C[a][b]/2 for a, i in enumerate(I)
                         for b, j in enumerate(I)), F(0))
            for k in range(1, len(J)):
                value -= sum((weights[frozenset(B)] for B in combinations(I, k)), F(0))
            assert value.sign() >= 0
            weights[J] = value
            d = n-len(J)
            point[join("walks", d, "face", d)] += value
            point[join("walk_vertex", d)] += faces[J]*value
            if len(J) <= 2:
                point[join("walks", d, "face", d-1)] += value*sum(
                    J | {i} in faces for i in graph if i not in J)
        for kind, label, row in rows:
            value = am.element_value(row, point, F)
            assert value.sign() >= 0 and (kind == "ge" or value.sign() == 0), label
        assert all(point[s].sign() >= 0 for s in columns)
    check_center()
    return dict(rows=len(rows), variables=len(columns), active=len(active), trees=len(parts),
                centers=1, developed=developed["developed"])
