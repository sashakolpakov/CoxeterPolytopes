"""Unconditional rows from unfolded facets and projected compact sections."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product

from . import compact_angular_ridges as ridges
from .compact_angular_links import curv, join
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_sections8.md"
SUPPLEMENTS = tuple("research/global_formulation/compact_angular_"+s for s in (
    "links.md", "links.py", "curvature.py", "surplus.md", "omitted.md", "groups.md",
    "descent.md", "ridges.md", "ridges.py", "signs.py", "weighted.md", "weighted.py",
    "product_counts.md", "disjoint_child.md", "eleven.md", "four_three.md"))

A1, A2, A3 = (("A", k) for k in (1, 2, 3))
B2, B3, B4 = (("B", k) for k in (2, 3, 4))
H3, H4, F4 = ("H", 3), ("H", 4), ("F", 4)
HEAVY = (B2, curv.I5, curv.I6, curv.IINF)
BONDS = (A2, *HEAVY)
FACETS = {4: 5, 5: 7, 6: 9, 7: 10, 8: 11, 9: 14}
VERTICES = {6: 20, 7: 32, 8: 41, 9: 120, 10: 212}


def single(r, T):
    return join("face_single", r, T)


def pair(r, T, U):
    return join("face_twice", r, *sorted((T, U)))


def charge(T):
    f, k = T
    if f == "A":
        return k if k <= 2 else 0
    return 1 if f in ("D", "E", "H") else 2


def marked(T):
    if T in HEAVY:
        return T
    if T[0] in ("B", "F"):
        return B2
    if T[0] == "H":
        return curv.I5
    return None


def prices():
    three = ({single(2, A2): 1}, {single(3, A3): 2, single(3, B3): 1, single(3, H3): 1})
    five = ({single(2, curv.I5): 1}, {single(3, H3): 1})
    for a, b in product(three, five):
        yield combine((1, a), (1, b))


def tree_terms(n):
    return ({join("face_units", 2): 2},
            {single(3, B3): 1, **{pair(3, A1, T): 1 for T in BONDS}},
            {single(n, T): charge(T) for T in curv.schema(n) if charge(T)})


def sections(n):
    """The inherited rank-two marked ridge row is verified here, not appended."""
    d = n-2
    for D in HEAVY:
        target = single(2, D)
        orthogonal = {pair(3, D, A1): 1}
        facets = dict(orthogonal)
        ridge = {pair(4, D, U): 1 for U in BONDS}
        ridge[target] = -d
        if D == B2:
            minimum = min(FACETS[d-1], FACETS[d-2]+1)
            facets[single(3, B3)] = 1
            ridge[single(4, B4)] = ridge[single(4, F4)] = 1
        elif D == curv.I5:
            minimum = FACETS[d] if d == 8 else FACETS[d-1]
            facets[single(3, H3)] = 1
            ridge[single(4, H4)] = 1
        else:
            minimum = FACETS[d]
        assert ridge == ridges.base(n, 2, D)
        yield join("sections_perpendicular", D), {**orthogonal, target: -minimum}
        if minimum < FACETS[d]:
            yield join("sections_facets", D), {**facets, target: -FACETS[d]}
        vertices = {single(n, T): 1 for T in curv.schema(n) if marked(T) == D}
        yield join("sections_vertices", D), {**vertices, target: -VERTICES[d]}


def vertex_rows(n):
    yield "ge", "sections_whole", {join("face_units", n): 1, "face_units_0": -VERTICES[n]}
    for d in range(8, min(9, n)+1):
        for m in range(d, n+1):
            prefix = () if m == n else ("walks", m)
            for b in range(4, d+1):
                minimum = 60 if d == 8 else (88 if b == 4 else 108)
                args = (*prefix, "link_g", d, b)
                row = {join(*args, j): d+1-2*j for j in range(2, d//2+1)}
                row[join(*args, 0)] = d+1-minimum
                if b == d:
                    row[join(*args, 1)] = d-1
                else:
                    row[join(*args, 0)] += (d-1)*(b-1)
                yield "ge", join("sections_minimum", d, m, b), {k: v for k, v in row.items() if v}


def rows(n):
    assert n in (8, 9, 10)
    yield from vertex_rows(n)
    a = n-1
    unit = {join("face_units", 1): 1}
    resources = tree_terms(n)
    for i, upper in enumerate(prices()):
        # No assumption that trees are excluded, even for n=10.
        for j, bound in enumerate((FACETS[a], a, VERTICES[a])):
            price = bound-2 if j == 0 else bound
            yield "ge", join("sections_tree", i, j), combine(
                (1, resources[j]), (price, upper), (-bound, unit))
    for tag, row in sections(n):
        yield "ge", tag, row


def components(nodes, edges):
    left = set(nodes)
    adj = defaultdict(set)
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    while left:
        start = min(left)
        left.remove(start)
        block = [start]
        for u in block:
            for v in sorted(adj[u] & left):
                left.remove(v)
                block.append(v)
        yield set(block)


def development(n, graph, faces, vertices, point):
    """Join boundary panels exactly along the flat chains of the active trees."""
    active = set()
    triples = {}
    for J in faces:
        if len(J) != 3:
            continue
        edges = [(i, j) for i, j in combinations(sorted(J), 2) if j in graph[i]]
        triples[J] = edges
        assert len(edges) <= 2
        if len(edges) == 2:
            active.update((i, j) for i, j in edges if graph[i][j] in (3, 5))
    flat, nonright = [], []
    for J, edges in triples.items():
        if len(edges) == 1:
            (i, j), = edges
            h, = J-{i, j}
            nonright.append(((h, i), (h, j)))
            if (i, j) in active:
                flat.append(((i, h), (j, h)))
        elif len(edges) == 2:
            labels = sorted(graph[i][j] for i, j in edges)
            tips = sorted(set(edges[0]) ^ set(edges[1]))
            if labels == [3, 3]:
                i, j = tips
                flat.append(((i, j), (j, i)))
            elif labels == [3, 4]:
                h, = [i for i in tips if any(graph[i].get(j) == 4 for j in J)]
                i, j = sorted(J-{h})
                nonright.append(((h, i), (h, j)))
            else:
                assert labels == [3, 5]
    value = lambda row: sum(point[key]*x for key, x in row.items())
    assert all(value(row) >= len(active) for row in prices())
    results = []
    used = Counter()
    for C in components(graph, active):
        if sum(i in C for i, j in active) != len(C)-1:
            continue
        panels = {(i, j) for i in C for j in graph if i != j
                  and frozenset((i, j)) in faces and tuple(sorted((i, j))) not in active}
        classes = list(components(panels, flat))
        owner = {p: k for k, block in enumerate(classes) for p in block}
        ridges_seen = {frozenset((owner[x], owner[y])) for x, y in nonright if x[0] in C}
        assert all(len(ridge) == 2 for ridge in ridges_seen)
        assert len(classes) >= FACETS[n-1] and len(ridges_seen) >= n-1
        count = 0
        for p, I in enumerate(vertices):
            for H in components(C.intersection(I), active):
                incidence = {k for (i, j), k in owner.items() if i in H and j in I}
                assert len(incidence) <= n-1
                if len(incidence) == n-1:
                    used[p] += 1
                    count += 1
        assert count >= VERTICES[n-1]
        results.append((len(classes), len(ridges_seen), count))
    for p, I in enumerate(vertices):
        assert used[p] <= sum(map(charge, curv.split(graph, I)))
    assert results and len(results) >= len(graph)-len(active)
    return dict(active=len(active), trees=len(results), developed=results)


def control(fixture):
    """Use the actual compact H8 and the corresponding dimensions seven and six."""
    F, _, _, _, G, vertices, *_ = fixture.example()
    n = 8
    walls = set(range(len(G)))
    faces = {frozenset(J) for I in vertices for k in range(n+1) for J in combinations(I, k)}
    graph = {i: {} for i in walls}
    for i, j in combinations(sorted(walls), 2):
        if frozenset((i, j)) not in faces or G[i][j] == 0:
            continue
        x = -G[i][j]
        assert x.sign() > 0 and (x == 1 or x*x == 2 or x*x == 1+x)
        graph[i][j] = graph[j][i] = 3 if x == 1 else 4 if x*x == 2 else 5
    point = Counter()
    for J in faces:
        r = len(J)
        marks = Counter(curv.split(graph, J))
        point[join("face_units", r)] += 1
        for T, k in marks.items():
            point[single(r, T)] += k
        for T, U in combinations_with_replacement(sorted(marks), 2):
            point[pair(r, T, U)] += marks[T]*(marks[U]-(T == U))
    assert len(vertices) == VERTICES[n] and len(walls)-n == 3
    stats = development(n, graph, faces, vertices, point)
    totals = Counter()
    tested = 0
    for J in faces:
        if len(J) != 2:
            continue
        i, j = sorted(J)
        label = graph[i].get(j, 2)
        if label < 4:
            continue
        D = B2 if label == 4 else curv.I5
        C = fixture.inverse([[G[a][b] for b in (i, j)] for a in (i, j)], F)

        def projected(u, v):
            return G[u][v]-sum((G[u][a]*C[s][t]*G[b][v] for s, a in enumerate((i, j))
                                for t, b in enumerate((i, j))), F(0))

        sides = {a for a in walls-J if J | {a} in faces}
        perp = {a for a in sides if G[i][a] == 0 and G[j][a] == 0}
        v = sum(J <= set(I) for I in vertices)
        acute = 0
        for a, b in combinations(sorted(sides), 2):
            if J | {a, b} not in faces:
                continue
            x = -projected(a, b)
            assert x.sign() >= 0
            acute += x.sign()
            if x.sign() and not {a, b} <= perp:
                y = x*x/(projected(a, a)*projected(b, b))
                assert y == (F(1)/2 if label == 4 else F(5, 1)/8)
            tested += 1
        assert len(sides) >= FACETS[n-2] and v >= VERTICES[n-2] and acute >= n-2
        totals[D, "facets"] += len(sides)
        totals[D, "perpendicular"] += len(perp)
        totals[D, "vertices"] += v
        totals[D, "ridges"] += acute
        totals[D, "sections"] += 1
    checks = list(rows(n))
    for kind, tag, row in checks:
        value = sum(point[key]*x for key, x in row.items())
        assert kind == "ge" and value >= 0, tag
        if tag.startswith(("sections_tree_", "sections_minimum_")) or tag == "sections_whole":
            continue
        mode = tag.split("_")[1]
        target, = [key for key, x in row.items() if x < 0]
        D, = [D for D in HEAVY if single(2, D) == target]
        assert value == totals[D, mode]+row[target]*totals[D, "sections"]
    for D in HEAVY:
        row = ridges.base(n, 2, D)
        assert sum(point[key]*x for key, x in row.items()) == (
            totals[D, "ridges"]-(n-2)*totals[D, "sections"])
    assert tested
    return dict(rows=len(checks), projections=tested, heavy_sections=sum(
        totals[D, "sections"] for D in HEAVY), **stats)
