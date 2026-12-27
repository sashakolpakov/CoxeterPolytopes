"""Ordinary nonright ridges by facet surplus, with one-step flag counts."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_surplus as surplus
from .compact_angular_links import curv, join

DESCRIPTION = "research/global_formulation/compact_angular_cycle_rank.md"
SUPPLEMENTS = (
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/data.py",
    *("research/global_formulation/compact_angular_"+s for s in (
        "affine.md", "curvature.py", "links.md", "links.py", "ridges.md",
        "surplus.md", "surplus.py", "census.py", "model.py",
    )),
)


def add(*terms):
    out = Counter()
    for k, row in terms:
        for key, a in row.items():
            out[key] += k*a
    return {key: a for key, a in out.items() if a}


def classes(d):
    """All existing surplus classes. The final one means b >= d."""
    return range(1 if d <= 4 else 2 if d <= 8 else 3, d+1)


def differences(d, b):
    if b <= 2:
        products = {name: g for name, g, _, _ in surplus.coefficients(d, b)}
        assert products
        return [{name: g[i] for name, g in products.items() if g[i]}
                for i in range(1+d//2)]
    units = join("link_g", d, b, 0)
    return [{units: b-1} if i == 1 and b < d else {join("link_g", d, b, i): 1}
            for i in range(1+d//2)]


def faces(d, b, k):
    """Coefficients of f_k, including the pooled class."""
    return add(*((sum(comb(j, k) for j in range(i, d+1-i)), g)
                 for i, g in enumerate(differences(d, b))))


def key(d, b, j):
    return join("cycle_nonright" if not j else "cycle_triples", d, b, j)


def moment(d, b, prices):
    return {key(d, b, j): v for j, v in enumerate(prices) if v}


@lru_cache(None)
def paths(T):
    """Triples in a component with one marked node between the other two."""
    graph = curv.weights(T)
    total = 0
    for i in graph:
        dist = {i: 0}
        queue = [i]
        for j in queue:
            for k in graph[j]:
                if k not in dist:
                    queue.append(k)
                    dist[k] = 1+dist[j]
        assert len(dist) == len(graph)
        total += sum(dist[j]-1 for j in graph if i < j)
    return total


def marked(n, d, j):
    """Global total for B (j=0) or for triples of j nonright pairs."""
    s = n-d+(3 if j else 2)
    out = {}
    for T in curv.schema(s):
        a = T[1]
        price = (comb(a, 2), comb(a, 2)*(s-a), paths(T), comb(a, 3)-paths(T))[j]
        if price:
            out[join("face_single", s, T)] = price
    return out


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    for d in range(3, n+1):
        for j in range(4):
            group = {key(d, b, j): 1 for b in classes(d)}
            columns.extend(group)
            rows.append(("eq", join("cycle_total", d, j),
                         add((1, group), (-1, marked(n, d, j)))))
        for b in classes(d):
            g = differences(d, b)
            ridges = faces(d, b, d-2)
            triples = faces(d, b, d-3)
            B = moment(d, b, (1,))
            A = moment(d, b, (0, 1, 2, 3))
            R = add((1, ridges), (-1, B))
            Y = add((3, triples), (-1, A))

            def bound(label, *terms):
                rows.append(("ge", join("cycle_"+label, d, b), add(*terms)))

            bound("right", (1, R))
            bound("empty", (1, triples), (-1, moment(d, b, (0, 1, 1, 1))))
            if d >= 5:
                bound("dimension", (1, B), (-d, g[0]))
            if b < d:
                limit = d+b-1+max(0, 2*b-5)
                bound("rank", (1, B), (comb(b, 2)-limit, g[0]),
                      (-1, g[2] if d >= 4 else {}))
            if d == 3:
                rows.append(("eq", join("cycle_ends", d, b), add((1, A), (-2, B))))
            else:
                low = d-2+surplus.minimum(d-2)
                bound("sides", (1, A), (-low, B))
                bound("other_sides", (1, Y), (-low, R))
                if b < d:
                    bound("side_cap", (d+b-2, B), (-1, A))
                    bound("other_cap", (d+b-2, R), (-1, Y))

        # Count flags across a cutoff for nonright and right ridges separately.
        if d >= 4:
            for cut in range(min(classes(d)), d-1):
                def below(dim, prices):
                    return add(*((1, moment(dim, b, prices))
                                 for b in classes(dim) if b <= cut))

                def all_below(dim, k):
                    return add(*((1, faces(dim, b, k))
                                 for b in classes(dim) if b <= cut))

                remainder = add((n-d+1, below(d-1, (1,))), (-1, below(d, (0, 1, 3, 3))))
                total = add((n-d+1, all_below(d-1, d-3)), (-3, all_below(d, d-3)))
                rows.append(("ge", join("cycle_cut", d, cut), remainder))
                rows.append(("ge", join("cycle_right_cut", d, cut),
                             add((1, total), (-1, remainder))))
    return columns, rows


def control(fixture):
    """Use the projected H8 Gram matrices and actual side intersections."""
    field, _, _, _, gram, vertices, *_ = fixture.example()
    walls = set(range(len(gram)))
    faces8 = {frozenset(J) for I in vertices for r in range(9) for J in combinations(I, r)}
    assert len(walls) == 11 and len(faces8) == 1411
    graph = {i: {} for i in walls}
    for i, j in combinations(sorted(walls), 2):
        x = -gram[i][j]
        if x == 0 or frozenset((i, j)) not in faces8:
            continue
        if x == 1:
            label = 3
        elif x*x == 2:
            label = 4
        else:
            assert x == field(Fraction(1, 2), Fraction(1, 2))
            label = 5
        graph[i][j] = graph[j][i] = label
    values, counts = Counter(), Counter()
    observed, equality = {}, 0
    for R in sorted(faces8, key=len, reverse=True):
        for T in curv.split(graph, R):
            values[join("face_single", len(R), T)] += 1
        d = 8-len(R)
        if d < 2:
            continue
        sides = sorted(i for i in walls-R if R | {i} in faces8)
        L = sorted(R)
        C = fixture.inverse([[gram[i][j] for j in L] for i in L], field) if L else []
        acute, dotted = set(), 0
        for i, j in combinations(sides, 2):
            x = gram[i][j] - sum((gram[i][a]*C[u][v]*gram[c][j]
                for u, a in enumerate(L) for v, c in enumerate(L)), field(0))
            assert x.sign() <= 0
            if R | {i, j} not in faces8:
                assert x.sign() < 0
                dotted += 1
            elif x.sign() < 0:
                acute.add((i, j))
        observed[R] = len(acute)
        b = len(sides)-d
        gap = len(acute)+dotted-(d+b-1+max(0, 2*b-5))
        assert gap >= 0
        equality += gap == 0
        if d == 2:
            continue
        bucket = min(b, d)
        counts[join(d, bucket)] += 1
        f = Counter(8-len(I) for I in faces8 if I >= R)
        h = [sum((-1)**(k-j)*comb(k, j)*f[k] for k in range(j, d+1))
             for j in range(d+1)]
        assert h[0] == 1 and h[1] == b
        if b <= 2:
            P, = [P for P in surplus.links.partitions(d) if len(P) == b
                  and surplus.links.product_data(d, P, 1) == h]
            values[join("link_product", d, surplus.links.token(P))] += 1
        else:
            values[join("link_g", d, bucket, 0)] += 1
            for j in range(1 if bucket == d else 2, d//2+1):
                values[join("link_g", d, bucket, j)] += h[j]-h[j-1]
        t = Counter(sum(e in acute for e in combinations(J, 2))
                    for J in combinations(sides, 3) if R | set(J) in faces8)
        assert sum(observed[R | {i}] for i in sides) == t[1]+3*t[2]+3*t[3]
        values[key(d, bucket, 0)] += len(acute)
        for j in (1, 2, 3):
            values[key(d, bucket, j)] += t[j]
    columns, rows = extension(8)
    for kind, label, row in rows:
        val = sum(q*values[k] for k, q in row.items())
        assert val >= 0 and (kind == "ge" or val == 0), (label, val)
    return dict(rows=len(rows), variables=len(columns), classes=dict(counts),
                faces_checked=len(observed), cycle_equalities=equality)
