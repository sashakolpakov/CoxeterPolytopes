"""A common projection on the incident and arriving sides at every face vertex."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_links as links
from .compact_angular_near_walls import combine, compact_incenter_example, count, join
from .compact_angular_cycle_energy import SUPPLEMENTS as BASE

DESCRIPTION = "research/global_formulation/compact_angular_arrivals.md"
SUPPLEMENTS = (*BASE, "research/global_formulation/compact_angular_cycle_energy.md",
               "research/global_formulation/compact_endpoint_reach.py",
               "research/global_formulation/compact_angular_groups.py")


@lru_cache(None)
def disjoint_key():
    k, = [i for i, (a, A) in enumerate(links.gr.catalog()) if a == 1 and len(A) == 2]
    return links.gr.weight_key(k, ())


@lru_cache(None)
def price(A, h):
    """Lower bound on incident side-height cost after averaging in each simplex."""
    g = len(A)
    assert 0 <= h <= A.count(1)
    # On the negative component e - v >= max(-1, 2g-6).
    excess = max(-1, 2*g-6)
    # sqrt(2) - 1 > 41/99.
    norm = excess + Q(41, 99)*(g-h) + h
    denominator = sum(Q((r+1)**2, r) for r in A)
    return max(Q(), norm/denominator, Q(h-1, 8))


def name(m, A, h):
    return join("arrivals_disjoint", m, links.token(A), h)


@lru_cache(None)
def restrict(A, h, d):
    """Restrict groups to d directions, carrying the h marked singletons."""
    rest = A[:len(A)-h]
    counts = Counter()
    for j in range(min(h, d)+1):
        for B, k in links.subsets(rest, d-j).items():
            counts[B+(1,)*j, j] += comb(h, j)*k
    assert sum(counts.values()) == comb(sum(A), d)
    return counts


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    total = Counter({disjoint_key(): -2})
    prices = {d: Counter() for d in range(2, n+1)}
    for m in range(1, n+1):
        for A in links.partitions(m):
            assert A == tuple(sorted(A, reverse=True))
            if m == n:
                pattern = {join("vertex_groups", c, links.token(A)): 1 for c in range(1, n+1)}
            else:
                pattern = {join("walks", m, "group", links.token(A)): 1}
            if 1 in A:
                buckets = []
                for h in range(A.count(1)+1):
                    col = name(m, A, h)
                    columns.append(col)
                    buckets.append((h, {col: 1}))
                    if h:
                        total[col] = h
                both = combine((-1, pattern), *((1, row) for _, row in buckets))
                rows.append(("eq", join("arrivals_split", m, links.token(A)), both))
            else:
                buckets = [(0, pattern)]
            for h, bucket in buckets:
                for d in range(2, m+1):
                    charge = sum(k*price(B, j) for (B, j), k in restrict(A, h, d).items())
                    if charge:
                        for col, v in bucket.items():
                            prices[d][col] += v*charge
    rows.append(("eq", "arrivals_edge_marginal", dict(total)))
    for d, charges in prices.items():
        row = combine((n-d+1, count(n, d-1, 0)), (-d, count(n, d, 0)), (-1, charges))
        rows.append(("ge", join("arrivals_cost", d), row))
    return columns, rows


def control(fixture):
    sample = fixture.example()
    field, _, dot, walls, gram, vertices, rays, norms, _ = sample
    n, zero = 8, field(0)
    z, centre = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    incident = defaultdict(list)

    def subsets(I):
        for k in range(len(I)+1):
            for L in combinations(I, k):
                yield frozenset(L)

    for p, V in enumerate(vertices):
        for I in subsets(V):
            incident[I].append(p)
    W, weights = {}, {}
    for I in sorted(incident, key=len):
        nodes = sorted(I)
        C = fixture.inverse([[gram[i][j] for j in nodes] for i in nodes], field) if nodes else []
        W[I] = delta+sum((f[i]*C[a][b]*f[j] for a, i in enumerate(nodes)
                          for b, j in enumerate(nodes)), zero)
        weights[I] = W[I]-sum((weights[L] for L in subsets(I) if L != I), zero)
        assert weights[I].sign() >= 0

    cols, rows = extension(n)
    point = defaultdict(lambda: zero)
    direct, average, lower = (defaultdict(lambda: zero) for _ in range(3))
    checked = Counter()
    for p, V in enumerate(vertices):
        old = frozenset(V)
        hp = dot(z, rays[p])
        assert W[old]*norms[p] == hp*hp
        reached = {}
        for i in V:
            edge = old-{i}
            q, = set(incident[edge])-{p}
            j, = set(vertices[q])-old
            reached[i] = j
            if p < q and (gram[i][j]+2).sign() < 0:
                point[disjoint_key()] += W[edge]
                checked["disjoint_edges"] += 1
        c = n-sum(bool(gram[i][j].sign()) for i, j in combinations(V, 2))
        for I in subsets(V):
            m = n-len(I)
            if not m:
                continue
            group = defaultdict(list)
            h = 0
            for i in old-I:
                j = reached[i]
                group[j].append(i)
                if (gram[i][j]+2).sign() < 0:
                    h += 1
            for j, U in group.items():
                if len(U) > 1:
                    assert all((gram[i][j]+2).sign() > 0 for i in U)
            A = tuple(sorted(map(len, group.values()), reverse=True))
            w = weights[I]
            if m == n:
                point[join("vertex_groups", c, links.token(A))] += w
                point[join("face_units", n)] += w
            else:
                point[join("walks", m, "group", links.token(A))] += w
                point[join("walk_vertex", m)] += w
            if 1 in A:
                point[name(m, A, h)] += w
            if m < 2:
                continue
            share, ordinary = zero, zero
            for j, U in group.items():
                r = len(U)
                a = sum((W[I | {i}]-W[I] for i in U), zero)
                ordinary += a
                share += (a+W[I | {j}]-W[I])*Q(r, r+1)
            bill = W[I]*price(A, h)
            assert (share-bill).sign() >= 0
            direct[m] += ordinary
            average[m] += share
            lower[m] += bill
            checked["face_vertices"] += 1
    assert direct == average

    def value(row):
        return sum((point[k]*x for k, x in row.items()), zero)

    for kind, label, row in rows:
        v = value(row)
        if kind == "eq":
            assert v.sign() == 0, label
        else:
            d = int(label.split("_")[-1])
            assert v == direct[d]-lower[d] and v.sign() >= 0, label
    return dict(rows=len(rows), variables=len(cols), checks=dict(checked), centre=centre,
                faces=len(incident), vertices=len(vertices))
