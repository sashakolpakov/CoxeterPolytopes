"""Exact face incidence and all signed angle sums by component moments."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_angular_links as links
from .compact_angular_links import am, curv, join, pool
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_face_series.md"
SUPPLEMENTS = (curv.DESCRIPTION, links.DESCRIPTION, "research/global_formulation/compact_angular_areas.md",
               "research/global_formulation/compact_angular_sections8.md",
               "research/global_formulation/compact_angular_links.py",
               "research/global_formulation/compact_angular_curvature.py")


def weight(mu):
    return sum(T[1] for T in mu)


@lru_cache(None)
def indices(r):
    """All graded derivatives up to weight r in the nonsingleton types."""
    out = [()]
    for T in sorted(t for t in curv.schema(r) if 2 <= t[1] <= r):
        for mu in tuple(out):
            for j in range(1, (r-weight(mu))//T[1]+1):
                out.append(mu + (T,)*j)
    return tuple(out)


def column(r, mu):
    head = ("face_units", "face_single", "face_twice")
    return join(head[len(mu)] if len(mu)<3 else "series_moment", r, *mu)


def scale(mu):
    # The existing repeated pair is ordered. Higher moments use subsets.
    return Q(1, 2) if len(mu) == 2 and mu[0] == mu[1] else Q(1)


def monomial(T):
    return tuple(sorted(D for D in T if D != curv.A1))


def subset_counts(T):
    for k in range(len(T)+1):
        yield from combinations(T, k)


@lru_cache(None)
def one(T, angle):
    """The polynomial of one component minus the same rank of singletons."""
    rank = T[1]
    out = Counter()
    if angle:
        for U, value in curv.flat_prices(T).items():
            out[rank-weight(U), monomial(U)] += value
    else:
        G = curv.weights(T)
        for I in subset_counts(range(rank)):
            out[rank-len(I), monomial(curv.split(G, I))] += 1
    for j in range(rank+1):
        out[j, ()] -= comb(rank, j)*Q(1, 2**j if angle else 1)
    return {k: v for k, v in out.items() if v}


@lru_cache(None)
def product(mu, angle):
    if not mu:
        return {(0, ()): Q(1)}
    out = Counter()
    for (i, U), a in product(mu[:-1], angle).items():
        for (j, V), b in one(mu[-1], angle).items():
            out[i+j, tuple(sorted(U+V))] += a*b
    return {k: v for k, v in out.items() if v}


def transfers(n, angle):
    """Entries indexed by target rank, target monomial and source face dimension."""
    output = defaultdict(Counter)
    for r in range(n+1):
        for mu in indices(r):
            key = column(r, mu)
            left = r-weight(mu)
            for (i, U), a in product(mu, angle).items():
                for j in range(left+1):
                    s = r-i-j
                    assert weight(U) <= s
                    output[s, U, n-r][key] += scale(mu)*a*comb(left, j)*Q(1, 2**j if angle else 1)
    return {key: {x: v for x, v in row.items() if v} for key, row in output.items()}


def frequencies(r, U):
    count = Counter(map(pool, U))
    count[curv.A1] += r-weight(U)
    return count


def members(n, counts):
    """Link the ordinary vertex pair table and polygon component counts."""
    singles = defaultdict(list)
    pairs = defaultdict(list)
    classes = am.scope(n, False)
    for mu in indices(n):
        m = frequencies(n, mu)
        c = sum(m.values())
        for T, U in combinations_with_replacement(classes[c], 2):
            mult = m[T]*(m[U]-int(T == U))
            if mult:
                assert am.types_together(n, c, T, U)
                pairs[c, T, U].append((mult, counts[n, mu, 0]))
    for c, types in classes.items():
        for T, U in combinations_with_replacement(types, 2):
            if am.types_together(n, c, T, U):
                key = join("ordinary_pair", c, T, U)
                yield "eq", join("series_pair", c, T, U), combine((-1, {key: 1}), *pairs[c, T, U])
    s = n-2
    for mu in indices(s):
        singles[len(mu)+s-weight(mu)].append((1, counts[s, mu, 2]))
    for c, rows in sorted(singles.items()):
        yield "eq", join("series_polygons", c), combine((-1, {join("polygons_once", c): 1}), *rows)


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    counts = transfers(n, False)
    angular = transfers(n, True)
    for s in range(n+1):
        d = n-s
        for mu in indices(s):
            tag = join(s, *mu)
            if len(mu) >= 3:
                key = column(s, mu)
                columns.append(key)
                rows.append(("ge", join("series_cap", tag),
                             {column(s, ()): comb(s//2, len(mu)), key: -1}))
            f = [counts.get((s, mu, k), {}) for k in range(d+1)]
            assert f[d]
            # The top face count is the unshifted monomial coefficient.
            if len(f[d]) > 1:
                rows.append(("ge", join("series_count", tag), f[d]))
            else:
                assert next(iter(f[d].values())) > 0
            if not d:
                continue
            h = [combine(*[((-1)**(k-j)*comb(k, j), f[k]) for k in range(j, d+1)])
                 for j in range(d+1)]
            for j in range((d+1)//2):
                row = combine((1, h[j]), (-1, h[d-j]))
                if row:
                    rows.append(("eq", join("series_symmetry", tag, j), row))
            for j in range(1, d//2+1):
                low = int(d-j >= 4)
                if j == 1:
                    low = max(low, (d+3)//4-1)
                heavy = s == 2 and bool(mu) and mu[0] != ("A", 2)
                if (j == 2 and d >= 9) or (j <= 2 and heavy and d >= 7):
                    low = 2
                row = combine((1, h[j]), (-1, h[j-1]), (-low, f[d]))
                if row:
                    rows.append(("ge", join("series_g", tag, j), row))
            signed = combine(*[((-1)**(k+d//2), angular.get((s, mu, k), {})) for k in range(d+1)])
            if signed and d >= 2:
                rows.append(("eq" if d%2 else "ge", join("series_angle", tag), signed))
    rows.extend(members(n, counts))
    return columns, rows


def value(row, data):
    return sum((a*data[k] for k, a in row.items()), Q())


@lru_cache(None)
def direct_angles(types):
    """Multiply the angle tables of actual occurrences, without the shift."""
    if not types:
        return {(0, ()): Q(1)}
    totals = Counter()
    for (r, tag), factor in direct_angles(types[:-1]).items():
        for W, cost in curv.flat_prices(types[-1]).items():
            totals[r+weight(W), monomial(tag+W)] += factor*cost
    return dict(totals)


def control(fixture):
    """Use actual faces once, and compute all incident flags by direct deletion."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    support = {J for I in vertices for J in subset_counts(tuple(sorted(I)))}
    diagrams = {I: tuple(sorted(T for T, _ in am.match_components(I, G, types))) for I in support}
    data, direct, totals, measured = Counter(), Counter(), Counter(), Counter()
    for I, U in diagrams.items():
        r = len(I)
        for mu in subset_counts(monomial(U)):
            data[column(r, mu)] += 1/scale(mu)
        for J in subset_counts(I):
            direct[len(J), monomial(diagrams[J]), n-r] += 1
        if r == n:
            c, m = len(U), Counter(U)
            for T, D in combinations_with_replacement(am.scope(n, False)[c], 2):
                data[join("ordinary_pair", c, T, D)] += m[T]*(m[D]-int(T == D))
        if r == n-2:
            data[join("polygons_once", len(U))] += 1
        for j, x in enumerate(curv.full(U, curv.angles)):
            totals[n-r+j] += (-1)**(n-r)*x
        for (s, tag), price in direct_angles(U).items():
            measured[s, tag, n-r] += price
    counts = transfers(n, False)
    assert all(value(row, data) == direct[k] for k, row in counts.items())
    assert direct.keys() <= counts.keys()
    observed = Counter()
    angle_table = transfers(n, True)
    assert measured.keys() <= angle_table.keys()
    for (s, U, d), row in angle_table.items():
        angle = value(row, data)
        assert angle == measured[s, U, d]
        observed[n-s] += (-1)**d*angle
    assert all(totals[j] == observed[j] for j in range(n+1))
    columns, rows = extension(n)
    for kind, tag, row in rows:
        a = value(row, data)
        assert a == 0 if kind == "eq" else a >= 0, (tag, a)
    return dict(variables=len(columns), rows=len(rows), faces=len(support),
                angle_coefficients=len(angle_table), flag_coefficients=len(counts),
                flags=sum(direct.values()), signed_volumes=[str(totals[j]) for j in range(n+1)])
