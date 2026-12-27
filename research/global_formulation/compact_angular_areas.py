"""Retaining-component area estimates and the degree-six Poincaré inequality."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import ceil, comb, floor, prod

from . import compact_angular_links as links
from .compact_angular_links import am, curv, join, summ, HALF, Z

DESCRIPTION = "research/global_formulation/compact_angular_areas.md"


def observations(p):
    """Read the existing rank, component and ordered-pair measurements."""
    types = curv.schema(p.n)
    S, M, P = {}, {}, {}
    for r in range(p.n + 1):
        S[r] = p.V[join("face_units", r)]
        for D in types:
            if D[1] <= r:
                M[r, D] = p.V[join("face_single", r, D)]
        for D, T in combinations_with_replacement(sorted(types), 2):
            if D[1] + T[1] <= r:
                x = p.V[join("face_twice", r, D, T)]
                P[r, D, T] = P[r, T, D] = x
    return S, M, P


def e8_prices(pairs):
    """Recover the exact codimension-six flat counts without a second E8 orbit."""
    D = ("E", 8)
    C, B = am.cert.Cpair(D)
    assert C == B
    lo, hi = Counter(), Counter()
    for i, j, T in pairs:
        x = C[i][i] * C[j][j] - C[i][j] ** 2
        assert x > 0 and C[i][j] > 0
        a = am.cert.atan(am.root(x) / C[i][j])[0]
        b = am.cert.atan(am.root(x, True) / C[i][j])[1]
        lo[T] += a / (2 * am.cert.PI1)
        hi[T] += b / (2 * am.cert.PI0)
    prices = {}
    for T in lo:
        unit = Q(prod(map(curv.order, T)), curv.order(D))
        count = ceil(lo[T] / unit)
        assert count == floor(hi[T] / unit) and count > 0
        prices[T] = count * unit
    return prices


@lru_cache(None)
def deficits(D):
    """Sum 1/4 minus the normalized corner angle by the remaining type."""
    r = D[1]
    G = curv.weights(D)
    pairs = [(i, j, curv.split(G, set(range(r)) - {i, j}))
             for i, j in combinations(range(r), 2)]
    counts = Counter(T for i, j, T in pairs)
    prices = e8_prices(pairs) if D == ("E", 8) else curv.flat_prices(D)
    values = {T: Q(m, 4) - prices[T] for T, m in counts.items()}
    assert all(x >= 0 for x in values.values())
    assert 4 * sum(values.values(), Z) == -links.defect(D)[2]
    return values


def area_floor():
    """Uniform lower bound on area divided by 2*pi, including triangles."""
    x = min((am.triangle_angles()[Z] - HALF) / 2, Q(1, 52))
    assert x > 0
    return x


def areas(n, M, P):
    """Normalized area sums marked by one occurrence in the retaining set."""
    r = n - 2
    types = curv.schema(n)
    result = {}
    for U in types:
        if U[1] > r:
            continue
        terms = [-M[r, U]]
        for D in types:
            single = links.deletion(D)[0]
            corners = sum(k * links.choose(n - D[1], r - a)
                          for (a, T), k in single.items() if T == U)
            delta = deficits(D)
            inside = sum((T.count(U) * x for T, x in delta.items()), Z)
            terms.append((Q(corners, 4) + inside) * M[n, D])
            if (n, D, U) in P:
                terms.append(sum(delta.values(), Z) * P[n, D, U])
        result[U] = summ(terms)
    return result


def coefficient(D, j):
    H = links.defect(D)
    return H[j] if j < len(H) else Z


def sixth_without_triples(n, S, M, P):
    """Degree six on the face side before subtracting the vertex triples."""
    terms = [64 * S[n - 6]]
    for (r, D), m in M.items():
        d = n - r
        if d <= 4:
            terms.append((-2) ** d * coefficient(D, 6 - d) * m)
    for (r, D, T), x in P.items():
        d = n - r
        if d <= 2:
            a = sum((coefficient(D, j) * coefficient(T, 6 - d - j)
                     for j in range(2, 5 - d)), Z)
            terms.append(HALF * (-2) ** d * a * x)
    return summ(terms)


def triple_upper(p, P):
    """Bound the remaining price on each ordered pair, preserving count data."""
    n = p.n
    types = curv.schema(n)
    A = {D: -coefficient(D, 2) for D in types}
    assert all(A[D] >= A[links.pool(D)] >= 0 for D in types)
    # Best upper bound at each rank and number of remaining components.
    U, cap = {(0, 0): Z}, {0: Z}
    for r in range(1, n + 1):
        for c in range(1, r + 1):
            U[r, c] = max(A[D] + U[r - D[1], c - 1] for D in types
                          if (r - D[1], c - 1) in U)
        cap[r] = max(U[r, c] for c in range(1, r + 1))
    terms = [A[D] * A[T] * cap[n - D[1] - T[1]] * x
             for (r, D, T), x in P.items() if r == n]
    # Subtract the count-specific saving with the smallest price of each pool.
    for c, group in p.classes.items():
        for D, T in combinations_with_replacement(group, 2):
            if (c, D, T) not in p.pair:
                continue
            r = n - D[1] - T[1]
            saving = A[D] * A[T] * (cap[r] - U[r, c - 2])
            if saving:
                x = p.V[join("ordinary_pair", c, D, T)]
                terms.append(-(1 if D == T else 2) * saving * x)
    return summ(terms) / 6


def add(p):
    """Append rows after compact_angular_links.add(p), with no new variables."""
    n = p.n
    assert n in (8, 9, 10) and not p.light
    before = len(p.B)
    S, M, P = observations(p)
    V2, V4 = p.V["surface_content"], p.V["four_content"]
    eps = area_floor()
    total = V2 - eps * S[n - 2]
    for U, value in areas(n, M, P).items():
        excess = value - eps * M[n - 2, U]
        p.ge(join("retaining_area_lower", U), excess)
        p.ge(join("retaining_area_upper", U), ((n - 2) // U[1]) * total - excess)
    known = (comb(n, 6) * S[n] - 4 * comb(n - 2, 4) * V2
             + 16 * comb(n - 4, 2) * V4)
    p.ge("curvature_six_upper",
         known - sixth_without_triples(n, S, M, P) + triple_upper(p, P))
    return dict(variables=0, equalities=0, inequalities=len(p.B) - before)
