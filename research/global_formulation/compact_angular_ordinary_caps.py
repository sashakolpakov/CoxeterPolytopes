"""Cap bounds averaged over all releases using ordinary incidence columns."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt

from . import compact_angular_higher_signs as signs, compact_angular_model as am
from . import compact_angular_walks as walks
from .compact_all_vertices import bracket
from .compact_angular_links import curv, join, pool

DESCRIPTION = "research/global_formulation/compact_angular_ordinary_caps.md"
SUPPLEMENTS = (signs.DESCRIPTION, walks.DESCRIPTION,
               "research/global_formulation/compact_angular_higher_signs.py",
               "research/global_formulation/compact_angular_walks.py",
               "research/global_formulation/compact_angular_links.md")


def positive(A):
    """Test positive definiteness by fraction-free elimination without pivoting."""
    assert all(a == b for row, col in zip(A, zip(*A), strict=True)
               for a, b in zip(row, col, strict=True))
    previous = 1
    for k in range(len(A)):
        pivot = A[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(A)):
            for j in range(k+1, len(A)):
                A[i][j], rem = divmod(pivot*A[i][j]-A[i][k]*A[k][j], previous)
                assert not rem
        previous = pivot
    return True


def mass(n, q, T, k, avoid=()):
    """Total weight of releases avoiding a specified support in the component."""
    if n-len(avoid) < q:
        return Q()
    a = signs.marks(T, k, avoid) if k else Q(1)
    return comb(n-len(avoid)-k, q-k)*a


@lru_cache(None)
def retained(n, q, T, k=0):
    """A lower fraction of the component energy after a weighted release."""
    assert 0 <= k <= q < n and k <= T[1] <= n
    total = mass(n, q, T, k)
    assert total > 0
    if not q:
        return Q(1)
    if T[1] == k:
        return Q()
    if T == am.BIG:
        return Q(comb(n-2, q), comb(n, q))
    if T[1] == 1:
        return Q(n-q, n)

    I = range(T[1])
    M = [[Q() for j in I] for i in I]
    for J, (low, _) in walks.coefficients(T).items():
        factor = mass(n, q, T, k, J)/total
        for i in J:
            for j in J:
                M[i][j] += factor*low[i][j]
    C = am.cert.Cpair(T)[1]
    scale, grid = 10**12, 10**7
    A = [[M[i][j]*scale//1 for j in I] for i in I]
    B = [[-(-C[i][j]*scale//1) for j in I] for i in I]
    lo, hi = 0, grid+1
    while hi-lo > 1:
        c = (lo+hi)//2
        if positive([[grid*A[i][j]-c*B[i][j] for j in I] for i in I]):
            lo = c
        else:
            hi = c
    # Singletons alone give a positive fallback in every unmarked finite type.
    safe = min(mass(n, q, T, k, (i,)) for i in I)/(total*max(map(sum, C)))
    result = max(Q(lo, grid), safe)
    assert 0 <= result <= 1
    return result


def square(q, x):
    """Square of the convex cap function, for rational or quadratic field x."""
    a = min(Q(1, 4), Q(q-3, q+1))
    y = x/(1-a+a*x)
    result = y
    for _ in range(q-2):
        result *= y
    return result


@lru_cache(None)
def price(q, x):
    """Use a single lower price consistently, including on repeated types."""
    y = square(q, x)
    scale = 10**16
    s = isqrt(y*scale**2//1)
    assert 0 <= s*s <= y*scale**2 < (s+1)**2
    return Q(s, scale)


def comparisons(n, q):
    types = sorted(curv.schema(n))
    N = comb(n, q)
    base = {T: price(q, retained(n, q, pool(T))) for T in types}
    if q <= n-2:
        assert min(base.values()) > 0
    marked = []
    for T in types:
        for k in (2, 4):
            if q < k or not signs.marks(pool(T), k):
                continue
            own = price(q, retained(n, q, pool(T), k))
            if own:
                peers = {D: price(q, retained(n-k, q-k, pool(D)))
                         for D in types if D[1]+T[1] <= n}
                marked.append((T, own, mass(n, q, pool(T), k), peers))
    # Breakpoints of the unmarked price require no numerical angle grid.
    for i, threshold in enumerate(sorted(set(base.values()))):
        row = Counter({join("face_units", n-q): 2**q, join("face_units", n): -N*threshold})
        for T in types:
            row[join("face_single", n, T)] += N*max(Q(), threshold-base[T])
        for T, D in combinations_with_replacement(types, 2):
            if T[1]+D[1] <= n:
                common = max(Q(), threshold-max(base[T], base[D]))
                row[join("face_twice", n, T, D)] -= Q(N*(T[1]+D[1]), n*(1+(T == D)))*common
        for T, own, weight, peers in marked:
            # The first row uses the guaranteed marked contribution with no pair penalty.
            t = min((own, *peers.values())) if i == 0 else min(threshold, own)
            row[join("face_single", n, T)] -= weight*t
            for D, other in peers.items():
                if other < t:
                    pair = join("face_twice", n, *sorted((T, D)))
                    row[pair] += weight*(t-other)
        yield "ge", join("ordinary_polar_cap", q, i), {key: v for key, v in row.items() if v}


def rows(n):
    assert n in (8, 9, 10)
    for q in range(3, n):
        yield from comparisons(n, q)


def control(fixture):
    """Check every averaged comparison against the actual releases in H8."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    centre = next(iter(actual.values()))[1]
    f = [-dot(centre, w) for w in walls]
    delta = -dot(centre, centre)
    allowed = sorted({T for a in am.scope(n, False).values() for T in a})
    parts = [am.match_components(I, G, allowed) for I in vertices]
    point = defaultdict(lambda: F(0))
    point[join("face_units", n)] = F(len(vertices))
    for components in parts:
        counts = Counter(T for T, _ in components)
        for T, count in counts.items():
            point[join("face_single", n, T)] += count
        for T, D in combinations_with_replacement(sorted(counts), 2):
            point[join("face_twice", n, T, D)] += counts[T]*(counts[D]-(D == T))

    heights = {}
    checked = tested = incidences = 0
    for q in range(3, n):
        lower, upper = Q(), Q()
        for p, I in enumerate(vertices):
            v = dot(centre, rays[p])
            H2 = v*v/norms[p]
            observed = defaultdict(lambda: F(0))
            weights = Counter()
            for kept in combinations(I, n-q):
                S = frozenset(kept)
                if S not in heights:
                    C = fixture.inverse([[G[i][j] for j in kept] for i in kept], F)
                    heights[S] = delta+sum((C[a][b]*f[i]*f[j] for a, i in enumerate(kept)
                                             for b, j in enumerate(kept)), F(0))
                    point[join("face_units", n-q)] += 1
                x = heights[S]/H2
                assert x.sign() > 0 and (1-x).sign() >= 0
                marks = {(-1, 0): Q(1)}
                for a, (T, L) in enumerate(parts[p]):
                    for k in (2, 4):
                        if k <= q:
                            w = sum((c for A, c in signs.mark_weights(T, k).items()
                                     if all(L[i] not in S for i in A)), Q())
                            if w:
                                marks[a, k] = w
                for key, w in marks.items():
                    weights[key] += w
                    observed[key] += x*w
                lo, hi = bracket(square(q, x), True, 10**18)
                lower += lo*sum(marks.values())
                upper += hi*sum(marks.values())
                incidences += 1

            for (a, k), w in weights.items():
                assert w == (mass(n, q, parts[p][a][0], k) if k else comb(n, q))
                bound = min(retained(n, q, T, k) if i == a else retained(n-k, q-k, T)
                            for i, (T, _) in enumerate(parts[p]))
                assert (observed[a, k]-w*bound).sign() >= 0
                checked += 1
        lhs = point[join("face_units", n-q)]*2**q
        assert (lhs-upper).sign() >= 0
        for kind, tag, row in comparisons(n, q):
            value = am.element_value(row, point, F)
            assert kind == "ge" and (lower-lhs+value).sign() >= 0, tag
            tested += 1
    return dict(rows=tested, projections=len(heights), incidences=incidences,
                averaged_comparisons=checked, centres=1)
