"""Use the solid angles of a vertex's spherical factors on all incident faces."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, prod

from . import compact_angular_higher_signs as hs
from .compact_angular_higher_signs import am, combine, curv, join, links, vertex

DESCRIPTION = "research/global_formulation/compact_angular_polar_cost.md"
GRID = 100000
ROOTS = tuple(Q(i, 8) for i in range(2, 17))


@lru_cache(None)
def polar(D):
    """Denham's solid angle for a simple system. Use label five in the pool."""
    f, r = D
    if f == "A":
        degrees = range(2, r+2)
    elif f == "B":
        degrees = range(2, 2*r+1, 2)
    elif f == "D":
        degrees = (*range(2, 2*r, 2), r)
    else:
        degrees = {("E", 6): (2, 5, 6, 8, 9, 12), ("E", 7): (2, 6, 8, 10, 12, 14, 18),
                   ("E", 8): (2, 8, 12, 14, 18, 20, 24, 30), ("F", 4): (2, 6, 8, 12),
                   ("H", 3): (2, 6, 10), ("H", 4): (2, 12, 20, 30), am.BIG: (2, 5)}[D]
    assert len(degrees) == r and prod(degrees) == curv.order(D)
    return prod(Q(d-1, d) for d in degrees)


@lru_cache(None)
def factor(D, A):
    if len(A) < 2:
        return Q(1)
    induced = 2**len(A)*prod(map(polar, curv.split(curv.weights(D), A)))
    # Orthant expansion. The best matching on each even subset lower
    # bounds its sign moment by repeated positive association.
    pairs = hs.mark_weights(D, 2)

    @lru_cache(None)
    def matching(B):
        if not B:
            return Q(1)
        return max(pairs[B[0], B[j]]*matching(B[1:j]+B[j+1:]) for j in range(1, len(B)))

    sign = sum(matching(B) for i in range(0, len(A)+1, 2) for B in combinations(A, i))
    eta = max(induced, sign)
    assert 1 <= eta <= 2**(len(A)-1)
    return eta


@lru_cache(None)
def rounded(q, eta):
    """Ceiling of eta^(-2/(q-1)), checked by integer powers."""
    u, v = eta.numerator**2, eta.denominator**2 * GRID**(q-1)
    lo, hi = 0, GRID
    while hi-lo > 1:
        k = (lo+hi)//2
        if u*k**(q-1) >= v:
            hi = k
        else:
            lo = k
    assert u*lo**(q-1) < v <= u*hi**(q-1)
    return Q(hi, GRID)


@lru_cache(None)
def saved(D, q):
    p = Counter()
    for j in range(2, min(D[1], q)+1):
        for A in combinations(range(D[1]), j):
            p[j] += 1-rounded(q, factor(D, A))
    return p


@lru_cache(None)
def cost(n, q):
    """Upper bound the sum of the rounded products by inclusion-exclusion."""
    row = Counter(total=comb(n, q))
    for c, types in am.scope(n, False).items():
        for D in types:
            row[join("copies", c, D)] -= sum(links.choose(n-D[1], q-i)*x
                                             for i, x in saved(D, q).items())
        for D, E in combinations_with_replacement(types, 2):
            if not am.types_together(n, c, D, E):
                continue
            a = sum((links.choose(n-D[1]-E[1], q-i-j)*x*y
                     for i, x in saved(D, q).items() for j, y in saved(E, q).items()), Q(0))
            row[join("pair", c, D, E)] += a/(1+(D == E))
    return {k: v for k, v in row.items() if v}


def rows(n):
    assert n in (8, 9, 10)
    for q in range(2, n+1):
        b = Q(q-1, 2)
        a = Q(1, 4)
        net = combine((1, cost(n, q)), (-a*comb(n, q), {"total": 1}))
        for label, supports in [("all", range(q, n+1)), ("ordinary", (n,))]:
            if label == "ordinary" and n == q:
                continue
            faces = {hs.face(n, m, q): 2**q for m in supports}
            mass = {vertex(n, m): comb(m, q) for m in supports}
            for i, t in enumerate(ROOTS):
                d = b*t**(q+1)
                s = (b+1)*t**(q-1)-a*d
                assert s > 0
                yield "ge", join("polar_cost", q, label, i), combine((1, faces), (-s, mass), (d, net))


def control(fixture):
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    constraints = list(rows(n))
    blank = set().union(*(row.keys() for _, _, row in constraints))
    types = sorted({D for group in am.scope(n, False).values() for D in group})
    faces = defaultdict(list)
    data = []
    checks = 0
    for p, I in enumerate(vertices):
        parts = am.match_components(I, G, types)
        c = len(parts)
        counts = Counter(total=1)
        for i, (D, _) in enumerate(parts):
            counts[join("copies", c, D)] += 1
            for E, _ in parts[:i]:
                counts[join("pair", c, *sorted((D, E)))] += 1+(D == E)
        data.append(counts)
        for q in range(2, n+1):
            subtotal = 0
            for L in combinations(I, q):
                faces[frozenset(I)-set(L)].append(p)
                v = [rounded(q, factor(D, tuple(i for i, u in enumerate(J) if u in L)))
                     for D, J in parts]
                bound = 1-sum(1-x for x in v)+sum((1-x)*(1-y) for x, y in combinations(v, 2))
                assert Q(1, 4) <= prod(v) <= bound
                subtotal += bound
                checks += 1
            assert sum(a*counts[s] for s, a in cost(n, q).items()) == subtotal

    subsets = sorted(faces, key=lambda R: (len(R), sorted(R)))
    inverses = {}
    for R in subsets:
        S = sorted(R)
        inverses[R] = fixture.inverse([[G[i][j] for j in S] for i in S], F) if S else []
    for _, centre, *_ in actual.values():
        H = [dot(centre, p)*dot(centre, p)/a for p, a in zip(rays, norms, strict=True)]
        point = {s: F(0) for s in blank}
        for h, counts in zip(H, data, strict=True):
            for k, v in counts.items():
                if k in blank:
                    point[k] += v*h
        delta = -dot(centre, centre)
        f = [-dot(centre, w) for w in walls]
        weights = {}
        for R in subsets:
            S, C = sorted(R), inverses[R]
            projection = delta+sum((C[a][b]*f[i]*f[j] for a, i in enumerate(S)
                                    for b, j in enumerate(S)), F(0))
            weights[R] = projection-sum((w for J, w in weights.items() if J < R), F(0))
            assert weights[R].sign() >= 0
            q = n-len(R)
            point[vertex(n, q)] += weights[R]*len(faces[R])
            for J, w in weights.items():
                if J <= R:
                    point[hs.face(n, n-len(J), q)] += w
        for kind, tag, row in constraints:
            assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(constraints), centres=len(actual), faces=len(faces), products=checks)
