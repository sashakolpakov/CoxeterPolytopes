"""A lower price for deleting two walls from the support of a polygon."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_model as am
from . import compact_incenter_example

DESCRIPTION = "research/global_formulation/compact_angular_pair_charge.md"
SUPPLEMENTS = (
    am.DESCRIPTION, am.cert.DESCRIPTION,
    "research/global_formulation/compact_angular_long_sections.md",
    "research/global_formulation/compact_angular_model.py",
    "research/global_formulation/compact_angular_dual.py",
    "research/global_formulation/compact_distances.py",
    "research/global_formulation/data.py",
    "research/global_formulation/compact_incenter_example.py",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "data/known_examples/bugaenko_compact_h8.json",
)

GRID = 10**7
TYPES = tuple(T for T in am.data.finite_types() if T[1] <= 8)


@lru_cache(None)
def coefficients(T):
    """Each triple records i, j and a lower bound on 2 asin(k_ij)/pi."""
    n = T[1]
    if n == 1:
        return ()
    if n == 2:
        m = {("A", 2): 3, ("B", 2): 4, am.BIG: 5}[T]
        return ((0, 1, Q(m-2, m)),)
    K = am.cert.data_at(T)[2]
    return tuple((i, j, 2*am.excess(K[i][j], False))
                 for i, j in combinations(range(n), 2))


def positive(A):
    """Exact congruence by positive leading pivots."""
    while A:
        h = A[0][0]
        if h <= 0:
            return False
        A = [[x-row[0]*y/h for x, y in zip(row[1:], A[0][1:], strict=True)]
             for row in A[1:]]
    return True


@lru_cache(None)
def prices(T):
    """The total angular price R and the surviving energy price lambda."""
    pairs = coefficients(T)
    R = sum((rho for _, _, rho in pairs), Q(0))
    n = T[1]
    if n < 3:
        return R, Q(0)
    I = range(n)
    blocks = [(rho, am.cert.deleted(T, i, j)[0]) for i, j, rho in pairs]
    B = [[sum(rho*C[x][y] for rho, C in blocks) for y in I] for x in I]
    U = am.cert.Cpair(T)[1]
    C = [[am.cert.ceil(U[x][y]) for y in I] for x in I]
    assert all(B[x][y] == B[y][x] and C[x][y] == C[y][x] for x in I for y in I)
    assert positive(C)

    def valid(k):
        a = Q(k, GRID)
        return positive([[B[x][y]-a*C[x][y] for y in I] for x in I])

    lo, hi = 0, (R*GRID)//1 + 1
    assert valid(lo)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if valid(mid):
            lo = mid
        else:
            hi = mid
    assert 0 < lo and valid(lo) and Q(lo, GRID) <= R
    return R, Q(lo, GRID)


def possible(r, c):
    return r == c == 0 or 1 <= c <= r


@lru_cache(None)
def minimum(r, c):
    """Least total angular price on the remaining orthogonal components."""
    assert 0 <= r <= 8 and possible(r, c)
    if r == 0:
        return Q(0)
    return min(prices(T)[0]+minimum(r-T[1], c-1) for T in TYPES
               if possible(r-T[1], c-1))


@lru_cache(None)
def lower(r, c):
    """Uniform coefficient on W_S at retaining rank r and component count c."""
    assert r in (6, 7, 8) and 1 <= c <= r
    value = min(prices(T)[1]+minimum(r-T[1], c-1) for T in TYPES
                if possible(r-T[1], c-1))
    assert 0 <= value <= minimum(r, c)
    return value


def control(fixture):
    """Recompute all H8 retaining and twice-deleted energies in the exact field."""
    table = {str(r): [str(lower(r, c)) for c in range(1, r+1)] for r in (6, 7, 8)}
    sample = fixture.example()
    F, _, dot, walls, G, vertices, _, _, _ = sample
    z, _ = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)

    @lru_cache(None)
    def projection(S):
        C = fixture.inverse([[G[i][j] for j in S] for i in S], F)
        energy = sum((f[i]*C[a][b]*f[j] for a, i in enumerate(S)
                      for b, j in enumerate(S)), F(0))
        return C, delta+energy

    faces = Counter(S for I in vertices for S in combinations(sorted(I), 6))
    counts, checked = Counter(), 0
    for S, size in sorted(faces.items()):
        assert size >= 3
        parts = am.match_components(S, G, TYPES)
        c = len(parts)
        C, W = projection(S)
        total = F(0)
        for T, nodes in parts:
            for i, j, rho in coefficients(T):
                a, b = S.index(nodes[i]), S.index(nodes[j])
                if T[1] >= 3:
                    k = am.cert.data_at(T)[2][i][j]
                    assert C[a][b].sign() > 0
                    assert (C[a][b]*C[a][b]-k*k*C[a][a]*C[b][b]).sign() >= 0
                rest = tuple(x for x in S if x not in (nodes[i], nodes[j]))
                _, reduced = projection(rest)
                assert reduced.sign() > 0 and (W-reduced).sign() >= 0
                total += reduced*rho
                checked += 1
        assert (total-W*lower(6, c)).sign() >= 0
        counts[str(c)] += 1
    assert faces and checked
    return dict(polygons=len(faces), same_component_pairs=checked,
                component_counts=dict(counts), lower=table,
                irreducible_prices={am.code(T): [str(x) for x in prices(T)] for T in TYPES})
