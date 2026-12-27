"""Quadratic four-face flux, priced jointly with the polygon pair term."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_weighted_four as wf
from .compact_angular_signs import combine, join

DESCRIPTION = "research/global_formulation/compact_angular_quadratic_flux.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    wf.DESCRIPTION, *wf.SUPPLEMENTS,
    "research/global_formulation/compact_angular_weighted_four.py",
    "research/global_formulation/compact_angular_signs.py")))
am, series, cert = wf.am, wf.series, wf.am.cert
GRID = 10**6
MATRIX = 10**10
P = cert.ceil(2/cert.PI0, MATRIX)
RADII = (None, Q(1), Q(3, 4), Q(1, 2), Q(1, 3))


def _positive(a):
    """Sylvester's criterion by fraction-free symmetric elimination."""
    previous = 1
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(a)):
            for j in range(i, len(a)):
                v, rem = divmod(pivot*a[i][j]-a[k][i]*a[k][j], previous)
                assert not rem
                a[i][j] = v
        previous = pivot
    return True


@lru_cache(None)
def _component(T):
    """Energy bounds, flux less internal pair costs, axis sum, pair sum."""
    rho = dict(((i, j), b) for i, j, b in wf.pair.coefficients(T))
    R = sum(rho.values(), Q())
    if T == am.BIG:
        # A single coordinate sqrt(e) covers every isolated label >= 5.
        low = (1+am.root(5))/4
        return [[Q(1)]], [[Q(1)]], [[P*am.root(1-low*low, True)]], [Q(2)], R

    C, U = cert.Cpair(T)
    v, V, k, K, _ = cert.data_at(T)
    I = range(T[1])
    B = [[Q() for _ in I] for _ in I]
    for i, j in combinations(I, 2):
        s, S = am.root(1-K[i][j]**2), am.root(1-k[i][j]**2, True)
        assert 0 < s <= S
        left = cert.deleted(T, i, j)[0]
        for a in I:
            for b in range(a, T[1]):
                plus = V[i][a]*V[j][b]+V[j][a]*V[i][b]
                minus = v[i][a]*v[i][b]+v[j][a]*v[j][b]
                x = P*(plus/s-k[i][j]*minus/S)-4*rho[i, j]*left[a][b]
                B[a][b] += cert.ceil(x, MATRIX)
                B[b][a] = B[a][b]
    total = [sum(V[i][a] for i in I) for a in I]
    return C, U, B, total, R


def _floor(x):
    return (MATRIX*x)//1


@lru_cache(None)
def price(components):
    """Return upper Lambda and lower R for this pooled polygon type."""
    blocks = [_component(T) for T in components]
    R = sum(z[-1] for z in blocks)
    n = sum(len(z[0]) for z in blocks)
    I = range(n)
    L, H, B = ([[0]*n for _ in I] for _ in range(3))
    axes = []
    for C, U, internal, total, local in blocks:
        start = len(axes)
        for i, x in enumerate(total):
            a = start+i
            for j in range(len(C)):
                b = start+j
                L[a][b] = _floor(C[i][j])
                H[a][b] = -_floor(-U[i][j])
                B[a][b] = -_floor(4*(R-local)*C[i][j]-internal[i][j])
            for b, y in enumerate(axes):
                B[a][b] = B[b][a] = -_floor(-P*x*y)
        axes.extend(total)
    assert len(axes) == n
    assert _positive([a[:] for a in L]) and _positive([a[:] for a in H])

    def valid(q):
        C = L if q >= 0 else H
        return _positive([[q*C[i][j]-GRID*B[i][j] for j in I] for i in I])

    pairs = comb(sum(T[1] for T in components), 2)
    lo, hi = -(4*pairs+1)*GRID, (pairs+1)*GRID
    while not valid(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if valid(mid):
            hi = mid
        else:
            lo = mid
    assert valid(hi)
    return Q(hi, GRID), R


def rows(n):
    """Append only inequalities on the existing common measurements."""
    assert n in (8, 9, 10)
    r, costs = n-2, wf.heights.cost_table(n)
    types, best = {}, {}
    for S in series.indices(r):
        components = tuple(sorted(wf.retaining(r, S)))
        c = len(components)
        a, R = price(components)
        floor = sum(costs[T] for T in components)
        types[S] = c, a, R, floor
        best[c] = max(best.get(c, a), a)
    assert set(best) == set(range(1, r+1))

    base = Counter(combine((-16, wf.near.count(n, 4, 4)),
                           (-5, wf.near.count(n, 4, 0)),
                           (4, wf.near.count(n, 4, 2)), (1, wf.four.upper(n))))
    for S, (c, a, R, floor) in types.items():
        wf.put(base, join("div_volume", 2, *S), -best[c]-4*R-(best[c]-a)*floor)
    for key, (l, h) in wf.angles(n).items():
        a = best[key[0]]
        for size in wf.SIZES:
            wf.put(base, join("size_z", size, *key), a*(h if a >= 0 else l))
            wf.put(base, join("size_angle", size, *key), -a)
    for number, t in enumerate(RADII):
        out = base.copy()
        if t is not None:
            for S in series.indices(r-2):
                floor = 1+sum(costs[T] for T in wf.retaining(r-2, S))
                wf.put(out, join("div_volume", 4, *S), -40*floor/t)
                wf.put(out, join("div_energy", 4, *S), 20*floor*(2/t+1/t**2))
                wf.put(out, join("div_second", 4, *S), -20*floor/t**2)
        yield "ge", join("quadratic_flux", number), {k: v for k, v in out.items() if v}
