"""Even face cancellation and six-face flux in the common angular lift."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from . import compact_angular_radial_four as radial
from .compact_angular_signs import join

wf = radial.wf
am, series, curv = wf.am, wf.series, wf.div.curv
DESCRIPTION = "research/global_formulation/compact_angular_six_flux.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    radial.DESCRIPTION, *radial.SUPPLEMENTS,
    "research/global_formulation/compact_angular_radial_four.py",
    "research/global_formulation/compact_angular_higher_signs.md",
    "research/global_formulation/compact_angular_face_series.md",
    "research/global_formulation/compact_angular_walks.py",
    "research/global_formulation/compact_angular_divergence.py")))


@lru_cache(None)
def euler(m):
    """Even-rank Mobius coefficients of a Boolean interval."""
    assert m >= 0 and not m % 2
    if not m:
        return 1
    return -sum(comb(m, j)*euler(j) for j in range(0, m, 2))


def counts(n, m, floor):
    """The signed count sum with weight W_F minus floor times delta."""
    assert 2 <= m <= n and not m % 2
    out = Counter()
    for j in range(0, m+1, 2):
        a = 2**j*euler(m-j)
        for k, v in wf.near.count(n, m, j).items():
            out[k] += a*v
        out[join("face_units", n-j)] -= a*floor*comb(n-j, m-j)
    return out


@lru_cache(None)
def nu(T, degree):
    """Upper price on the energy left after two or four releases in T."""
    assert degree in (2, 4)
    if T[1] <= degree:
        return Q()
    index = degree//2-1
    total = wf.four.totals(T)[index]
    boxes = wf.four.intervals(T)[index]
    nodes = range(T[1])
    reduced = {I: wf.four.walks.principal(T, tuple(i for i in nodes if i not in I))[1]
               for I in boxes}
    C = [[am.cert.floor(x, 10**10) for x in row] for row in am.cert.Cpair(T)[0]]
    B = [[Q() for _ in nodes] for _ in nodes]
    for i in nodes:
        for j in range(i, T[1]):
            price = {I: P[i][j] for I, P in reduced.items()}
            b = wf.four._maximum(total, boxes, price)
            B[i][j] = B[j][i] = am.cert.ceil(b, 10**10)
    assert all(C[i][j] == C[j][i] for i in nodes for j in nodes)
    assert wf.pair.positive(C)

    def valid(a):
        return wf.pair.positive([[a*C[i][j]-B[i][j] for j in nodes] for i in nodes])

    grid = 10**7
    lo, hi = 0, (total*grid)//1+1
    while hi-lo > 1:
        k = (hi+lo)//2
        if valid(Q(k, grid)):
            hi = k
        else:
            lo = k
    value = min(total, Q(hi, grid))
    assert value == total or valid(value)
    return value


def types(r, S):
    """Keep the independent dihedral tags in the ordinary columns."""
    return S+(curv.A1,)*(r-series.weight(S))


def moments(T):
    if T in (curv.I5, curv.I6, curv.IINF):
        return {curv.I5: Q(3, 5), curv.I6: Q(2, 3), curv.IINF: Q(1)}[T], Q()
    return wf.four.totals(T)


def totals(A):
    pairs, fours = Q(), Q()
    for T in A:
        r, q = moments(T)
        fours += q+pairs*r
        pairs += r
    return pairs, fours


def quartets(r, costs, floor):
    """K24 upper prices, one common weighted slope per component count."""
    data, best = {}, {}
    for S in series.indices(r):
        A = types(r, S)
        c = len(A)
        total = totals(A)[1]
        alpha = []
        for i, T in enumerate(A):
            p, q = totals(A[:i]+A[i+1:])
            a = nu(T, 4)+p*nu(T, 2)+q
            assert 0 <= a <= total
            alpha.append(a)
        best[c] = max(best.get(c, Q()), *alpha)
        data[S] = A, total, alpha
    assert set(best) == set(range(1, r+1))
    intercept = {}
    for S, (A, total, alpha) in data.items():
        b = best[len(A)]
        debit = sum((b-a)*costs[series.pool(T)] for T, a in zip(A, alpha, strict=True))
        intercept[S] = (1-floor)*total-b-debit
    return best, intercept


def pair_floor(A, costs, floor):
    """K42 lower price for the shifted height of each released face."""
    a = 1+sum(costs[series.pool(T)] for T in A)
    out = Q()
    for T in A:
        b = a-costs[series.pool(T)]
        if T[1] == 2:
            assert b >= floor
            out += moments(T)[0]*(b-floor)
            continue
        for i, j, rho in wf.pair.coefficients(T):
            h = b+sum(costs[series.pool(U)] for U in wf.div.deletion(T, (i, j)))
            assert h >= floor
            out += rho*(h-floor)
    return out


def budgets(r, c):
    """Chord upper bound on the six-face flux at a four-face."""
    assert 1 <= c <= r and 4 <= r <= 6
    N = comb(r, 2)
    sine = N-(r-c)*(1-am.root(3, True)/2)
    B = sine/12
    if c == r:
        u = Q(2, r)
        B = N*u*(1-u)/3
    D = B-Q(3, 50)*sine
    assert B >= 2*D > 0
    return B, D


def rows(n):
    """Additional homogeneous rows on the existing angular measurements."""
    assert n in (8, 9, 10)
    r = n-2
    costs = wf.heights.cost_table(n)
    m = {d: {S: 1+sum(costs[T] for T in wf.retaining(n-d, S))
             for S in series.indices(n-d)} for d in (2, 4, 6)}
    floor = min(m[6].values())
    assert floor >= 1
    base = counts(n, 6, floor)
    best, intercept = quartets(r, costs, floor)
    bounds = {c: budgets(r-2, c) for c in range(1, r-1)}
    star = max(B for B, _ in bounds.values())
    factor = am.up(32/am.cert.PI0)
    scale = factor*star
    flux = scale*am.up(1/(2*am.cert.PI0))
    small = {c: radial.budgets(r, c) for c in range(1, r+1)}
    beta = wf.angles(n)

    loss = {}
    for d in (2, 4):
        for S, a in m[d].items():
            b = min(m[d+2][U] for U, *_ in wf.div.channels(d, n-d, S))
            assert b >= 1
            loss[d, S] = min(a, b)
    for S in m[4]:
        value = pair_floor(types(r-2, S), costs, floor)
        wf.put(base, join("div_volume", 4, *S), -16*value)
    for S, x in intercept.items():
        wf.put(base, join("div_volume", 2, *S), 4*x)

    for cash6 in (0, 1, 2):
        common = base.copy()
        for S, a in m[6].items():
            use = (Q(), Q(1), a)[cash6]
            wf.put(common, join("div_volume", 6, *S), 64*(use-floor))
            wf.put(common, join("div_energy", 6, *S), -Q(32, 5)*(a-use))
            wf.put(common, join("div_second", 6, *S), Q(32, 5)*(a-use))
        for S, a in m[4].items():
            B, D = bounds[len(types(r-2, S))]
            use = (Q(), Q(1), loss[4, S])[cash6]
            wf.put(common, join("div_energy", 4, *S), factor*(a-use)*B)
            wf.put(common, join("div_second", 4, *S), -factor*(a-use)*D)

        for cash4 in (0, 1, 2):
            core = common.copy()
            for S, a in m[4].items():
                use = (Q(), Q(1), a)[cash4]
                wf.put(core, join("div_volume", 4, *S), scale*(use-a))
            for S in m[2]:
                B, D = small[len(types(r, S))]
                use = (Q(), Q(1), loss[2, S])[cash4]
                wf.put(core, join("div_energy", 2, *S), -flux*use*B)
                wf.put(core, join("div_second", 2, *S), flux*use*D)

            for index, ys in enumerate(wf.SLOPES):
                out = core.copy()
                for key, (_, hi) in beta.items():
                    c = key[0]
                    B, D = small[c]
                    for j, y in zip(wf.SIZES, ys, strict=True):
                        q = flux*(B*y*y-D*y**4)+4*best[c]
                        t = flux*(B*(1-2*y)-D*(1-4*y**3)/3)-4*best[c]
                        assert q > 0
                        wf.put(out, join("size_z", j, *key), q*hi)
                        wf.put(out, join("size_angle", j, *key), t)
                yield "ge", join("six_flux", cash6, cash4, index), {
                    key: x for key, x in out.items() if x}
