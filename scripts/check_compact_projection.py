"""Exact arithmetic for the geometric compact projection estimates. No solver."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

SCALE = 10**12


def lo(x):
    """Lower rational enclosure of sqrt(x)."""
    return Q(isqrt(x * SCALE**2 // 1), SCALE)


def hi(x):
    return lo(x) + Q(1, SCALE)


def J_lower(k2):
    return lo(k2) / (1 + hi(1 - k2))


def T(e):
    return 4 * e / (1 + e)**2


def scalar_checks():
    p, g = 2-hi(3), lo(3)-hi(2)
    for b, upper in [(Q(1, 3), 2-lo(3)), (Q(1, 2), hi(3)-lo(2)), (Q(4, 5), Q('.39'))]:
        assert hi(1+4/b)*upper + upper**2/4 < 1
    assert (5-hi(17))/2 > Q('.438')
    assert J_lower(Q(1, 2)) > Q('.39')
    assert J_lower(Q(4, 9)) + Q('.39')/2 > Q('.576')
    assert 2-lo(2)-3*p/2 < p
    assert Q('.75')-2*p < p and Q('.75')-3*p/2 < Q('.39')
    assert 2*g+p/2 > Q('.75')
    a = Q('.424')-p
    assert a < Q('.157') and 2*a < g
    assert T(a) < Q(1, 2)
    assert 2*a*a*(1+a*a) < (1-a*a)**2  # log concavity
    t = Q('.424')/3
    assert 3*(4*t/(1-t*t))**2 < 1
    assert 4*p > 1 and p+g+Q('.424') > 1
    print('Pair, triple, four- and five-component arithmetic OK')


def rank_five_checks():
    for r in (5, 6, 7):
        assert all(2*i*(r-i) >= (i+1)*(r+1-i) for i in range(2, r-1))
    u, cap = hi(2)-1, Q('.8285')
    b = (3+lo(5))/8
    assert 2*u < cap and cap/6 < Q(1, 4)
    assert (Q(5, 3)-cap/6)*b > 1 and 2-2/(3*b) > cap
    assert Q(3, 8)+Q(2, 3) > 1
    s, t = Q('.432'), Q('.597')
    assert Q(3, 5) > T(s*s*6/5) and Q(2, 3) > T(t*t*3/4)
    assert s < t < 2*s and 2*(s*s+(t-s)**2) > u
    print('Rank-five threshold arithmetic OK')


def inverse_gram(r, arms):
    # A path, or a trivalent tree with the three specified arm lengths.
    edges = []
    j = 0
    for length in arms:
        prev = 0
        for _ in range(length):
            j += 1
            edges.append((prev, j))
            prev = j
    assert j == r-1
    rows = [[Q(int(i == j)) for j in range(r)] * 2 for i in range(r)]
    for i, j in edges:
        rows[i][j] = rows[j][i] = Q(-1, 2)
    for i in range(r):
        d = rows[i][i]
        assert d > 0
        rows[i] = [x/d for x in rows[i]]
        for j in range(r):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i], strict=True)]
    return edges, [row[r:] for row in rows]


def flag_energy(r, arms):
    edges, C = inverse_gram(r, arms)

    def k2(i, j):
        return C[i][j]**2 / (C[i][i] * C[j][j])

    bounds = {e: J_lower(k2(*e)) for e in edges}
    best = max(bounds.values())
    for e, f in combinations(edges, 2):
        if set(e) & set(f):
            continue
        # Orient the two disjoint edges towards the unique joining path.
        u, v = max(((i, j) for i in e for j in f), key=lambda ij: k2(*ij))
        for i in e:
            for j in f:
                assert k2(i, j) == k2(i, u)*k2(u, v)*k2(v, j)
        score = (lo(bounds[e])+lo(bounds[f]))**2 / (2+2*hi(k2(u, v)))
        best = max(best, score)
    return best


def flag_checks():
    floors = [0, 0, 267, 317, 409, 472, 513, 540, 580]
    for r in range(2, 13):
        types = {'A': (r-1,)}
        if r >= 4:
            types['D'] = (1, 1, r-3)
        if 6 <= r <= 8:
            types['E'] = (1, 2, r-4)
        values = {typ: int(1000*flag_energy(r, arms)) for typ, arms in types.items()}
        print(f'Rank {r}, certified thousandths', values)
        assert min(values.values()) >= floors[min(8, r)]
    # Minimum sum over k nonsingletons of total rank s by min-plus convolution.
    # The other 4-k components are singletons. The zero for k=3 discards one.
    costs = {0: 0}
    for k, singleton_floor in enumerate([424, 267, 0, 0], 1):
        costs = {s: min(costs[s-r]+floors[min(8, r)] for r in range(2, s+1) if s-r in costs)
                 for s in range(2*k, 13)}
        for n in (11, 12):
            bound = costs[n-4+k]+singleton_floor
            print(f'Flag n={n}, four components, {k} nonsingletons: >= {bound}/1000')
            assert bound >= 1000


def axial_regression():
    """Synthetic local data. This chamber has an ideal escape direction."""
    r = 9
    x = [Q(v, 100) for v in (45, 40, 34, 9, 3, -3, -9, -34, -40, -45)]
    t = [None, Q(3, 4), Q(8, 9)] + [Q('.98')]*5 + [Q(8, 9), Q(3, 4)]
    assert sum(x) == 0 and sum(a*a for a in x) == Q('.9742')
    assert all(a > b for a, b in zip(x, x[1:]))

    def k2(i, j):
        i, j = sorted((i, j))
        return Q(i*(10-j), j*(10-i))

    heights = {}
    indices = range(1, r+1)
    for i in indices:
        d = Q(i*(10-i), 10)
        assert 2*d*(1-t[i]**2) < 1  # dotted to its own old normal
        z = sum(x[:i])
        assert z > 0
        h2 = z**2/d
        assert h2 < t[i]**2 < T(h2)
        heights[i] = lo(h2)
        assert hi(k2(i, 4))+hi(k2(i, 5)) < t[i]*lo(2+2*lo(k2(4, 5)))
    for i, j in combinations(indices, 2):
        if (i, j) in ((1, 2), (8, 9)):
            assert (t[i]*t[j])**2 == k2(i, j)
            a, b = Q(17, 60), Q(7, 10)
            if i == 8:
                a, b = b, a
            assert a+b*t[i]*t[j] == t[i] and b+a*t[i]*t[j] == t[j]
            radius = a*t[i]+b*t[j]
            assert radius == Q(601, 720)
            assert a*heights[i]+b*heights[j] > 1-lo(1-radius)
        else:
            assert t[i]*t[j]-hi(k2(i, j)) > hi((1-t[i]**2)*(1-t[j]**2))
    a, b = Q('.35'), Q('.70')
    assert a*Q('.895')+b*Q('.981') <= 1
    assert a+b*hi(k2(2, 3)) < Q('.885') <= t[2] <= Q('.895')
    assert b+a*hi(k2(2, 3)) < Q('.968') <= t[3] <= Q('.981')
    y2lo = a*a+b*b+2*a*b*lo(k2(2, 3))
    y2hi = a*a+b*b+2*a*b*hi(k2(2, 3))
    cross = sum(v*w*hi(k2(i, 10-j)) for i, v in [(2, a), (3, b)]
                for j, w in [(2, a), (3, b)])
    assert 1-Q('.12')**2 < y2lo <= y2hi < 1
    assert 2*(y2hi+cross) < Q('2.8') < Q('1.76')**2
    print('A9 local example passes axial tests and fails the simultaneous interval test')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checking is required')
    scalar_checks()
    rank_five_checks()
    flag_checks()
    axial_regression()
