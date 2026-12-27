"""Exact elimination of the auxiliary component and variance inequalities."""
from fractions import Fraction as Q
from functools import cache
from math import isqrt

M = 10**9
C = Q(3657, 1000)


def radical(value):
    scale = 10**14
    floor = isqrt(int(value*scale**2))
    assert floor**2 <= value*scale**2 < (floor+1)**2
    return Q(floor, scale), Q(floor+1, scale)


# Squared J(1/2), alpha, gamma of the finite note.
THRESHOLDS = (7-4*radical(3)[1], Q(3, 2)-radical(2)[1], 5-2*radical(6)[1])
ALLOWANCE = 2*M*(5-2*radical(6)[0]-THRESHOLDS[1])


@cache
def factor_lower(name):
    r = int(name[1:])
    factor = Q(1)
    if name[0] in 'ABD':
        # Sum of prefix increments, or the pair of farthest directions.
        prefix = sum((radical(i)[0]-radical(i-1)[1])**2 for i in range(1, r+1))
        cosine = Q(1, r) if name[0] == 'A' else radical(Q(1, r))[1]
        factor = max(factor, prefix, 2/(1+cosine))
        if name[0] == 'A':
            # The centered prefix increments are antisymmetric.
            n = r+1
            h = [radical(Q(i*(n-i), n)) for i in range(n//2+1)]
            factor = max(factor, 2*sum(max(0, b[0]-a[1])**2 for a,b in zip(h,h[1:])))
    return factor


@cache
def directions(name):
    return tuple(int(factor_lower(name)*q*M) for q in THRESHOLDS)


def knapsack(items, budget):
    """Maximize total loss with loss_i <= cap_i and sum(loss_i/rate_i) <= budget."""
    left, loss, price = budget, Q(0), Q(0)
    for rate, cap in sorted(items, reverse=True):
        assert rate > 0 and cap >= 0
        take = min(cap, rate*left)
        loss += take
        left -= take/rate
        if not left:
            price = rate
            break
    assert loss == price*budget + sum(cap*max(0,1-price/rate) for rate,cap in items)
    return loss


def path(rows):
    """Shortest path with two single-use resources. Costs: default, slot A, slot B."""
    # State is the mask of slots still available. Compute dual potentials from the sink.
    dist = [0]*4
    for normal, a, b in reversed(rows):
        x, y, z, t = dist
        dist = [normal+x, min(normal+y, a+x), min(normal+z, b+x),
                min(normal+t, a+z, b+y)]
    return dist[-1]


def estimates(types, prices):
    """Minimum forced energy, in billionths, for simultaneous prices on a branch."""
    assert len(types) == len(prices) and sum(t.islower() for t in types) <= 1
    known = any(t.islower() for t in types)
    singles = sum(t.upper() == 'A1' for t in types)
    rows = []
    items = []
    for t, price in zip(types, prices):
        if t.islower() or t == 'E8':
            # Reserve the exceptional component. Special E8 prices are group
            # totals, so never strengthen an individual copy.
            rows.append((price,)*3)
            continue
        j, alpha, gamma = (max(price, value) for value in directions(t))
        # With an explicit exception, the two discounts are J and alpha.
        # Otherwise allow a hidden exception AND one J discount.
        # A low finite cut requires a different singleton. With none
        # available only the possible hidden exception can reduce the floor.
        if known and 'a1' not in types:
            # A short finite cut must meet the exceptional component.
            rows.append((gamma,)*3)
        elif singles == int(t == 'A1'):
            rows.append((gamma,)*3 if known else (alpha, alpha, price))
        else:
            rows.append((gamma, j, alpha) if known else (alpha, j, price))
            if known and gamma > j:
                items.append((factor_lower(t),gamma-j))
    discrete = path(rows)
    if not items:
        return discrete, discrete
    # The second relaxation keeps the *sum* of the direction losses.
    continuous = sum(row[0] for row in rows) - knapsack(items,ALLOWANCE)
    return discrete, max(discrete,int(continuous))


def energy(types, prices):
    return estimates(types, prices)[1]


def variance_cap(p, e):
    """Upper bound on total unscaled variance plus height squared."""
    cap = 3 + (C-3)*max(0, 1-p)
    if e == 1:
        return min(cap, (9*C+8)/15+Q(1, 2))
    if e >= 2:
        return min(cap, Q(7, 4))
    return cap


def check_eight():
    """Check the contact table and rational comparisons in the two cusp tests."""
    mark = [6,3,4,2,5,4,3,2,1]
    parent = [None,0,0,2,0,4,5,6,7]

    def edges(i):
        path = set()
        while i:
            path.add(i)
            i = parent[i]
        return path

    def distance(i,j):
        return sum((Q(2,mark[k]*mark[parent[k]]) for k in edges(i)^edges(j)), Q(0))

    def loss(i, j):
        return Q(mark[i]**2,4)*distance(i,j)

    assert [distance(i,8) for i in (0,2,4,5,6)] == [Q(5,3),Q(7,4),Q(8,5),Q(3,2),Q(4,3)]
    assert [distance(0,i) for i in (1,3,4,6,7)] == [Q(1,9),Q(1,3),Q(1,15),Q(1,3),Q(2,3)]
    assert distance(3,7) == 1
    assert [loss(i,0) for i in range(9)] == list(map(Q,'0 1/4 1/3 1/3 5/12 2/3 3/4 2/3 5/12'.split()))
    assert [loss(i,4) for i in range(9)] == list(map(Q,'3/5 2/5 3/5 2/5 0 2/5 3/5 3/5 2/5'.split()))
    assert loss(1,5)+loss(1,2)-1 == Q(1,16)  # unit R, a=3R/2
    assert loss(3,0)+loss(1,5)-1 == -Q(1,24)
    assert loss(3,0)+loss(3,6) == 1
    assert loss(1,4)+loss(1,5)-1 == Q(1,40)
    assert loss(1,2)+loss(3,5)-1 == -Q(1,16)
    w = Q(3,4)
    assert w-(C-w)/4 == Q('0.02325')
    assert w+Q(4,25)*Q(5,3)-Q(4,21)*(C-w) > Q('.462')
    assert 4*Q('.462')*Q('.256') > Q(4,9)
    assert 4*Q('.462')*(Q('.256')+Q(1,30)) > Q(16,30)
    x = Q(43,40)
    upper = 4*x*radical(Q(1,30))[1]-x*x/30
    assert upper < min(w,Q('.02325')+Q('.64')*x*x)
    assert 2*(Q(25,240)-Q('.19')**2)/Q('.19') < w


def regression():
    from itertools import product
    check_eight()
    assert 11*THRESHOLDS[1]+THRESHOLDS[0] > 1
    assert 9*THRESHOLDS[2]+2*THRESHOLDS[0] > 1
    # Compare Bellman elimination with independent primal assignments.
    options = [(5, 1, 2), (8, 8, 8), (9, 7, 7), (6, 5, 6)]
    tests = 0
    for length in range(1, 6):
        for rows in product(options, repeat=length):
            vals = [sum(row[1 if i == a else 2 if i == b else 0]
                        for i, row in enumerate(rows))
                    for a,b in product(range(-1, length), repeat=2) if a != b or a == -1]
            assert path(rows) == min(vals)
            tests += 1
    plain, joint = estimates(('a1','A1','A1','A1'), (0,)*4)
    assert plain == sum(directions('A1')) < joint
    assert joint <= directions('A1')[2]+2*directions('A1')[1]+2
    assert knapsack([(Q(2),1),(Q(1),2)],Q(1)) == Q(3,2)
    assert knapsack([(Q(2),1),(Q(1),2)],Q(5)) == 3
    assert energy(('A1',)*3, (0,)*3) == sum(directions('A1')[:2])
    assert energy(('a1','E8','E8'), (0,281250000,281250000)) == 562500000
    assert energy(('a2','A2'), (0,0)) == directions('A2')[2]
    assert energy(('a2','A1','A1'), (0,0,0)) == 2*directions('A1')[2]
    assert directions('A3')[2] > int(Q(3,2)*THRESHOLDS[2]*M)
    assert energy(('A2','A2'), (0,0)) == directions('A2')[1]
    assert variance_cap(Q(1), 2) == Q(7, 4)
    return tests


def tangent_cut(weights, linear, gram):
    """Exact dual of the lifted norm LP, in coordinates X_i=x dot v_i.

    Rows s+t-2X_i <= -linear[i] and 2 p.X-t <= p.G.p
    cancel with multipliers (p,1). Return minus the resulting upper
    bound on s. This operation does not assume a strict numerical gap.
    """
    total = sum(weights)
    assert total > 0 and min(weights) >= 0
    p = [Q(w,total) for w in weights]
    assert sum(p) == 1 and len(p) == len(linear) == len(gram)
    assert all(len(row) == len(p) for row in gram)
    norm = sum(a*b*gram[i][j] for i,a in enumerate(p) for j,b in enumerate(p))
    bound = sum(a*v for a,v in zip(p,linear)) - norm
    assert bound >= 0
    return bound


def fork_cut(record):
    """Reconstruct each single-affine-B comparison from its elementary terms."""
    rank = int(record['row'][1:])
    assert record['row'][0] == 'B'

    def distance(i,j):
        assert 0 <= i <= rank and 0 <= j <= rank
        # The two leaves are unit resistances from 2, stem steps have length 1/2.
        if i == j:
            return Q(0)
        if max(i,j) < 2:
            return Q(2)
        return Q(max(i,j),2) if min(i,j) < 2 else Q(abs(i-j),2)

    mass = [Q(0)]*(rank+1)
    cap = Q(0)
    for w,i,b in record['terms']:
        assert w >= 0
        if isinstance(b,list):
            j, = b
            d = distance(i,j)
            mass[j] += w/(1+d)
            mass[i] += w*d/(1+d)
            cap += w*(3+d)/(1+d)
        else:
            mass[i] += w
            cap += w*Q(b)
    nodes = [i for i,x in enumerate(mass) if x]
    weights = [mass[i] for i in nodes]
    gram = [[(distance(0,i)+distance(0,j)-distance(i,j))/2 for j in nodes] for i in nodes]
    # The weighted cap is known as a whole, even for a two-position term.
    linear = [distance(0,i)-cap/sum(weights) for i in nodes]
    result = tangent_cut(weights,linear,gram)
    assert result == Q(record['margin']) > 0
    return result
