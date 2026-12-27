"""Find a certificate on the full set of positions in each ideal box.

Only comparison data and geometric case labels enter the construction.
A weighted average from a fork is one indivisible comparison.
"""
from fractions import Fraction as Q
from itertools import combinations, product

from . import section_ideal as source
from .section_projection import projection


def cap_matrix(sites, cap, distance):
    """Use the first site as origin. Polarize the contracted distances."""
    base = sites[0]
    r = [distance(base, s) for s in sites]
    return (Q(0), [(u - cap[s])/2 for u, s in zip(r, sites)],
            [[(u+v-distance(i, j))/2 for v, j in zip(r, sites)]
             for u, i in zip(r, sites)])


def discover(cap, distance):
    """Enlarge the working set at the most violated squared-distance bound."""
    first = min(cap, key=cap.get)
    active, w = (first,), [Q(1)]
    if cap[first] <= 0:
        return active
    previous = cap[first]
    seen = set()
    while True:
        def residual(i, sites=active, weights=w):
            return cap[i]-sum(v*distance(i,j) for v,j in zip(weights,sites))
        add = min(cap, key=residual)
        assert add not in active and residual(add) < residual(active[0])
        pool = active + (add,)
        assert pool not in seen
        seen.add(pool)
        # The minimum on the enlarged simplex uses the new position.
        # Test the full set first, then its faces. Early success only needs
        # a valid bound, never global optimality of a set of positions.
        for sites in (s + (add,) for k in range(len(active), -1, -1)
                      for s in combinations(active, k)):
            result = projection(*cap_matrix(sites, cap, distance), True)
            if not result:
                continue
            value, prob = result
            if value <= 0:
                return sites
            floor = residual(add, sites, prob)
            if min(residual(i, sites, prob) for i in pool) >= floor:
                assert value < previous
                previous = value
                active = tuple(i for i, v in zip(sites, prob) if v)
                w = [v for v in prob if v]
                break
        else:
            raise ArithmeticError('no supporting face')


def full_boxes(work):
    path = work/'second'/'ideal'
    helper = source._helpers(path)
    for label, record in source._records(path, 'fork'):
        if 'terms' not in record:
            continue
        # Discard the first field of each term (the prior coefficient).
        row = source._fork(label, record, helper)
        G, b = row['G'], row['b']
        cap = {i: G[i][i]-2*x for i, x in enumerate(b)}
        def distance(i,j):
            return G[i][i]+G[j][j]-2*G[i][j]
        yield label, row['n'], cap, distance
    readers = [('supports',source._support), ('four',source._four),
               ('moves',source._moves), ('single_end',source._single_end),
               ('corner',source._corner)]
    for stem, reader in readers:
        for label, record in source._records(path, stem):
            # Keep the routing flag only. No selected sites, multipliers or
            # margins are available to the geometric constructor.
            if not record.pop('proof',None):
                continue
            n,t,a,base,limits,s,b = reader(record,helper)
            cap = {(i,j): Q(limits[i][j])-base
                   for i,j in product(t.ix, s.ix if s else (0,))}
            def distance(i,j):
                return a*t.d[i[0]][j[0]]+(b*s.d[i[1]][j[1]] if s else Q(0))
            yield label, n, cap, distance
