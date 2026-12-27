"""Compare the product of adjacent edge coshes to the actual corner widths."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_model as am, compact_angular_sizes as sizes
from . import compact_angular_unequal as unequal
from .compact_all_vertices import bracket
from .compact_angular_model import down, join, root, up

DESCRIPTION = "research/global_formulation/compact_angular_coshes.md"


def intervals(n):
    """Same keys as the polygon-size table, with both cosine endpoints."""
    lower, _ = unequal.categories(n)
    upper = defaultdict(Q)
    for _, _, _, _, key, _, h in unequal.corners(n):
        upper[key] = max(upper[key], h)
    for key, l in sorted(lower.items()):
        if key[1] > 2:
            l = max(l, Q(1, 2))
        assert 0 <= l <= upper[key] <= 1 and l < 1
        yield key, l, upper[key]


def quad(k, d):
    return (1+max(Q(), d-k))/(1-k)


def bonus(size, l):
    """Summed neighbor terms per unit of the common squared polygon height."""
    if size == 4:
        return down(12*l/5)
    assert size == 5
    f = root(1+(1+l)/(1-l*l/4))
    return max(Q(), down(4*(f-root(2, True))))


def comparison(size, key, l, h, width, grouped):
    """2m+y minus the lower comparison, for one size and one cosine key."""
    tag = join(size, *key)
    z, b, c, D = (join("size", name, tag) for name in ("z", "b", "c", "width"))
    R = {z: 2, b: 2, c: 2, join("face_return", tag): 1}
    if size == 5:
        factor = 2/(1-l)
    elif grouped:
        factor = 1/(1-l)
    else:
        factor = quad(l, Q(1, 8))
        if key[1] == 2:
            # The stronger quadrilateral bound is available on this share of z.
            extra = root(quad(l, Q(1, 2)))-root(factor, True)
            if extra > 0:
                R[join("face_bonded", tag)] = -down(2*extra)
    low, high = root(factor), root(factor, True)
    if width:
        # B has a negative coefficient of b. Bound its magnitude from above.
        R[z] -= down(low*(1+l*l))
        R[D] = -down(low*(1+l)**2)
        R[b] += up(high*h)
    else:
        R[z] -= down(2*low)
    if grouped:
        R[z] -= bonus(size, l)
    return {name: coeff for name, coeff in R.items() if coeff}


def rows(n):
    """Local rows per key and polygon sums per number of retaining components."""
    assert n in (8, 9, 10)
    totals = defaultdict(dict)
    for key, l, h in intervals(n):
        for size in (4, 5):
            for width in (False, True):
                name = "width" if width else "base"
                row = comparison(size, key, l, h, width, False)
                yield "ge", join("coshes_local", size, name, *key), row
                part = comparison(size, key, l, h, width, True)
                totals[size, name, key[0]].update(part)
    for tag, row in sorted(totals.items()):
        yield "ge", join("coshes_total", *tag), row


def control(fixture):
    """Evaluate every generated row with an upper enclosure of each actual D."""
    F, _, dot, walls, G, V, rays, norms, actual = fixture.example()
    z0 = next(iter(actual.values()))[1]
    heights = [-dot(z0, wall) for wall in walls]
    m = [dot(z0, p)*dot(z0, p)/s for p, s in zip(rays, norms, strict=True)]
    types = sorted({T for pool in am.scope(8, False).values() for T in pool})
    edges = defaultdict(list)
    for v, I in enumerate(V):
        for i in I:
            edges[frozenset(I)-{i}].append(v)
    polygons = defaultdict(list)
    for v, I in enumerate(V):
        components = am.match_components(I, G, types)
        count = len(components)
        axes = {}
        for a, (T, L) in enumerate(components):
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            indices = range(len(L))
            q = [sum((C[i][j]*heights[s] for j, s in enumerate(L)), F(0)) for i in indices]
            for i, s in enumerate(L):
                w, = set(edges[frozenset(I)-{s}])-{v}
                x = q[i]*q[i]/(2*C[i][i])
                y = m[w]-(m[v]-x)
                assert x.sign() >= 0 and y.sign() >= 0
                axes[s] = a, T, i, C, q, x, y
        for s, t in combinations(I, 2):
            a, T, i, C, q, x, y1 = axes[s]
            d, U, j, _, _, w, y2 = axes[t]
            if a == d:
                r = C[i][j]/(C[i][i]*C[j][j])
                kk = r*C[i][j]
                z = m[v]-(x+w-r*q[i]*q[j])/(1-kk)
                key = sizes.category(count, T, i, j)[0]
            else:
                kk, z = F(0), m[v]-x-w
                key = sizes.outside(count, am.degrees(T)[i], am.degrees(U)[j])
            _, b, c = sizes.amounts(m[v], z, x+w)
            assert z.sign() > 0 and b.sign() >= 0 and c.sign() >= 0
            if kk.sign():
                l, _ = bracket(kk, True)
                assert 0 < l < 1
                D = (z+c/l)*((1-l)/(1+l))
            else:
                D = z+2*bracket(x*w, True)[1]
            polygons[frozenset(I)-{s, t}].append((key, kk, z, b, c, D, y1+y2))

    point = defaultdict(lambda: F(0))
    bounds = {key: (l, h) for key, l, h in intervals(8)}
    counts = Counter()
    for corners in polygons.values():
        size = min(len(corners), 5)
        counts[size] += 1
        if size == 3:
            continue
        bonded = any(key[1] > 2 for key, *_ in corners)
        if size == 4:
            d = Q(1, 2) if bonded else Q(1, 8)
            assert any((kk-d*d).sign() >= 0 for _, kk, *_ in corners)
        for key, kk, z, b, c, D, y in corners:
            assert key[0] == corners[0][0][0] and z == corners[0][2]
            l, h = bounds[key]
            assert (kk-l*l).sign() >= 0 and (h*h-kk).sign() >= 0
            for name, value in (("size_z", z), ("size_b", b), ("size_c", c),
                                ("size_width", D), ("face_return", y)):
                point[join(name, size, *key)] += value
            if size == 4 and bonded and key[1] == 2:
                point[join("face_bonded", size, *key)] += z
    assert counts == {3: 132, 4: 168, 5: 16}
    tests = active = 0
    for kind, label, row in rows(8):
        value = am.element_value(row, point, F)
        assert kind == "ge" and row and value.sign() >= 0, (label, value.encoded())
        tests += 1
        active += any(point[name].sign() for name in row)
    assert active
    return dict(rows=tests, active_rows=active, polygons_by_size=dict(counts),
                corners=sum(map(len, polygons.values())))
