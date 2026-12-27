"""Turn bounds that retain the difference between the two side distances."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_model as am, compact_angular_sizes as sizes
from .compact_all_vertices import bracket
from .compact_angular_model import cert, down, join, root, up

DESCRIPTION = "research/global_formulation/compact_angular_unequal.md"
RADII = (Q(17, 16), Q(5, 4), Q(2))


@lru_cache(None)
def gap(k, r):
    """Lower tangent A*w - B*z to D - z*cot²(Δ/2)."""
    assert 0 < k < 1 and r > 1
    A = k/(1-k*k)*(1-(1+k)**2/(r*(r+k)**2))
    B = k*(r-1)**2*(2*r+1+k)/((1+k)*r*(r+k)**2)
    assert A > 0 and B > 0
    return A, B


@lru_cache(None)
def boundary(k, t):
    """Lower intercept and upper magnitude of the slope on the p=0 branch."""
    v = 1+t-k*k
    lo, hi = k/root(v, True), k/root(v)
    a0 = Q(1, 4)+(cert.atan(lo)[0]+t*lo/(2*(1+t)))/(2*cert.PI1)
    return a0, hi/(4*(1+t)*cert.PI0)


@lru_cache(None)
def angle(k, p):
    """Lower plane in z,b,c. The two boundary branches suffice."""
    assert 0 < k < 1 and p > 0
    u = (1+k)/(1-k+2*p)
    lo, hi = root(u), root(u, True)
    a = (cert.atan(lo)[0]+p*lo/(2*(1+p)))/cert.PI1
    P = hi/(2*(1+p)*cert.PI0)
    if a <= Q(1, 4):
        T = Q()
    else:
        # Match the intercepts. Every trial gives a valid plane.
        low, high = Q(), Q(1)
        while high < 2**24 and boundary(k, high)[0] > a:
            high *= 2
        for _ in range(12):
            mid = (low+high)/2
            if boundary(k, mid)[0] > a:
                low = mid
            else:
                high = mid
        a0, T = boundary(k, low)
        a = min(a, a0)
    diff = max(Q(), P-2*T)
    return down(a), down(diff*k/2-T), down(-diff*(1-k*k)/(2*k))


def angles(k):
    for p in (Q(1, 16), k, k+Q(1, 2)):
        yield angle(k, p)


def clean(d):
    return {name: a for name, a in d.items() if a}


def corners(n):
    for count, types in am.scope(n, False).items():
        for D in types:
            for i, j in combinations(range(D[1]), 2):
                key, l, h = sizes.category(count, D, i, j)
                assert 0 < l <= h <= 1
                yield count, D, i, j, key, l, h


def component_rows(n):
    for count, D, i, j, _, l, h in corners(n):
        tag = join("in", count, D, i, j)
        m = join("copies", count, D)
        x, y = (join("axis", count, D, t) for t in (i, j))
        z = "projection_"+tag
        d = "direction_"+tag
        q = "half_angle_"+tag
        for index, (a, b, c) in enumerate(angles(l)):
            # The two side measurements are 2(m-z)-x-y and x+y-m+z.
            yield "ge", join("unequal_angle", tag, index), clean({
                q: 1, z: -a+2*b-c, m: -2*b+c, x: b-c, y: b-c})
        if h < 1:
            for index, r in enumerate(RADII[:2]):
                A, B = gap(l, r)
                a, b = am.tangent(root((r+l)/(r-l)))
                yield "ge", join("unequal_cot", tag, index), clean({
                    q: 1, z: -down(a-b*B), m: -down(b*A*(1-h)), d: up(b*(1+A*(1+h)))})


def categories(n):
    """Reconstruct the complete size keys, including the orthogonal pairs."""
    lower = {}
    tags = defaultdict(set)
    for count, D, i, j, key, l, h in corners(n):
        lower[key] = min(lower.get(key, l), l)
        tags[key].add(("in", count, D, i, j))
    for c, types in am.scope(n, False).items():
        for D in types:
            for U in types:
                if am.types_together(n, c, D, U):
                    for a in am.freq(D):
                        for b in am.freq(U):
                            key = sizes.outside(c, a, b)
                            lower[key] = Q()
                            tags[key].add(("out", c, min(a, b), max(a, b)))
    return lower, tags


def reverse_targets(n):
    """Original scalar blocks that vanish on the actual angular observations."""
    assert n in (8, 9, 10)
    return ("walk_angular", "walk_long", *(join("size_cost", count, size)
            for count in range(1, n-1) for size in (3, 4)))


def size_rows(n):
    lower, tags = categories(n)
    limits = {3: Q(1, 3), 4: Q(1), 5: down(1+2/root(5, True))}
    for key in sorted(lower):
        turns = {join("size_angle", size, *key): -1 for size in limits}
        widths = {join("size_width", size, *key): -1 for size in limits}
        for tag in sorted(tags[key]):
            turns[join("half_angle", *tag)] = 1
            if tag[0] == "in":
                widths[join("direction", *tag)] = 1
            else:
                widths[join("projection", *tag)] = 1
                widths[join("dot", *tag)] = 1 if tag[-1] == tag[-2] else 2
        yield "eq", join("unequal_angle_balance", *key), turns
        yield "eq", join("unequal_width_balance", *key), widths
    for size, limit in limits.items():
        sums = defaultdict(dict)
        for key, l in sorted(lower.items()):
            tag = join(size, *key)
            z, b, c, q = ("size_"+v+"_"+tag for v in ("z", "b", "c", "angle"))
            if l:
                for index, (a, s, t) in enumerate(angles(l)):
                    yield "ge", join("unequal_size", tag, index), clean({
                        q: 1, z: -a, b: -s, c: -t})
            for index, r in enumerate(RADII):
                row = sums[key[0], index]
                if not l:
                    row.update({z: 1-limit, b: 1})
                    continue
                A, B = gap(l, r)
                # An upper estimate of z*cot², never an upper estimate of D.
                row.update({z: up((1-l)/(1+l)+B-limit),
                            b: up(-A*(1-l)),
                            c: up((1-l)/(l*(1+l))+A*(1-l)**2/l)})
        for (count, index), row in sorted(sums.items()):
            yield "ge", join("unequal_total", size, count, index), clean(row)


def rows(n):
    assert n in (8, 9, 10)
    yield from component_rows(n)
    yield from size_rows(n)


def turn_interval(kk, product, b):
    """Enclose Δ/(2π) from k², p² and the sum of squared side heights."""
    l, h = bracket(kk, True)
    p, P = bracket(product, True)
    v, V = bracket(b)
    left = root(1-h*h+v+2*l*p)
    right = root(1-l*l+V+2*h*P, True)
    assert 0 < left <= right
    a = cert.atan(cert.floor((l-P)/(right if l >= P else left)))[0]
    A = cert.atan(cert.ceil((h-p)/(left if h >= p else right)))[1]
    lower = Q(1, 4)+a/(2*(cert.PI1 if a >= 0 else cert.PI0))
    upper = Q(1, 4)+A/(2*(cert.PI0 if A >= 0 else cert.PI1))
    assert 0 <= lower <= upper <= Q(1, 2)
    return lower, upper, l, h


def control(fixture):
    """Use lower angle and direction endpoints, testing a stronger inequality."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    centre = next(iter(actual.values()))[1]
    f = [-dot(centre, w) for w in walls]
    point = defaultdict(lambda: F(0))
    polygons = defaultdict(list)
    allowed = sorted({T for types in am.scope(8, False).values() for T in types})
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        H2 = dot(centre, p)*dot(centre, p)/norm
        groups = am.match_components(I, G, allowed)
        c = len(groups)
        indices = {}
        for a, (T, L) in enumerate(groups):
            J = range(len(L))
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            u = [sum((C[i][j]*f[t] for j, t in enumerate(L)), F(0)) for i in J]
            point[join("copies", c, T)] += H2
            for i, node in enumerate(L):
                x = u[i]*u[i]/(2*C[i][i])
                indices[node] = (a, T, i, x, C, u)
                point[join("axis", c, T, i)] += x
        for s, t in combinations(I, 2):
            a, T, i, x, C, u = indices[s]
            d, U, j, y, _, _ = indices[t]
            if a == d:
                i, j = sorted((i, j))
                r = C[i][j]/(C[i][i]*C[j][j])
                kk = r*C[i][j]
                z = H2-(x+y-r*u[i]*u[j])/(1-kk)
                key, lo, hi = sizes.category(c, T, i, j)
                assert (kk-lo*lo).sign() >= 0 and (hi*hi-kk).sign() >= 0
            else:
                kk, z = F(0), H2-x-y
                first, second = sorted((am.degrees(T)[i], am.degrees(U)[j]))
                key = sizes.outside(c, first, second)
            assert z.sign() > 0
            _, b, w = sizes.amounts(H2, z, x+y)
            assert b.sign() >= 0 and w.sign() >= 0
            product = (H2-x-z)*(H2-y-z)/(z*z)
            low, high, l, h = turn_interval(kk, product, b/z)
            if a == d:
                tag = join("in", c, T, i, j)
                assert 0 < l <= h < 1
                width = (z+w/h)*((1-h)/(1+h))
                upper = (z+w/l)*((1-l)/(1+l))
                point["direction_"+tag] += width
            else:
                tag = join("out", c, first, second)
                L, U = bracket(x*y, True)
                width, upper = z+2*L, z+2*U
                point["dot_"+tag] += F(L*(2 if first == second else 1))
            assert width.sign() >= 0 and (upper-width).sign() >= 0
            point["projection_"+tag] += z
            point["half_angle_"+tag] += z*low
            polygons[frozenset(I)-{s, t}].append((key, z, b, w, tag, width, low, high))
    counts = Counter()
    exact = defaultdict(lambda: F(0))
    check = {name: F(0) for name in reverse_targets(8)}
    for corners_of_face in polygons.values():
        size = min(len(corners_of_face), 5)
        counts[size] += 1
        assert sum(q[-2] for q in corners_of_face) <= 1 <= sum(q[-1] for q in corners_of_face)
        missing = 1-sum(q[-2] for q in corners_of_face)
        face = corners_of_face[0][1]
        check["walk_angular"] += face
        if size == 5:
            check["walk_long"] += face
        for key, z, b, w, tag, width, low, high in corners_of_face:
            assert z == face and key[0] == corners_of_face[0][0][0]
            for name, value in (("z", z), ("b", b), ("c", w), ("angle", z*low), ("width", width)):
                point[join("size_"+name, size, *key)] += value
            # Pick a common rational turn in the interval so the polygon sum is one.
            share = min(high-low, missing)
            missing -= share
            q = z*(low+share)
            exact["half_angle_"+tag] += q
            exact[join("size_angle", size, *key)] += q
            check["walk_angular"] -= q
            if size == 5:
                check["walk_long"] -= q
            else:
                check[join("size_cost", key[0], size)] += z-size*q
        assert missing == 0
    assert all(not v.sign() for v in check.values())
    assert counts == {3: 132, 4: 168, 5: 16}
    tests = active = equalities = 0
    for kind, label, row in rows(8):
        value = am.element_value(row, point, F)
        if kind == "eq":
            assert not value.sign(), (label, value.encoded())
            if label.startswith("unequal_angle_balance_"):
                assert not am.element_value(row, exact, F).sign()
            equalities += 1
        else:
            assert kind == "ge" and value.sign() >= 0, (label, value.encoded())
        active += any(point[name].sign() for name in row)
        tests += 1
    assert active > 0
    return dict(rows=tests, equalities=equalities, active_rows=active, reverse_targets=len(check), polygons=len(polygons),
                corners=sum(map(len, polygons.values())))
