"""Disjoint polygon sectors charged to the squared height above its minimum."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import sys

from . import compact_angular_flux_control as bulk
from . import compact_angular_normal_tubes as tubes
from . import compact_angular_polygon_flux as polygon
from .compact_angular_signs import combine, join

wf, am = polygon.wf, polygon.am
cert = am.cert
DESCRIPTION = "research/global_formulation/compact_angular_sector_variance.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    polygon.DESCRIPTION, *polygon.SUPPLEMENTS, tubes.DESCRIPTION, *tubes.SUPPLEMENTS,
    "research/global_formulation/compact_angular_kites.md",
    "research/global_formulation/compact_angular_flux_balance.md",
    "research/global_formulation/compact_angular_flux_control.py",
    "research/global_formulation/compact_angular_polygon_flux.py",
    "research/global_formulation/compact_angular_normal_tubes.py",
    "research/global_formulation/compact_all_vertices.py")))
CONTACTS = (None, Q(1, 4), Q(1, 3), Q(1, 2), Q(2, 3), Q(3, 4), Q(1))
GRID = 10**10
INV = cert.ceil(1/(2*cert.PI0), GRID)


def angle(k):
    """Lower bound on arccos k."""
    return 2*cert.atan(cert.root((1-k)/(1+k)))[0]


@lru_cache(None)
def discount(l):
    """Price on the corner flux, valid even when the upper cosine is one."""
    if not l:
        return Q()
    s, S = cert.root(1-l*l), cert.root(1-l*l, True)
    kite = s*(1+s)/(8*(1+2*S))*(1+(3*s+5*s*s)/40)
    a = angle(l)/S*(1-S)/(1+2*S)*(1+s/4+5*s*s/12+kite)
    assert 0 < a < 1
    return cert.floor(a, GRID)


@lru_cache(None)
def parameters(l, h, radius):
    """Lower bounds on the sector integrals in units of H_p^2 and H_p^2-W."""
    assert 0 < l <= h < 1 and radius > 1
    theta = angle(h)
    L = min(Q(1), cert.root(2*(1-l), True)/theta)
    A = radius-1
    B = (radius-1)**2*(radius+2)/3
    D = (radius**2-1)*cert.root(radius**2-1, True)/3
    a = theta/(2*cert.PI1)
    out = [(a*A, -a*A)]
    for t in CONTACTS:
        if t is None:
            x = B-(D*L)**2/(A+B*L*L)
            assert x > 0
            out.append((a*x, Q()))
        else:
            out.append((a*(B-D*L*t), a*(A+B*L*L-D*L/t)))
    return tuple(out)


def measurements(key, size, l, beta):
    """Upper bounds on WV, on -WV, and on the corner flux divided by 2 pi."""
    tag = join(size, *key)
    z, turn = join("size_z", tag), join("size_angle", tag)
    lo, hi = beta
    if l:
        cost = cert.ceil(INV*cert.root(1-l*l, True)/l, GRID)
        flux = {join("size_c", tag): cost}
    else:
        flux = {join("size_width", tag): INV, z: -INV}
    return {z: hi, turn: -1}, {z: -lo, turn: 1}, flux


def general(n, keys, beta):
    """Every quadrilateral and every longer polygon, with all labels allowed."""
    for size in (4, 5):
        for r in range(1, n-1):
            minus, paid = Counter(), Counter()
            slopes = [Counter() for _ in CONTACTS]
            for key, (l, h) in keys.items():
                if key[0] != r:
                    continue
                tag = join(size, *key)
                z = join("size_z", tag)
                _, w, flux = measurements(key, size, l, beta[key])
                minus.update(w)
                a = discount(l)
                for k, x in flux.items():
                    paid[k] += (1-a)*x
                if not l or h == 1:
                    continue
                radius = 1/cert.root(1-l*l, True)
                # On a finite bin replace the full kite discount by a
                # circular tangent plus the area outside the circle.
                shell = angle(h)*cert.root(1-h*h)*l*l/(160*cert.PI1*(1+l)**2)
                for row, (x, y) in zip(slopes, parameters(l, h, radius)[1:], strict=True):
                    for k, t in flux.items():
                        row[k] += a*t
                    row[z] -= cert.floor(3*x, GRID)
                    for field in ("b", "c"):
                        row[join("size_"+field, tag)] -= cert.floor(3*(x+y)+shell, GRID)
            if not minus:
                continue
            common = combine((2, minus), (1, paid))
            yield "ge", join("sector_discount", size, r), common
            for i, row in enumerate(slopes):
                if row:
                    yield "ge", join("sector_variance", size, r, i), combine((1, common), (1, row))


@lru_cache(None)
def loss(T, i, j):
    """Entrywise bounds on the difference between full and surviving energies."""
    C, U = cert.Cpair(T)
    P, V = polygon.walks.principal(T, tuple(x for x in range(T[1]) if x not in (i, j)))
    return {(a, b): (max(Q(), C[a][b]-V[a][b]), U[a][b]-P[a][b])
            for a in range(T[1]) for b in range(a, T[1])}


def exceptional(n, keys, beta):
    """All polygons, including triangles, with the exceptional radii."""
    charges = defaultdict(lambda: [Counter() for _ in range(1+len(CONTACTS))])
    for c, types in am.scope(n, False).items():
        for T in tubes.ANCHORS:
            if T not in types:
                continue
            radius = cert.root(2) if T == tubes.E8 else (1+cert.root(5))/2
            for i, j in combinations(range(T[1]), 2):
                key, l, h = wf.unequal.sizes.category(c, T, i, j)
                r = key[0]
                assert key in keys and r == c-1+len(wf.div.deletion(T, (i, j)))
                for row, (x, y) in zip(charges[r], parameters(l, h, radius), strict=True):
                    row[join("copies", c, T)] += x
                    if y:
                        for (a, b), (lo, hi) in loss(T, i, j).items():
                            assert 0 <= lo <= hi
                            k = join("wall", c, T, a, b)
                            row[k] += (1+(a != b))*y*(lo if y > 0 else hi)
    for r, block in sorted(charges.items()):
        area, minus, flux = Counter(), Counter(), Counter()
        for key, (l, _) in keys.items():
            if key[0] != r:
                continue
            for size in wf.SIZES:
                v, w, t = measurements(key, size, l, beta[key])
                area.update(v)
                minus.update(w)
                flux.update(t)
        assert area
        prices = [{k: cert.floor(x, GRID) for k, x in row.items()} for row in block]
        yield "ge", join("anchor_area", r), combine((1, area), (-1, prices[0]))
        for i, price in enumerate(prices[1:]):
            yield "ge", join("anchor_variance", r, i), combine(
                (1, flux), (2, minus), (-3, price))
            yield "ge", join("anchor_integral", r, i), combine(
                (1, flux), (-2, prices[0]), (-3, price))


def rows(n):
    assert n in (8, 9, 10)
    keys = {key: (l, h) for key, l, h in polygon.coshes.intervals(n)}
    beta = wf.angles(n)
    assert keys.keys() == beta.keys()
    yield from general(n, keys, beta)
    yield from exceptional(n, keys, beta)


def geometry(fixture):
    """Check the radii and every pair of sector centers on the exact example."""
    F, _, dot, normals, G, vertices, rays, norms, _ = fixture.example()
    groups = defaultdict(list)
    allowed = sorted({T for group in am.scope(8, False).values() for T in group})
    phi = (F(1)+F(0, 1))/2

    @lru_cache(None)
    def height(p, h):
        return -dot(rays[p], normals[h])

    @lru_cache(None)
    def distance(p, q):
        u = dot(rays[p], rays[q])
        return u*u/(norms[p]*norms[q])

    for p, I in enumerate(vertices):
        parts = am.match_components(I, G, allowed)
        for i, j in combinations(sorted(I), 2):
            R = tuple(k for k in sorted(I) if k not in (i, j))
            T = next((T for T, J in parts if i in J and j in J and T in tubes.ANCHORS), None)
            groups[R].append((p, i, j, T))
    pairs, walls, anchors = 0, 0, 0
    for R, corners in groups.items():
        C = fixture.inverse([[G[i][j] for j in R] for i in R], F)
        sides = sorted({i for _, a, b, _ in corners for i in (a, b)})
        assert len(corners) == len(sides)
        P = {(i, j): G[i][j]-sum((G[i][a]*C[s][t]*G[b][j] for s, a in enumerate(R)
                                   for t, b in enumerate(R)), F(0))
             for i in sides for j in sides}
        for i, j in combinations(sides, 2):
            assert P[i, j].sign() <= 0
        for special in (False, True):
            if not special and len(corners) == 3:
                continue
            radii = {}
            for p, i, j, T in corners:
                if special and T is None:
                    continue
                kk = P[i, j]*P[i, j]/(P[i, i]*P[j, j])
                assert kk.sign() >= 0 and (1-kk).sign() > 0
                b = (F(1) if T == tubes.E8 else phi) if special else kk/(1-kk)
                radii[p] = b
                anchors += int(special)
                for h in sides:
                    if h in (i, j):
                        continue
                    u = height(p, h)
                    assert (u*u-b*norms[p]*P[h, h]).sign() >= 0
                    walls += 1
            for p, q in combinations(radii, 2):
                a, b = radii[p], radii[q]
                x = distance(p, q)-(1+a)*(1+b)-a*b
                assert x.sign() >= 0 and (x*x-4*a*b*(1+a)*(1+b)).sign() >= 0
                pairs += 1
    assert len(groups) == 316 and pairs and anchors and walls
    return dict(polygons=len(groups), pairs=pairs, anchors=anchors, wall_tests=walls)


def control(fixture):
    checks = geometry(fixture)
    data = bulk.evaluate(fixture, (sys.modules[__name__],))
    return dict(**data, geometry=checks, variables=0)
