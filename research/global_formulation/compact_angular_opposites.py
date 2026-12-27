"""Opposite side distances, side heights and edge lengths of every quadrilateral."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_coshes as coshes, compact_angular_model as am
from . import compact_angular_sizes as sizes
from .compact_all_vertices import bracket
from .compact_angular_model import down, join, root, up

DESCRIPTION = "research/global_formulation/compact_angular_opposites.md"
SUPPLEMENTS = (coshes.DESCRIPTION, sizes.DESCRIPTION,
               "research/global_formulation/compact_angular_speed.md",
               "research/global_formulation/compact_angular_coshes.py")
PRICES = tuple((Q(1), Q(1, i)) for i in (64, 32, 16, 9)) + ((Q(), Q(1)),)
CUTS = ("centre", "edge", Q(1, 2), Q(1))


@lru_cache(None)
def minimum(p, r, s):
    """Enclose the minimum over y>=1 of (p+2ry) sqrt(s+y²) - py - 2r."""
    assert p >= 0 and r > 0 and 0 <= s <= 4
    if not s:
        return Q(), Q()

    def rising(y):
        return (p*y+2*r*s+4*r*y*y)**2 >= p*p*(s+y*y)

    lo = hi = Q(1)
    if not rising(lo):
        while not rising(hi):
            hi *= 2
        for _ in range(36):
            mid = (lo+hi)/2
            if rising(mid):
                hi = mid
            else:
                lo = mid
        assert not rising(lo) and rising(hi)
    lower = max(Q(), down((p+2*r*lo)*root(s+lo*lo)-p*hi-2*r))
    upper = up((p+2*r*hi)*root(s+hi*hi, True)-p*hi-2*r)
    assert 0 <= lower <= upper
    return lower, upper


@lru_cache(None)
def correction(p, r, d):
    """Jensen loss per right corner, given one interior cosine >= d."""
    return max(Q(), (4*minimum(p, r, d)[0]-minimum(p, r, 4*d)[1])/12)


def comparison(key, l, h, p, r, cut, energy):
    """Upper estimate for p W + r z R minus the lower estimate on one corner."""
    tag = join(4, *key)
    z, b, c, D = (join("size", name, tag) for name in ("z", "b", "c", "width"))
    row = defaultdict(Q)
    row[z] -= p*l/2 + minimum(p, r, 4*l)[0]/4
    if not l:
        assert not h and key[1] == 2
        silent = correction(p, r, Q(1, 8))
        bonded = max(silent, correction(p, r, Q(1, 2)))
        row[z] -= silent
        row[join("face_bonded", tag)] -= bonded-silent
    if cut == "centre":
        # z R <= U + W - z sum(k).
        weight = p+r
        row[b] += r/2
        row[z] -= r*l
    else:
        weight = p
        factor = r*(1-l*l)/4
        row[b] += factor
        row[c] += 2*factor
        row[join("face_return", tag)] += factor
        cost = l*l if cut == "edge" else 2*cut*l-cut*cut/2
        row[z] -= r*cost/2
        row[b] -= r*cost/4
    # W is the sum of products of the two side heights at each corner.
    row[b] -= weight*l/2
    if energy and l:
        row[c] += weight*(1/l-l)/2
    else:
        row[D] += weight*(1+h)**2/2
        row[z] -= weight*(1-h*h)/2
    rounded = {name: up(v) for name, v in row.items()}
    assert all(row[name] <= v for name, v in rounded.items())
    return {name: v for name, v in rounded.items() if v}


def rows(n):
    """Sum by the retaining component count, constant around the polygon."""
    assert n in (8, 9, 10)
    totals = defaultdict(dict)
    for key, l, h in coshes.intervals(n):
        for i, (p, r) in enumerate(PRICES):
            for j, cut in enumerate(CUTS):
                for energy in (0, 1):
                    if energy and not p and cut != "centre":
                        continue  # The pure distance row has no W in this case.
                    part = comparison(key, l, h, p, r, cut, energy)
                    row = totals[key[0], i, j, energy]
                    assert row.keys().isdisjoint(part)
                    row.update(part)
    for label, row in sorted(totals.items()):
        assert row
        yield "ge", join("opposites", *label), row


def control(fixture):
    """Recover the three-dimensional projected Grams directly from the H8 walls."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    centre = next(iter(actual.values()))[1]
    f = [-dot(centre, w) for w in walls]
    delta = -dot(centre, centre)
    allowed = sorted({T for pool in am.scope(8, False).values() for T in pool})
    bounds = {key: (l, h) for key, l, h in coshes.intervals(8)}
    polygons = defaultdict(dict)
    vertex_height = []
    for v, I in enumerate(vertices):
        b0 = dot(centre, rays[v])
        vertex_height.append(b0*b0/norms[v])
        parts = am.match_components(I, G, allowed)
        loc = {node: (a, T, i) for a, (T, nodes) in enumerate(parts)
               for i, node in enumerate(nodes)}
        for s, t in combinations(I, 2):
            a, T, i = loc[s]
            d, U, j = loc[t]
            key = sizes.category(len(parts), T, i, j)[0] if a == d else (
                sizes.outside(len(parts), am.degrees(T)[i], am.degrees(U)[j]))
            polygons[frozenset(I)-{s, t}][s, t] = v, key

    point = defaultdict(lambda: F(0))
    quads = edges = 0
    for retained, corners in polygons.items():
        if len(corners) != 4:
            continue
        quads += 1
        sides = sorted({s for pair in corners for s in pair})
        assert len(sides) == 4 and len({key[0] for v, key in corners.values()}) == 1
        fixed = sorted(retained)
        C = fixture.inverse([[G[i][j] for j in fixed] for i in fixed], F)

        def form(u, v):
            return sum((u[i]*C[a][b]*v[j] for a, i in enumerate(fixed)
                        for b, j in enumerate(fixed)), F(0))

        z = delta+form(f, f)
        B = {(s, t): G[s][t]-form(G[s], G[t]) for s in sides for t in sides}
        side = {}
        around = {}
        for s in sides:
            assert B[s, s].sign() > 0
            u = f[s]-form(G[s], f)
            assert u.sign() > 0
            side[s] = z+u*u/B[s, s]
            (v, i), (w, j) = [(v, a+b-s) for (a, b), (v, _) in corners.items() if s in (a, b)]
            assert B[i, j].sign() < 0 and (B[i, j]*B[i, j]-B[i, i]*B[j, j]).sign() > 0
            # Clear the side s. Its two neighbors project to the endpoint normals.
            ds = B[i, i]-B[i, s]*B[s, i]/B[s, s]
            dt = B[j, j]-B[j, s]*B[s, j]/B[s, s]
            contact = B[i, s]*B[s, j]/B[s, s]-B[i, j]
            dist = -dot(rays[v], rays[w])
            assert min(ds.sign(), dt.sign(), contact.sign(), dist.sign()) > 0
            assert contact*contact*norms[v]*norms[w] == ds*dt*dist*dist
            around[v, s], around[w, s] = w, v
            edges += 1

        bonded = any(key[1] > 2 for v, key in corners.values())
        d = Q(1, 2) if bonded else Q(1, 8)
        observed = False
        for (s, t), (v, key) in corners.items():
            assert B[s, t].sign() <= 0
            kk = B[s, t]*B[s, t]/(B[s, s]*B[t, t])
            observed |= (kk-d*d).sign() >= 0
            l, h = bounds[key]
            assert (kk-l*l).sign() >= 0 and (h*h-kk).sign() >= 0
            m = vertex_height[v]
            b, c = side[s]+side[t]-2*z, m+z-side[s]-side[t]
            returns = sum((vertex_height[around[v, i]]-side[i] for i in (s, t)), F(0))
            assert z.sign() > 0 and min(b.sign(), c.sign(), returns.sign()) >= 0
            product = (side[s]-z)*(side[t]-z)
            if kk.sign():
                twice = (1-kk)*c-kk*b
                assert twice.sign() >= 0 and twice*twice == 4*kk*product
                upper = bracket(kk, True)[1]
                width = (z+c/upper)*((1-upper)/(1+upper))
            else:
                assert c.sign() == 0
                width = z+2*bracket(product, True)[0]
            for name, amount in (("size_z", z), ("size_b", b), ("size_c", c),
                                 ("size_width", width), ("face_return", returns)):
                point[join(name, 4, *key)] += amount
            if bonded and key[1] == 2:
                point[join("face_bonded", 4, *key)] += z
        assert observed
    assert quads == 168 and edges == 4*quads
    tested = active = 0
    for kind, name, row in rows(8):
        assert all(v > 0 for k, v in row.items() if k.startswith("size_width_"))
        value = am.element_value(row, point, F)
        assert kind == "ge" and value.sign() >= 0, (name, value.encoded())
        tested += 1
        active += any(point[k].sign() for k in row)
    assert active
    return dict(rows=tested, active_rows=active, quadrilaterals=quads, edge_incidences=edges)
