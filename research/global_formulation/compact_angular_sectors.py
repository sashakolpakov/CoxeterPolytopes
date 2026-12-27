"""Sector supports using the measured polygon widths and the unequal legs."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_coshes as coshes, compact_angular_model as am
from . import compact_angular_sizes as sizes, compact_angular_unequal as unequal
from .compact_all_vertices import bracket
from .compact_angular_model import cert, down, join, root, up

DESCRIPTION = "research/global_formulation/compact_angular_sectors.md"
SLOPES = {3: (Q(1), Q(17, 10), Q(5, 2)), 4: (Q(2, 3), Q(1), Q(3, 2)),
          5: (Q(1, 3), Q(1, 2), Q(8, 11))}


@lru_cache(None)
def support(u):
    """For q = z Δ/(2π), return A,B with q >= A z - B z cot²(Δ/2)."""
    assert u > 0
    a, b = am.tangent(u)
    assert a <= (cert.atan(u)[0]+u/(2+2*u*u))/cert.PI1
    assert b >= u**3/((2+2*u*u)*cert.PI0) > 0
    return a, b


@lru_cache(None)
def loss(l, r):
    """Upper comparison D + N z - J b + K c, including arbitrarily high labels."""
    if not l:
        return Q(), Q(), Q()
    L, N = unequal.gap(l, r)
    J = (1-l)*L
    x = (r*r-1)/(1+l)
    assert J*x-N == l*x/(1+l)-2*l*(r-1)/((1+l)*(r+l))
    assert J > 0 and N > 0
    return N, J, J*(1-l)/l


def rounded(values):
    """All input columns are nonnegative and all rows have sign >= 0."""
    result = {key: up(v) for key, v in values.items()}
    assert all(v <= result[key] for key, v in values.items())
    return {key: v for key, v in result.items() if v}


def rows(n):
    """One turn per size key and a common comparison on every whole polygon."""
    assert n in (8, 9, 10)
    limits = {3: Q(1, 3), 4: Q(1), 5: down(1+2/root(5, True))}
    assert limits[5] > 1 and 5*(limits[5]-1)**2 <= 4
    totals = defaultdict(dict)
    for key, l, _ in coshes.intervals(n):
        for size, slopes in SLOPES.items():
            tag = join(size, *key)
            z, b, c, q, D = (join("size", v, tag) for v in ("z", "b", "c", "angle", "width"))
            for i, u in enumerate(slopes):
                A, B = support(u)
                yield "ge", join("sector_plain", tag, i), {q: 1, z: -A, D: B}
            for i, r in enumerate(unequal.RADII):
                N, J, K = loss(l, r)
                if l and i < 2:
                    A, B = support(root((r+l)/(r-l)))
                    row = rounded({q: Q(1), z: B*N-A, D: B, b: -B*J, c: B*K})
                    yield "ge", join("sector_gap", tag, i), row
                part = rounded({D: Q(1), z: N-limits[size], b: -J, c: K})
                row = totals[size, key[0], i]
                assert row.keys().isdisjoint(part)
                row.update(part)
    for tag, row in sorted(totals.items()):
        yield "ge", join("sector_total", *tag), row


def control(fixture):
    """Use lower endpoints for both measured turn and width in every row."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    centre = next(iter(actual.values()))[1]
    f = [-dot(centre, w) for w in walls]
    delta = -dot(centre, centre)
    projections = {}

    def height(S):
        if S not in projections:
            L = sorted(S)
            C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
            projections[S] = delta + sum((C[i][j]*f[s]*f[t] for i, s in enumerate(L)
                                          for j, t in enumerate(L)), F(0))
        return projections[S]

    allowed = sorted({T for types in am.scope(8, False).values() for T in types})
    bounds = {key: (l, h) for key, l, h in coshes.intervals(8)}
    polygons = defaultdict(list)
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        H0 = dot(centre, p)
        m = H0*H0/norm
        S = frozenset(I)
        assert height(S) == m
        groups = am.match_components(I, G, allowed)
        indices = {}
        for a, (T, L) in enumerate(groups):
            C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
            for i, node in enumerate(L):
                indices[node] = a, T, i, C
        for s, t in combinations(S, 2):
            a, T, i, C = indices[s]
            d, U, j, _ = indices[t]
            if a == d:
                kk = C[i][j]*C[i][j]/(C[i][i]*C[j][j])
                key = sizes.category(len(groups), T, i, j)[0]
            else:
                kk = F(0)
                key = sizes.outside(len(groups), am.degrees(T)[i], am.degrees(U)[j])
            l, h = bounds[key]
            assert (kk-l*l).sign() >= 0 and (h*h-kk).sign() >= 0
            E = S-{s, t}
            z, H, J = height(E), height(S-{s}), height(S-{t})
            x, y = m-H, m-J
            _, b, c = sizes.amounts(m, z, x+y)
            assert z.sign() > 0 and all(v.sign() >= 0 for v in (H-z, J-z, x, y, b, c))
            product = (H-z)*(J-z)/(z*z)
            low, high, _, upper = unequal.turn_interval(kk, product, b/z)
            # The two squared contributions (z G)^2 from the right sectors.
            first, second = x*(H-z), y*(J-z)
            if kk.sign():
                cross = (1-kk)*c*c/kk-first-second
                assert cross.sign() >= 0 and cross*cross == 4*first*second
                assert 0 < upper < 1
                width = (z+c/upper)*((1-upper)/(1+upper))
            else:
                assert first == second == x*y
                width = z+2*bracket(x*y, True)[0]
            polygons[E].append((key, z, b, c, low, high, width))

    counts = Counter()
    point = defaultdict(lambda: F(0))
    for corners in polygons.values():
        size = min(len(corners), 5)
        counts[size] += 1
        assert sum(c[4] for c in corners) <= 1 <= sum(c[5] for c in corners)
        for key, z, b, c, low, _, width in corners:
            assert key[0] == corners[0][0][0] and z == corners[0][1]
            for name, value in (("angle", z*low), ("width", width), ("z", z), ("b", b), ("c", c)):
                point[join("size", name, size, *key)] += value
    assert counts == {3: 132, 4: 168, 5: 16}
    tests = active = 0
    for kind, label, row in rows(8):
        assert all(v > 0 for k, v in row.items() if k.startswith(("size_angle_", "size_width_")))
        value = am.element_value(row, point, F)
        assert kind == "ge" and row and value.sign() >= 0, (label, value.encoded())
        active += any(point[name].sign() for name in row)
        tests += 1
    assert active
    return dict(rows=tests, active_rows=active, polygons_by_size=dict(counts),
                corners=sum(map(len, polygons.values())))
