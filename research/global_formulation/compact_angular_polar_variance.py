"""Conditional Gaussian second moments for the shared polar section maxima."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod

from . import compact_angular_polar_sections as ps
from .compact_angular_polar_sections import am, combine, curv, join, polar, rp

DESCRIPTION = "research/global_formulation/compact_angular_polar_variance.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    ps.DESCRIPTION, *ps.SUPPLEMENTS,
    "research/global_formulation/compact_angular_polar_sections.py",
    "research/global_formulation/compact_angular_curvature.py",
    "research/global_formulation/compact_distances.py")))
GRID = 10**6


@lru_cache(None)
def moments(U):
    """Upper bounds for the squared mean norm and the largest raw second moment."""
    r = U[1]
    p = polar.polar(U)
    pi = am.cert.PI0
    if U == am.BIG:
        # k >= 4/5, p >= 2/5, with no upper bound on the label.
        a = 1/(2*pi*p*p)
        c = 1+Q(3, 5)/(2*pi*p)
    else:
        _, _, K, R, _ = am.cert.data_at(U)
        graph = curv.weights(U)
        I = range(r)

        def transverse(*removed):
            left = [i for i in I if i not in removed]
            return prod(map(polar.polar, curv.split(graph, left)), start=Q(1))

        prob = [transverse(i) for i in I]
        a = sum(prob[i]*prob[j]*R[i][j] for i in I for j in I)/(2*pi*p*p)
        w = [Q(0)]*r
        for i, j in combinations(I, 2):
            k = K[i][j]
            h = transverse(i, j)*am.root((1-k)/(1+k), True)/(2*pi*p)
            w[i] += h
            w[j] += h
        c = 1+max(sum(R[i][j]*w[j] for j in I) for i in I)
    return min(Q(r), am.cert.ceil(a, GRID)), min(Q(r), am.cert.ceil(c, GRID))


@lru_cache(None)
def mean_cap(r):
    return max(moments(T)[0] for T in curv.schema(r) if T[1] == r and ps.pool(T) == T)


def power_bound(x, degree, upper):
    """Round the nonnegative degree-th root by rational comparisons."""
    lo, hi = 0, 4*GRID
    assert 0 <= x <= 4**degree
    while hi-lo > 1:
        mid = (lo+hi)//2
        if Q(mid, GRID)**degree <= x:
            lo = mid
        else:
            hi = mid
    if Q(hi, GRID)**degree == x:
        return Q(hi, GRID)
    if Q(lo, GRID)**degree == x:
        return Q(lo, GRID)
    assert Q(lo, GRID)**degree < x < Q(hi, GRID)**degree
    return Q(hi if upper else lo, GRID)


@lru_cache(None)
def discount(ranks, U):
    q = sum(ranks)
    rest = list(ranks)
    rest.remove(U[1])
    c = (moments(U)[1]+sum(map(mean_cap, rest)))/q
    p = ps.top(U)*prod(ps.extremes(r)[1] for r in rest)
    assert 0 < c <= 1 and Q(1, 2**q) <= p <= Q(1, 2)
    tau = power_bound((2*p)**-2, q-1, False)
    return am.cert.floor(tau*(1-power_bound(c**q, q-1, True)), GRID)


def rows(n):
    assert n in (8, 9, 10)
    for L in rp.parts(n):
        for D in rp.types(n, L):
            outside = list(L)
            outside.remove(D[1])
            for T, sets in ps.marks(n, D).items():
                j, k, q = D[1]-T[1], len(sets), n-T[1]
                if j > 1:
                    continue
                ranks = tuple(sorted(outside+[1]*j))
                assert sum(ranks) == q
                changes = {}
                axes = Counter()
                if j:
                    axes.update(rp.name(L, "axis", D, i) for S in sets
                                for i in range(D[1]) if i not in S)
                    assert sum(axes.values()) == k
                    a = 1-discount(ranks, curv.A1)
                    changes.update({x: a*m for x, m in axes.items()})
                for U in rp.types(n, L):
                    if U[1] in outside:
                        changes[rp.name(L, "charge", U, D)] = k*(1-discount(ranks, U))
                if not any(a < 0 for a in changes.values()):
                    continue
                B = combine((k, {rp.name(L, "count", D): 1, rp.name(L, "energy", D): 1}),
                            (-1, axes))
                loss = combine((1, ps.prices(n, L, D, T)[0]), (1, changes))
                Y = {ps.variable("maximum", L, D, T): 1}
                b = Q(q-1, 2)
                for h, t in enumerate(ps.GRID):
                    d = b*t**(q+1)
                    slope = (b+1)*t**(q-1)-d
                    yield "ge", join("polar_variance", rp.label(L), D, T, h), combine(
                        (1, Y), (-slope, B), (d, loss))


def control(fixture):
    """Intersect both sets of maximum bounds before splitting each true H8 total."""
    assert all(discount((1,)*q, curv.A1) > 1 for q in range(3, 10))
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = ps.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    point = rp.control_point(fixture, sample=sample)
    faces, energies = {}, {}
    total = defaultdict(lambda: F(0))

    def energy(nodes):
        J = frozenset(nodes)
        if J not in energies:
            C = fixture.inverse([[G[i][j] for j in nodes] for i in nodes], F)
            energies[J] = sum((f[i]*C[a][b]*f[j] for a, i in enumerate(nodes)
                               for b, j in enumerate(nodes)), F(0))
        return energies[J]

    for I, ray, norm in zip(vertices, rays, norms, strict=True):
        parts = am.match_components(I, G, ps.fm.types(8))
        L = tuple(sorted(T[1] for T, _ in parts))
        H = -dot(z, ray)
        for a, (D, nodes) in enumerate(parts):
            for b, (U, _) in enumerate(parts):
                if a == b:
                    continue
                if D <= U:
                    point[rp.name(L, "pair", D, U)] += H*H/norm
                    point[rp.name(L, "pair_count", D, U)] += delta
                point[rp.name(L, "charge", D, U)] += energy(nodes)
            for T, sets in ps.marks(8, D).items():
                for S in sets:
                    J = tuple(nodes[i] for i in S)
                    R = frozenset(J)
                    if D[1]-T[1] >= 2:
                        point[ps.variable("energy", L, D, T)] += energy(J)
                    if R not in faces:
                        total[T] += 2*(delta+energy(J))
                        faces[R] = T
                    assert faces[R] == T

    cells = defaultdict(list)
    for L in rp.parts(8):
        for D in rp.types(8, L):
            for T in ps.marks(8, D):
                cells[T].append(ps.variable("maximum", L, D, T))
    lo = {x: F(0) for group in cells.values() for x in group}
    hi = {}
    extra = list(rows(8))
    shared = [r for r in ps.extension(8)[1] if r[1].startswith(("ps_ceiling_", "ps_cap_"))]
    for _, tag, row in shared+extra:
        x, = row.keys() & lo.keys()
        assert point[x] == 0
        value = am.element_value(row, point, F)
        if tag.startswith("ps_ceiling_"):
            assert row[x] == -1
            hi[x] = value
        else:
            assert row[x] == 1
            if (value+lo[x]).sign() < 0:
                lo[x] = -value
    for T, group in cells.items():
        left = total[T]-sum((lo[x] for x in group), F(0))
        assert left.sign() >= 0, T
        for x in group:
            room = hi[x]-lo[x]
            assert room.sign() >= 0, x
            amount = room if (room-left).sign() <= 0 else left
            point[x] = lo[x]+amount
            left -= amount
        assert left == 0, T
    for kind, tag, row in shared+extra:
        assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(extra), variables=0, center=center, vertices=len(vertices),
                shared_rows=len(shared), sections=len(faces), actual_projection_totals=True,
                auxiliary_polar_split=True, angular_quadrature=False)
