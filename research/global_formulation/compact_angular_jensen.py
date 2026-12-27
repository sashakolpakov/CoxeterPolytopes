"""Projected turns from the ordinary incenter moments and the common face weights."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_angular_inradius as ir
from . import compact_angular_signs as signs
from . import compact_angular_walks as walks
from .compact_angular_inradius import RHO, am, combine, join, pairs, tm

DESCRIPTION = "research/global_formulation/compact_angular_jensen.md"
SUPPLEMENTS = (ir.DESCRIPTION, signs.DESCRIPTION, walks.DESCRIPTION,
               pairs.DESCRIPTION, *pairs.SUPPLEMENTS, *ir.SUPPLEMENTS,
               "research/global_formulation/compact_angular_dual.md",
               "research/global_formulation/compact_angular_weighted.md",
               "research/global_formulation/compact_angular_cross_turns.md",
               "research/global_formulation/compact_angular_planar.md",
               "research/global_formulation/compact_angular_inradius.py",
               "research/global_formulation/compact_angular_signs.py",
               "research/global_formulation/compact_angular_walks.py",
               "research/global_formulation/compact_angular_dual.py",
               "research/global_formulation/compact_distances.py")
GRID = 10**9
PRICES = (Q(1, 2), Q(2, 3), Q(1), Q(3, 2), Q(2), Q(4), Q(8), Q(16))


@lru_cache(None)
def price(k, u, weighted):
    """Lower price for F_k(u) or sqrt(u F_k(u)), in turns."""
    assert 0 <= k < 1 and 0 <= u <= 1
    if u == 0:
        return Q(0)
    if k == 0 and u == 1:
        return Q(1, 2) if weighted else Q(1, 4)
    v = am.root(u*(1+k)/(1-k))
    f = max(Q(0), am.cert.atan(v)[0]/am.cert.PI1)
    return am.cert.floor(am.root(u*f) if weighted else f, GRID)


def perspective(k, whole, kept, weighted):
    """Both arguments can be rounded down, by concavity at zero."""
    assert whole > 0 and 0 <= kept <= whole
    return am.cert.floor(whole*price(k, kept/whole, weighted), GRID)


@lru_cache(None)
def retained(T, J, upper=False):
    assert T != am.BIG
    I = tuple(i for i in range(T[1]) if i not in J)
    return walks.principal(T, I)[upper]


@lru_cache(None)
def height(T, J=()):
    if T == am.BIG:
        return Q(10 if not J else 2-len(J))
    return sum(map(sum, retained(T, J)), Q())


def axis(n, T, i):
    external = pairs.large(n, pairs.partners(n, T))
    return {pairs.axis(T, i, tag): 1 for tag in ("base", *external)}


def excess(n, T, J, k, weighted):
    """Price the energy above the inball floor in one touched component."""
    if T == am.BIG:
        if len(J) == 2:
            return {}
        i, = J
        d = Q(9, 25)
        a = am.cert.floor(price(k, d, weighted)/d, GRID)
        return combine((a, {pairs.active(T): 1}), (-a, axis(n, T, i)),
                       (-a*RHO, {pairs.empty(T): 1}))
    C = retained(T, ())
    B = retained(T, J)
    out = {}
    for a, b in tm.entries(T):
        assert 0 <= B[a][b] <= C[a][b] and C[a][b] > 0
        w = (1+(a != b))*perspective(k, C[a][b], B[a][b], weighted)
        if w:
            out[tm.moment(T, a, b)] = w
    return combine((1, out), (-RHO*sum(out.values()), {pairs.empty(T): 1}))


def baseline(n, touched, k, weighted):
    """Coefficient of lambda after removing the untouched inball floor."""
    outside = n-sum(T[1] for T, _ in touched)
    assert outside >= 0
    h = 1+RHO*outside
    whole = h+RHO*sum(height(T) for T, _ in touched)
    kept = h+RHO*sum(height(T, J) for T, J in touched)
    return perspective(k, whole, kept, weighted)-h*price(k, Q(1), weighted)


def prices(n, weighted):
    """Two sums, one for internal pairs and one for pairs across occurrences."""
    types, mass = tm.census(n)
    inside, across = [], []
    for T in types:
        for i, j in combinations(range(T[1]), 2):
            J = (i, j)
            k = (1+am.root(5))/4 if T == am.BIG else am.cert.data_at(T)[2][i][j]
            p = price(k, Q(1), weighted)
            b = baseline(n, ((T, J),), k, weighted)
            inside.extend(((p, mass[T]), (-p, {pairs.active(T): 1}),
                           (b, {pairs.empty(T): 1}), (1, excess(n, T, J, k, weighted))))
        if T[1] < n:
            for i in range(T[1]):
                across.append((n-T[1], excess(n, T, (i,), Q(0), weighted)))
    for T, D in combinations_with_replacement(types, 2):
        if T[1]+D[1] > n:
            continue
        factor = Q(1, 1+(T == D))
        p = factor*T[1]*D[1]*price(Q(0), Q(1), weighted)
        b = factor*sum(baseline(n, ((T, (i,)), (D, (j,))), Q(0), weighted)
                       for i in range(T[1]) for j in range(D[1]))
        across.extend(((p, pairs.ordinary(n, T, D)),
                       (-p, {pairs.pair(T, D): 1}), (-p, {pairs.pair(D, T): 1}),
                       (b, {ir.second(T, D): 1})))
    return combine(*inside), combine(*across)


def ordinary_ratio(n, upper):
    """Bound sum of delta times the retained fraction W/H² on all corners."""
    terms = [(comb(n, 2), {"slack": 1})]
    for T in tm.census(n)[0]:
        terms.append((-comb(T[1], 2), {pairs.active(T): 1}))
        if T[1] < n:
            for i in range(T[1]):
                terms.append((T[1]-n, axis(n, T, i)))
        if T != am.BIG:
            for J in combinations(range(T[1]), 2):
                B = retained(T, J, upper)
                terms.append((1, {tm.moment(T, i, j): (1+(i != j))*B[i][j]
                                  for i, j in tm.entries(T)}))
    return combine(*terms)


def rows(n):
    assert n in (8, 9, 10)
    N = comb(n, 2)
    polygon = {signs.polygon(n, n): 1}
    support = {signs.polygon(n, m): 1 for m in range(2, n+1)}
    corners = {signs.vertex(n, m): comb(m, 2) for m in range(2, n+1)}
    a, b = prices(n, False)
    yield "ge", "jensen_ordinary_turns", combine((1, polygon), (-1, a), (-1, b))
    a, b = prices(n, True)
    theta = {tm.THETA: N}
    internal = {pairs.empty(T): comb(T[1], 2) for T in tm.census(n)[0] if T[1] > 1}
    for j, t in enumerate(PRICES):
        for l, ratio in enumerate((Q(1, 2), Q(1), Q(2))):
            u = t*ratio
            row = combine((1, support), (-2*u, a), (-2*t, b),
                          (t*t, theta), (u*u-t*t, internal))
            yield "ge", join("jensen_weighted_turns", j, l), row
    lo, hi = (ordinary_ratio(n, upper) for upper in (False, True))
    for j, r in enumerate((Q(1, 2), Q(3, 4), Q(1))):
        a = (1+r/2)/(1+r)**2
        for l, t in enumerate((Q(-2), Q(-1), Q(-1, 2), Q(1, 2), Q(1), Q(2))):
            if r == 1 and t > 0:
                continue
            row = combine((4, support), (-3*r/2, corners), (r**3*N/2, {"total": 1}),
                          (-2*a*t, lo if t > 0 else hi),
                          (2*a*t*r*r*N, {"slack": 1}), (a*t*t, theta))
            yield "ge", join("jensen_mixed_turns", j, l), row


def control(fixture):
    """Use the actual incenter, exact wall moments, and inversion on all polygon supports."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = ir.compact_incenter_example.center(sample)
    n = 8
    types = tm.census(n)[0]
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0
    assert all(x.sign() > 0 and (x*x/2-RHO*delta).sign() >= 0 for x in f)
    data = defaultdict(lambda: F(0))
    counts = Counter()
    incident = defaultdict(list)
    for I, ray, norm in zip(vertices, rays, norms, strict=True):
        H = -dot(z, ray)
        assert H.sign() > 0
        H2 = H*H/norm
        scale = delta/H2
        data["total"] += H2
        data[tm.THETA] += scale*delta
        for J in walks.subsets(I):
            if len(J) <= n-2:
                counts[J] += 1
                if len(J) == n-2:
                    incident[J].append(scale)
        parts = am.match_components(I, G, types)
        check = delta
        for h, (T, L) in enumerate(parts):
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            v = [sum((a*f[j] for a, j in zip(row, L, strict=True)), F(0)) for row in C]
            energy = sum(a*f[j] for a, j in zip(v, L, strict=True))/2
            check += energy
            data[join("face_single", n, T)] += delta
            data[pairs.active(T)] += scale*energy
            data[pairs.empty(T)] += scale*delta
            if T != am.BIG:
                for a, b in tm.entries(T):
                    data[tm.moment(T, a, b)] += scale*f[L[a]]*f[L[b]]/2
            ext = pairs.large(n, [D for j, (D, _) in enumerate(parts) if j != h])
            assert len(ext) <= 1
            for i, x in enumerate(v):
                tag = ext[0] if ext else "base"
                data[pairs.axis(T, i, tag)] += scale*x*x/(2*C[i][i])
            for j, (D, _) in enumerate(parts):
                if j == h:
                    continue
                data[pairs.pair(T, D)] += scale*energy
                if T <= D:
                    data[join("face_twice", n, T, D)] += delta
                    data[ir.second(T, D)] += scale*delta
        assert check == H2
    weights = {}
    polygon_sum = ratio = F(0)
    for J in sorted(counts, key=lambda I: (len(I), I)):
        B = fixture.inverse([[G[i][j]/2 for j in J] for i in J], F) if J else []
        W = delta+sum((f[i]*f[j]*B[a][b]/2 for a, i in enumerate(J)
                       for b, j in enumerate(J)), F(0))
        weights[J] = W-sum((weights[K] for K in walks.subsets(J) if K != J), F(0))
        assert weights[J].sign() >= 0
        data[signs.vertex(n, n-len(J))] += counts[J]*weights[J]
        if len(J) == n-2:
            polygon_sum += W
            ratio += W*sum(incident[J], F(0))
            for K in walks.subsets(J):
                data[signs.polygon(n, n-len(K))] += weights[K]
    assert data["slack"] == delta*len(vertices)
    assert data[signs.polygon(n, n)] == delta*len(incident)
    assert sum((data[signs.polygon(n, m)] for m in range(2, n+1)), F(0)) == polygon_sum
    assert (ratio-am.element_value(ordinary_ratio(n, False), data, F)).sign() >= 0
    assert (am.element_value(ordinary_ratio(n, True), data, F)-ratio).sign() >= 0
    tests = list(rows(n))
    assert len({label for _, label, _ in tests}) == len(tests)
    for kind, label, row in tests:
        assert kind == "ge" and am.element_value(row, data, F).sign() >= 0, label
    return dict(rows=len(tests), variables=0, vertices=len(vertices), polygons=len(incident),
                center=center, actual_transport=True, actual_polygon_weights=True,
                corners=sum(map(len, incident.values())))
