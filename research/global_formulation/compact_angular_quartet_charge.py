"""Upper price for the four-sign term weighted by retaining heights."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cmp_to_key, lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_contraction as contraction
from . import compact_angular_walk_capacity as cap
from .compact_angular_walk_capacity import am, compact_incenter_example, join, walks

cert = am.cert
DESCRIPTION = "research/global_formulation/compact_angular_quartet_charge.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    cap.DESCRIPTION, *cap.SUPPLEMENTS, contraction.DESCRIPTION, *contraction.SUPPLEMENTS,
    am.DESCRIPTION, cert.DESCRIPTION,
    "research/global_formulation/compact_angular_contraction.py",
    "research/global_formulation/compact_angular_face_series.py",
    "research/global_formulation/compact_angular_walk_capacity.py",
    "research/global_formulation/compact_angular_model.py",
    "research/global_formulation/compact_angular_dual.py",
    "research/global_formulation/compact_angular_signs.py",
    "research/global_formulation/compact_distances.py",
    "research/global_formulation/data.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "scripts/check_compact_wall_example.py",
    "data/known_examples/bugaenko_compact_h8.json",
)))


@lru_cache(None)
def totals(T):
    """Whole-component sums of the second and fourth sign products."""
    r = T[1]
    if r == 1:
        return Q(), Q()
    if T == am.BIG:
        return Q(1), Q()  # R=1-2/m for the actual unrestricted label m.
    ext = contraction.exterior(r, (T,))
    b = Counter()
    for (s, _), x in ext.items():
        b[r-s] += x
    two = 4*b[2]-comb(r, 2)
    four = 16*b[4]-comb(r, 4)-comb(r-2, 2)*two
    assert 0 <= two <= comb(r, 2) and 0 <= four <= comb(r, 4)
    return two, four


@lru_cache(None)
def sign_interval(T, i, j, deleted=()):
    """Two-sign expectation conditional on the deleted coordinates being zero."""
    assert T != am.BIG and i != j and i not in deleted and j not in deleted
    keep = tuple(x for x in range(T[1]) if x not in deleted)
    L, H = walks.principal(T, keep)
    low = L[i][j]/cert.root(H[i][i]*H[j][j], True)
    high = H[i][j]/cert.root(L[i][i]*L[j][j])
    assert 0 <= low <= high < 1
    # arcsin(k) = 2 atan(k/(1+sqrt(1-k^2))).
    a = cert.floor(low/(1+cert.root(1-low*low, True)))
    b = cert.ceil(high/(1+cert.root(1-high*high)))
    return (cert.floor(4*cert.atan(a)[0]/cert.PI1),
            min(Q(1), cert.ceil(4*cert.atan(b)[1]/cert.PI0)))


@lru_cache(None)
def intervals(T):
    """Enclose each sign quartet by conditioning on every possible pivot."""
    assert T != am.BIG
    pairs = {I: sign_interval(T, *I) for I in combinations(range(T[1]), 2)}
    boxes = {}
    for I in combinations(range(T[1]), 4):
        low, high = Q(), Q(1)
        for i in I:
            a, b = Q(), Q()
            for j in I:
                if j == i:
                    continue
                ij = tuple(sorted((i, j)))
                k, l = (x for x in I if x not in ij)
                a += pairs[ij][0]*sign_interval(T, k, l, ij)[0]
                b += pairs[ij][1]*sign_interval(T, k, l, (j,))[1]
            low, high = max(low, a), min(high, b)
        assert 0 <= low <= high
        boxes[I] = cert.floor(low), cert.ceil(high)
    for total, table in zip(totals(T), (pairs, boxes), strict=True):
        assert sum(x for x, _ in table.values()) <= total <= sum(y for _, y in table.values())
    return pairs, boxes


def _maximum(total, boxes, prices, field=None):
    """Exact support of the interval box sliced by the known sum."""
    assert boxes.keys() == prices.keys()
    key = prices.get if field is None else cmp_to_key(lambda i, j: (prices[i]-prices[j]).sign())
    value = Q() if field is None else field(0)
    for I, (x, _) in boxes.items():
        value += prices[I]*x
        total -= x
    assert total >= 0
    for I in sorted(prices, key=key, reverse=True):
        x, y = boxes[I]
        step = min(total, y-x)
        value += prices[I]*step
        total -= step
        if not total:
            break
    assert total == 0
    return value


@lru_cache(None)
def residual(T):
    """Matrix price on the energy remaining after four releases inside T."""
    if T[1] <= 4:
        return {}
    _, boxes = intervals(T)
    C = {I: walks.principal(T, tuple(i for i in range(T[1]) if i not in I))[1]
         for I in boxes}
    matrix = {}
    for i in range(T[1]):
        for j in range(i, T[1]):
            price = {I: A[i][j] for I, A in C.items()}
            x = _maximum(totals(T)[1], boxes, price)
            if x:
                matrix[i, j] = (1+(i != j))*cert.ceil(x, 10**10)
    return matrix


@lru_cache(None)
def surviving(T):
    """Maximum two-sign sum on the directions outside one connected support."""
    r = T[1]
    out = dict.fromkeys(range(1, r+1), Q())
    if r <= 2:
        return out
    pairs, _ = intervals(T)
    for J in walks.coefficients(T):
        if r-len(J) < 2:
            continue
        price = {I: int(all(i not in J for i in I)) for I in pairs}
        x = _maximum(totals(T)[0], pairs, price)
        out[len(J)] = max(out[len(J)], cert.ceil(x, 10**10))
    return out


def upper(n):
    """One linear upper bound on K04, in the common parent units."""
    assert n in (8, 9, 10)
    row = Counter()
    for c, types in am.scope(n, False).items():
        for T in types:
            R, B = totals(T)
            if B:
                row[join("copies", c, T)] += B
                row[join("energy", c, T)] -= B
                for (i, j), x in residual(T).items():
                    row[join("wall", c, T, i, j)] += x
            if not R or c == 1:
                continue
            for U in types:
                if not am.types_together(n, c, T, U):
                    continue
                S = totals(U)[0]
                if not S:
                    continue
                # Equal types use the ordered multiplicity in the pair column.
                row[join("pair", c, *sorted((T, U)))] += R*S/2
                row[join("charge", c, T, U)] -= R*S
                for h, form in cap.transport(c, T, U).items():
                    scale = S*surviving(T)[h]
                    if scale:
                        for name, x in form.items():
                            row[name] += scale*x
    return {k: x for k, x in row.items() if x}


def control(fixture, point=None, sample=None):
    """Compare against a direct bound using actual residual energies in H8."""
    n = 8
    if sample is None:
        sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, wall) for wall in walls]
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    data = defaultdict(lambda: F(0))
    direct, tested = F(0), 0

    @lru_cache(None)
    def energy(J):
        # The raw H8 wall normals have squared norm two.
        I = sorted(J)
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F) if I else []
        return sum((f[i]*x*f[j] for i, row in zip(I, C, strict=True)
                    for j, x in zip(I, row, strict=True)), F(0))

    @lru_cache(None)
    def weight(J):
        x = energy(J)-sum((weight(frozenset(K)) for K in walks.subsets(J)
                           if K and len(K) < len(J)), F(0))
        assert x.sign() >= 0
        return x

    for v, vertex in enumerate(vertices):
        parts = am.match_components(vertex, G, types)
        c = len(parts)
        H = dot(z, rays[v])*dot(z, rays[v])/norms[v]
        assert H == delta+energy(frozenset(vertex))
        data["total"] += H
        data["slack"] += delta
        local = []
        for T, nodes in parts:
            J = frozenset(nodes)
            e = energy(J)
            data[join("copies", c, T)] += H
            data[join("energy", c, T)] += e
            axis = F(0)
            for i, x in enumerate(nodes):
                a = e-energy(J-{x})
                axis += a
                data[join("axis", c, T, i)] += a
                if T != am.BIG:
                    for j in range(i, len(nodes)):
                        data[join("wall", c, T, i, j)] += f[x]*f[nodes[j]]/2
            R, B = totals(T)
            if T == am.BIG:
                # The fixture has actual fives throughout this pool.
                R = Q(3, 5)
                pairs, boxes = {(0, 1): (R, R)}, {}
            else:
                pairs, boxes = intervals(T)
            def cost(I):
                return energy(J.difference(nodes[i] for i in I))
            # Maximize with the physical energies, before any matrix or support bound.
            direct += _maximum(B, boxes, {I: H-e+cost(I) for I in boxes}, F)
            tested += len(boxes)
            pair_cost = _maximum(R, pairs, {I: cost(I) for I in pairs}, F)
            local.append((T, J, e, axis, R, pair_cost))
        for i, (T, J, e, axis, R, price) in enumerate(local):
            for j, (U, K, b, _, S, other) in enumerate(local):
                if i == j:
                    continue
                if T <= U:
                    data[join("pair", c, T, U)] += H
                data[join("charge", c, T, U)] += e
                data[join("retained_forward", c, T, U)] += axis
                for L in walks.subsets(J):
                    if 1 < len(L) < len(J):
                        data[cap.cell(c, T, U, len(L))] += weight(frozenset(L))
                if i < j:
                    direct += (H-e-b)*R*S+price*S+other*R
                    tested += comb(len(J), 2)*comb(len(K), 2)
    row = upper(n)
    slack = am.element_value(row, data, F)-direct
    assert direct.sign() > 0 and slack.sign() >= 0
    if point is not None:
        point.update(data)
    return dict(vertices=len(vertices), quartets=tested, center=center, terms=len(row),
                variables=0, direct_bound=direct.encoded(), slack=slack.encoded())
