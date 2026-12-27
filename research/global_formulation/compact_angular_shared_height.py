"""Price one inverse height across the energies and type counts at a vertex."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil

from . import compact_angular_inverse_slots as slots
from .compact_angular_rank_pairs import element_value, join, label, name, rp, var
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_shared_height.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    slots.DESCRIPTION, *slots.SUPPLEMENTS,
    *("research/global_formulation/compact_angular_"+s for s in (
       "inverse_slots.py", "rank_parts.py", "rank_pairs.py", "model.py", "signs.py")))))
contact = slots.contact
inv = contact.inv
PRICES = (Q(0), Q(1, 4), Q(1, 2), Q(1), Q(2), Q(4), Q(8))


def column(v):
    return {v: 1}


def cost_table(n):
    types = sorted({T for group in rp.scope(n, False).values() for T in group})
    return {T: contact.floor(n)*max(T[1]**2, rp.floor_energy(T)/rp.RHO) for T in types}


def debit(b, t, F, G):
    """b² times the tangent at reciprocal price t/b, with negative sign."""
    return combine((t*t, F), (-b*t*(2+t), G))


def local_rows(n, L, costs, cheap):
    """Split off the distinguished occurrence and account for outside floors."""
    if len(L) < 2:
        return
    types = sorted(rp.types(n, L))
    for T in types:
        tag = join(label(L), T)
        a = costs[T]
        h = 1+sum(cheap[r] for r in L)-cheap[T[1]]
        b = h+a
        M, D, Z, E, R = (name(L, key, T) for key in (
            "copies", "count", "inverse", "energy", "inverse_energy"))
        F1, G1 = {E: 1, D: -a}, {R: 1, Z: -a}
        F2, G2 = {M: 1, E: -1, D: -h}, {D: 1, R: -1, Z: -h}
        # The outside contribution includes the extra cost of each outside
        # type above the least possible one for its rank.
        premium = {U: costs[U]-cheap[U[1]] for U in types
                   if (T[1] != U[1] or L.count(U[1]) >= 2) and costs[U] > cheap[U[1]]}
        if premium:
            fee = {var(L, "pair_count", T, U): a0 for U, a0 in premium.items()}
            paid = {slots.second(L, T, U): a0 for U, a0 in premium.items()}
            diff = combine((1, G2), (-1, paid))
            yield join("paid", tag), diff
            yield join("unpaid", tag), combine((1, F2), (-1, fee), (-b, diff))
        for i, t in enumerate(PRICES):
            for j, s in enumerate(PRICES):
                if i == j or abs(i-j) > 4:
                    continue
                # Keep these supports sparse. The paid and unpaid tests above
                # and the supports below use the same recorded quantities.
                row = combine((b*b, column(Z)), (1, debit(b, t, F1, G1)),
                              (1, debit(b, s, F2, G2)))
                yield join("split", tag, i, j), row


def outside_rows(n, costs):
    """The transport pair gives the inverse-energy moment outside a mark."""
    rho = contact.floor(n)
    for T in costs:
        if T[1] == n:
            continue
        b = 1+costs[T]+rho*(n-T[1])
        A0 = {join("energy", c, T): 1 for c in range(2, n-T[1]+2)}
        D0 = {name(L, "count", T): 1 for L in rp.parts(n) if T[1] in L}
        own = combine((1, A0), (-costs[T], D0))
        ratio = {inv.active(T): 1, inv.empty(T): -costs[T]}
        outside = []
        for U in costs:
            r = n-U[1]-T[1]
            if r < 0:
                continue
            # Use the original component-count marginals. For equal types
            # these count ordered distinct pairs, never self-pairs.
            counts = range(2 if r == 0 else 3, 3+r)
            A = {join("charge", c, U, T): 1 for c in counts}
            D = {join("ordinary_pair", c, *sorted((T, U))): 1 for c in counts}
            R = column(inv.pair(U, T))
            Z = column(slots.ball.second(T, U))
            a = costs[U]
            excess = combine((1, R), (-a, Z))
            yield join("partner", T, U), excess
            factor = b+a-rho*U[1]
            yield join("partner_cap", T, U), combine((1, A), (-a, D), (-factor, excess))
            # Use rho times the rank as the common floor across partitions.
            floor = rho*U[1]
            cap = Q(8) if a == floor else Q(ceil(32*b/(a-floor)), 32)
            outside.append((combine((1, A), (-floor, D)), combine((1, R), (-floor, Z)), cap))
        assert outside
        seen = set()
        for j, t in enumerate(PRICES[1:]):
            terms = [debit(b, min(t, cap), F, G) for F, G, cap in outside]
            base = combine((b*b, column(inv.empty(T))), *((1, q) for q in terms))
            for k, price in enumerate((0, t/2, t, 2*t)):
                row = combine((1, base), (1, debit(b, price, own, ratio)))
                key = tuple(sorted(row.items()))
                if key not in seen:
                    seen.add(key)
                    yield join("outside", T, j, k), row


def polynomial(L, weights, j, order):
    """Sum (K−j)(K−j−1) against the selected one of H², δ and δu."""
    vertex, single, pair = (("mass", "copies", "pair"),
                            ("ordinary", "count", "pair_count"),
                            ("inverse", "inverse", None))[order]
    result = Counter({name(L, vertex): j*(j+1)})
    for T, a in weights.items():
        result[name(L, single, T)] += a*a-(2*j+1)*a
        for U, c in weights.items():
            if T[1] == U[1] and L.count(T[1]) == 1:
                continue
            key = var(L, pair, T, U) if pair else slots.second(L, T, U)
            result[key] += a*c
    return {k: v for k, v in result.items() if v}


def count_rows(n, L, cheap):
    by_rank = {r: sorted(T for T in rp.types(n, L) if T[1] == r)
               for r in sorted(set(L)) if r > 1}
    b = 1+sum(cheap[r] for r in L)
    for size in range(1, len(by_rank)+1):
        for ranks in combinations(by_rank, size):
            if sum(L.count(r) for r in ranks) < 3:
                continue
            for types in product(*(by_rank[r] for r in ranks)):
                for signs in product((-1, 1), repeat=size-1):
                    weights = dict(zip(types, (1, *signs), strict=True))
                    low = -sum(L.count(T[1]) for T in types if weights[T] < 0)
                    high = sum(L.count(T[1]) for T in types if weights[T] > 0)
                    for j in range(low+1, high-1):
                        tag = join(label(L), *types, "p"+"".join(
                            "p" if i == 1 else "m" for i in signs), j-low)
                        M, D, Z = (polynomial(L, weights, j, k) for k in range(3))
                        yield join("minimum", tag), combine((1, M), (-b, D))
                        yield join("maximum", tag), combine((1, D), (-b, Z))
                        for k in (0, 1, 2, 3):
                            t = Q(k, 3)
                            yield join("counts", tag, k), combine((b*b, Z), (-2*b*t, D), (t*t, M))


def rows(n):
    assert n in (8, 9, 10)
    costs = cost_table(n)
    cheap = {r: min(costs[T] for T in costs if T[1] == r) for r in range(1, n+1)}
    for L in rp.parts(n):
        for tag, row in local_rows(n, L, costs, cheap):
            yield "ge", "shared_height_"+tag, row
        for tag, row in count_rows(n, L, cheap):
            yield "ge", "shared_height_"+tag, row
    for tag, row in outside_rows(n, costs):
        yield "ge", "shared_height_"+tag, row


def control(fixture):
    """Recover the inverse moments on the same unaveraged H8 incidences."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    point = contact.pairs.control_point(fixture, sample=sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    costs = cost_table(8)
    ordered = 0
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        parts = rp.rev.am.match_components(I, G, sorted(costs))
        L = tuple(sorted(T[1] for T, _ in parts))
        H2 = dot(z, p)*dot(z, p)/norm
        u = delta/H2
        point[name(L, "inverse")] += delta*u
        total = delta
        for i, (T, nodes) in enumerate(parts):
            C = fixture.inverse([[G[j][k] for k in nodes] for j in nodes], F)
            e = sum((f[j]*c*f[k] for j, row in zip(nodes, C, strict=True)
                     for k, c in zip(nodes, row, strict=True)), F(0))
            assert (e-delta*costs[T]).sign() >= 0
            total += e
            point[name(L, "inverse", T)] += delta*u
            point[name(L, "inverse_energy", T)] += e*u
            point[inv.empty(T)] += delta*u
            point[inv.active(T)] += e*u
            for j, (U, _) in enumerate(parts):
                if i == j:
                    continue
                ordered += 1
                point[inv.pair(T, U)] += e*u
                if T <= U:
                    point[slots.second(L, T, U)] += delta*u
                    point[slots.ball.second(T, U)] += delta*u
        assert total == H2
    array = list(rows(8))
    positive = Counter()
    for kind, tag, row in array:
        value = element_value(row, point, F)
        assert kind == "ge" and value.sign() >= 0, tag
        if value.sign():
            positive[tag.split("_")[2]] += 1
    assert len(vertices) == 41 and ordered and positive
    return dict(rows=len(array), vertices=len(vertices), ordered_pairs=ordered,
                positive_rows=dict(positive), columns_added=0)
