"""Inverse vertex heights at both ends of an edge with marked retaining walls."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import ceil

from . import compact_angular_contact_moments as contact
from . import compact_angular_inradius as ball
from .compact_angular_rank_pairs import element_value, join, label, name, rp, var
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_inverse_slots.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    contact.DESCRIPTION, *contact.SUPPLEMENTS, ball.DESCRIPTION, *ball.SUPPLEMENTS,
    "research/global_formulation/compact_angular_inradius.py",
    "research/global_formulation/compact_angular_contact_moments.py",
    "research/global_formulation/compact_angular_transport_moments.md",
    "research/global_formulation/compact_angular_model.md",
    "scripts/check_compact_wall_example.py")))


def second(L, T, U):
    return name(L, "inverse_pair", *sorted((T, U)))


def opposite(L, T, i):
    return name(L, "inverse_opposite", T, i)


def outside(L, T, U):
    return name(L, "inverse_outside", T, U)


def slopes(factor):
    """Four prices on the interval for delta/H², plus two small-ratio prices."""
    m = ceil(4*factor)
    out = {Q(j, m) for j in range(1, 5)}
    if 8 <= factor <= 20:
        out.update((Q(1, 20), Q(1, 12)))
    return sorted(out)


def extension(n):
    rho = contact.floor(n)
    types = sorted({T for group in rp.scope(n, False).values() for T in group})
    cost = {T: rho*max(T[1]**2, rp.floor_energy(T)/rp.RHO) for T in types}
    cheap = {r: min(cost[T] for T in types if T[1] == r) for r in range(1, n+1)}
    columns, rows = [], []
    recovered = defaultdict(Counter)
    retained_rank = defaultdict(Counter)
    retained_type = defaultdict(Counter)
    old_prices = {Q(j, 8) for j in range(1, 8)}

    def add(tag, expr, eq=False):
        clean = {v: a for v, a in expr.items() if a}
        assert clean, tag
        rows.append(("eq" if eq else "ge", "inverse_slot_"+tag, clean))

    def square(tag, M, D, Z, factor, old=False):
        # D and M are linear forms. For an opposite observation M includes
        # the loss of the forward axis and the gain of the reverse axis.
        if not old:
            add("cap_"+tag, combine((1, D), (-factor, {Z: 1})))
        for j, t in enumerate(slopes(factor)):
            if old and t in old_prices:
                continue
            add(join("square", tag, j), combine((1, {Z: 1}), (-2*t, D), (t*t, M)))

    def edge(tag, M, D, Z, X, Y, W, r, b, back):
        columns.append(W)
        square(tag, {M: r, X: -1, Y: 1}, {D: r}, W, back)
        # Both squared axes are >= rho*delta. The reciprocal difference
        # uses the product of the two inverse ratios on this very edge.
        price = b*back
        add("rise_"+tag, {X: 1, D: -r*rho, W: -price, Z: r*price})
        add("fall_"+tag, {Y: 1, D: -r*rho, W: price, Z: -r*price})

    for L in rp.parts(n):
        local = sorted(rp.types(n, L))
        mult = Counter(L)
        b = 1+sum(cheap[r] for r in L)
        square(label(L), {name(L, "mass"): 1}, {name(L, "ordinary"): 1},
               name(L, "inverse"), b, True)
        for T, U in combinations_with_replacement(local, 2):
            if T[1] == U[1] and mult[T[1]] == 1:
                continue
            z = second(L, T, U)
            columns.append(z)
            recovered[ball.second(T, U)][z] += 1
            factor = b + cost[T]-cheap[T[1]] + cost[U]-cheap[U[1]]
            square(join("pair", label(L), T, U), {var(L, "pair", T, U): 1},
                   {var(L, "pair_count", T, U): 1}, z, factor)

        for T in local:
            r = T[1]
            tag = join(label(L), T)
            M, D, Z = (name(L, key, T) for key in ("copies", "count", "inverse"))
            factor = b-cheap[r]+cost[T]
            square(tag, {M: 1}, {D: 1}, Z, factor, True)
            back = []
            for i in range(r):
                split = rp.rev.split(T, i)
                back.append(b-cheap[r]+sum(cost[V] for V in split)+rho)
                w = opposite(L, T, i)
                edge(join("axis", tag, i), M, D, Z, name(L, "axis", T, i),
                     name(L, "reversed", T, i), w, 1, factor, back[-1])
                row = retained_rank[rp.residue(L, T, i)]
                row[w] += 1
                row[Z] -= 1
                for U in split:
                    retained_type[U][w] += 1
                    retained_type[U][Z] -= 1

            for s, k in sorted((mult-Counter([r])).items()):
                old = Counter({Z: -k})
                other = Counter({opposite(L, T, i): -k for i in range(r)})
                for U in local:
                    if U[1] != s:
                        continue
                    z, w = second(L, T, U), outside(L, T, U)
                    bump = cost[U]-cheap[s]
                    edge(join("outside", tag, U), var(L, "pair", T, U),
                         var(L, "pair_count", T, U), z,
                         var(L, "retained_forward", T, U), var(L, "retained_reverse", T, U),
                         w, r, factor+bump, min(back)+bump)
                    old[z] += 1
                    other[w] += 1
                    retained_type[U][w] += 1
                    retained_type[U][z] -= r
                add(join("partners", tag, s), old, True)
                add(join("reversed_partners", tag, s), other, True)

    for target, row in sorted(recovered.items()):
        add("recover_"+target, {target: -1, **row}, True)
    for R, row in sorted(retained_rank.items()):
        add(join("residue", label(R)), row, True)
    for U, row in sorted(retained_type.items()):
        add(join("type", U), row, True)
    assert set(recovered) == {ball.second(T, U) for T in types for U in types if T[1]+U[1] <= n}
    assert len(columns) == len(set(columns))
    assert len(rows) == len({tag for _, tag, _ in rows})
    return columns, rows


def control(fixture):
    """Use the actual opposite vertex on each of the 164 edges, before averaging."""
    sample = fixture.example()
    F, _, dot, _, G, vertices, rays, norms, _ = sample
    point = contact.pairs.control_point(fixture, sample=sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    allowed = sorted({T for group in rp.scope(8, False).values() for T in group})
    directions = defaultdict(list)
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        pieces = rp.rev.am.match_components(I, G, allowed)
        L = tuple(sorted(T[1] for T, _ in pieces))
        H = -dot(z, p)
        assert H.sign() > 0
        Z = delta*delta*norm/(H*H)
        point[name(L, "inverse")] += Z
        for a, (T, nodes) in enumerate(pieces):
            point[name(L, "inverse", T)] += Z
            others = tuple(U for j, (U, _) in enumerate(pieces) if a != j)
            for U in others:
                if T <= U:
                    point[second(L, T, U)] += Z
                    point[ball.second(T, U)] += Z
            for i, node in enumerate(nodes):
                J = tuple(sorted(set(I)-{node}))
                directions[J].append((Z, L, T, i, others))
    assert len(vertices) == 41 and len(directions) == 164
    for ends in directions.values():
        assert len(ends) == 2
        for j, (_, L, T, i, others) in enumerate(ends):
            W = ends[1-j][0]
            point[opposite(L, T, i)] += W
            for U in others:
                point[outside(L, T, U)] += W
    columns, rows = extension(8)
    assert all(point[v].sign() >= 0 for v in columns)
    for kind, tag, row in rows:
        sign = element_value(row, point, F).sign()
        assert sign == 0 or (kind == "ge" and sign > 0), tag
    return dict(vertices=len(vertices), edges=len(directions), variables=len(columns),
                rows=len(rows), nonzero_columns=sum(bool(point[v].sign()) for v in columns))
