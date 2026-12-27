"""Apply the common inradius bound before averaging over rank partitions."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import compact_angular_rank_pairs as pairs
from . import compact_angular_transport_pairs as inv
from .compact_angular_rank_pairs import element_value, join, label, name, rp, var

DESCRIPTION = "research/global_formulation/compact_angular_contact_moments.md"
SUPPLEMENTS = (pairs.DESCRIPTION, *pairs.SUPPLEMENTS, inv.DESCRIPTION, *inv.SUPPLEMENTS,
               "research/global_formulation/compact_angular_contact_floor.md",
               "research/global_formulation/compact_angular_rank_pairs.py",
               "research/global_formulation/compact_angular_transport_pairs.py",
               "research/global_formulation/compact_inradius_moments.md")


def floor(n):
    assert n in (8, 9, 10)
    return Q(1, 232 if n == 8 else 70)


def extension(n):
    rho = floor(n)
    columns, rows = [], []
    mode = rp.scope(n, False)
    types = sorted({T for group in mode.values() for T in group})
    cost = {T: rho*max(T[1]**2, rp.floor_energy(T)/rp.RHO) for T in types}
    cheap = {r: min(cost[T] for T in types if T[1] == r) for r in range(1, n+1)}
    totals = defaultdict(Counter)
    counts = defaultdict(Counter)

    def add(tag, row, eq=False):
        clean = {v: a for v, a in row.items() if a}
        assert clean
        rows.append(("eq" if eq else "ge", "contact_ball_"+tag, clean))

    def moment(tag, mass, ordinary, second, factor):
        add("cap_"+tag, {ordinary: 1, second: -factor})
        for j in range(1, 8):
            t = Q(j, 8)
            add(join("square", tag, j), {second: 1, ordinary: -2*t, mass: t*t})

    for L in rp.parts(n):
        local, mult = rp.types(n, L), Counter(L)
        b = 1+sum(cheap[r] for r in L)
        m, d, z = (name(L, key) for key in ("mass", "ordinary", "inverse"))
        columns.append(z)
        totals[inv.tm.THETA][z] += 1
        moment(label(L), m, d, z, b)
        budget = Counter({d: -1, z: 1})
        for r, a in mult.items():
            add(join("multiplicity", label(L), r),
                {z: -a, **{name(L, "inverse", T): 1 for T in local if T[1] == r}}, True)
        for T in local:
            tag = join(label(L), T)
            M, D, E, Z, R = (name(L, key, T) for key in
                             ("copies", "count", "energy", "inverse", "inverse_energy"))
            columns.extend((Z, R))
            totals[inv.empty(T)][Z] += 1
            totals[inv.active(T)][R] += 1
            counts[len(L), T][D] += 1
            budget[R] += 1
            a = cost[T]
            B = b-cheap[T[1]]+a
            moment(tag, M, D, Z, B)
            add("energy_"+tag, {E: 1, D: -a})
            add("lower_"+tag, {R: 1, Z: -a})
            add("upper_"+tag, {E: 1, D: -a, R: -B, Z: B*a})
            h = B-a
            add("outside_"+tag, {D: 1, R: -1, Z: -h})
            add("outside_upper_"+tag, {M: 1, E: -1, D: -h-B, R: B, Z: B*h})
            for i in range(T[1]):
                add(join("opposite", tag, i), {name(L, "reversed", T, i): 1, D: -rho})
                if T[1] == 1:
                    continue
                rate, off = rp.lower(T, (i,))
                x = name(L, "axis", T, i)
                add(join("forward", tag, i), {x: 1, E: -rate, D: -off*rho/rp.RHO})
                loss = sum(cost[V] for V in rp.rev.split(T, i))
                add(join("retained", tag, i), {E: 1, x: -1, D: -loss})
        add("budget_"+label(L), budget, True)

        for T, U in combinations_with_replacement(local, 2):
            if T[1] == U[1] and mult[T[1]] == 1:
                continue
            D = var(L, "pair_count", T, U)
            for X, Y in (((T, U), (U, T)) if T != U else ((T, U),)):
                tag = join(label(L), X, Y)
                e = var(L, "charge", X, Y)
                add("debit_"+tag, {e: 1, D: -cost[X]})
                add("reverse_"+tag, {var(L, "retained_reverse", X, Y): 1, D: -X[1]*rho})
                if X[1] > 1:
                    rate, off = rp.lower(X, tuple(range(X[1])))
                    add("axes_"+tag, {var(L, "retained_forward", X, Y): 1,
                                      e: -rate, D: -off*rho/rp.RHO})
            for r, k in (mult-Counter((T[1], U[1]))).items():
                add(join("residual", label(L), T, U, r),
                    {pairs.rest(L, T, U, r): 1, D: -k*cheap[r]})

    for target, terms in sorted(totals.items()):
        add("recover_"+target, {target: -1, **terms}, True)
    for (c, T), terms in sorted(counts.items()):
        if T == rp.BIG:
            continue
        for i, j in inv.tm.entries(T):
            add(join("wall", c, T, i, j), {join("wall", c, T, i, j): 1,
                                           **{v: -rho*a for v, a in terms.items()}})
    for T in types:
        if T != rp.BIG:
            for i, j in inv.tm.entries(T):
                add(join("ratio", T, i, j), {inv.tm.moment(T, i, j): 1, inv.empty(T): -rho})
    assert len(columns) == len(set(columns))
    return columns, rows


def control(fixture):
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    point = pairs.control_point(fixture, sample=sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert all((x*x/2-floor(8)*delta).sign() >= 0 for x in f)
    allowed = sorted({T for group in rp.scope(8, False).values() for T in group})
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        pieces = rp.rev.am.match_components(I, G, allowed)
        L = tuple(sorted(T[1] for T, _ in pieces))
        H = -dot(z, p)
        u = delta*norm/(H*H)
        point[inv.tm.THETA] += delta*u
        point[name(L, "inverse")] += delta*u
        for T, nodes in pieces:
            C = fixture.inverse([[G[i][j] for j in nodes] for i in nodes], F)
            e = sum((x*f[nodes[i]]*f[nodes[j]]
                     for i, row in enumerate(C) for j, x in enumerate(row)), F(0))
            point[name(L, "inverse", T)] += delta*u
            point[name(L, "inverse_energy", T)] += e*u
            point[inv.empty(T)] += delta*u
            point[inv.active(T)] += e*u
            if T != rp.BIG:
                for i, j in inv.tm.entries(T):
                    w = f[nodes[i]]*f[nodes[j]]/2
                    point[join("wall", len(L), T, i, j)] += w
                    point[inv.tm.moment(T, i, j)] += w*u
    columns, rows = extension(8)
    assert all(point[v].sign() >= 0 for v in columns)
    for kind, tag, row in rows:
        sign = element_value(row, point, F).sign()
        assert sign == 0 or (kind == "ge" and sign > 0), tag
    return dict(vertices=len(vertices), variables=len(columns), rows=len(rows),
                nonzero_columns=sum(bool(point[v].sign()) for v in columns),
                control_floor=floor(8), target_floor=floor(9))
