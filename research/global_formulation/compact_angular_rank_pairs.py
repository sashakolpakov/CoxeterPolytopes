"""Measure pairs conditioned on the common ranks and split their remaining energy."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement

from . import compact_angular_rank_parts as rp
from . import compact_angular_strip_transfer as edge
from .compact_angular_model import join, element_value
from .compact_angular_rank_parts import label, name, series
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_rank_pairs.md"
SUPPLEMENTS = (rp.DESCRIPTION, *rp.SUPPLEMENTS, edge.DESCRIPTION, *edge.SUPPLEMENTS,
               "research/global_formulation/compact_angular_rank_parts.py",
               "research/global_formulation/compact_angular_strip_transfer.py")

MAP = dict(pair="pair", pair_count="ordinary_pair", charge="charge",
           retained_forward="retained_forward", retained_reverse="retained_reverse")
SINGLE = dict(pair="copies", pair_count="count", charge="energy",
              retained_forward="axis", retained_reverse="reversed")


def var(L, key, T, U):
    if key in ("pair", "pair_count") and U < T:
        T, U = U, T
    return name(L, key, T, U)


def rest(L, T, U, r):
    return name(L, "outside", *sorted((T, U)), r)


def ordinary(n):
    """Second factorial moments of each rank coefficient of the face series."""
    cells = defaultdict(Counter)
    for mu in series.indices(n):
        col = series.column(n, mu)
        for nu in series.subset_counts(mu):
            p = series.frequencies(n, nu)
            L = tuple(sorted(T[1] for T in p.elements()))
            v = series.scale(mu)*(-1)**(len(mu)-len(nu))
            for T, U in combinations_with_replacement(sorted(+p), 2):
                count = p[T]*(p[U]-int(T == U))
                if count:
                    cells[var(L, "pair_count", T, U)][col] += count*v
    return cells


def edge_totals(n):
    """Credit existing edge sums to their endpoint rank profiles."""
    slots, paired = defaultdict(Counter), defaultdict(Counter)

    def add(a, z, x, y):
        c, T, i, outside = a
        L = tuple(sorted(D[1] for D in edge.parts(a)))
        assert len(L) == c
        slots[L, T, i, "z"][z] += 1
        slots[L, T, i, "x"][x] += 1
        slots[L, T, i, "y"][y] += 1
        for U in outside:
            paired[L, T, U, "z"][z] += 1
            paired[L, T, U, "x"][x] += 1
            paired[L, T, U, "y"][y] += 1
    for _, a, b, z, x, y, _ in edge.channels(n):
        add(a, z, x, y)
        if a != b:
            add(b, z, y, x)
    for (L, T, i, key), used in sorted(slots.items()):
        scalars = {"x": {name(L, "axis", T, i): 1},
                   "y": {name(L, "reversed", T, i): 1},
                   "z": {name(L, "copies", T): 1, name(L, "axis", T, i): -1}}
        yield "eq" if max(L) >= n-2 else "ge", join("slot", label(L), T, i, key), combine(
            (1, scalars[key]), (-1, used))
    for (L, T, U, key), used in sorted(paired.items()):
        x = var(L, "retained_forward", T, U)
        scalars = {"x": {x: 1}, "y": {var(L, "retained_reverse", T, U): 1},
                   "z": {var(L, "pair", T, U): T[1], x: -1}}
        yield "eq" if max(L) >= n-2 else "ge", join("partner", label(L), T, U, key), combine(
            (1, scalars[key]), (-1, used))


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    parent = defaultdict(list)
    counts = ordinary(n)
    price = {r: min(rp.floor_energy(T) for group in rp.scope(n, False).values()
                    for T in group if T[1] == r) for r in range(1, n+1)}

    def add(kind, tag, row):
        clean = {k: v for k, v in row.items() if v}
        assert clean, tag
        rows.append((kind, "rpair_"+tag, clean))

    for L in rp.parts(n):
        c = len(L)
        if c < 2:
            continue
        types = sorted(rp.types(n, L))
        mult = Counter(L)
        for T, U in combinations_with_replacement(types, 2):
            if T[1] == U[1] and mult[T[1]] == 1:
                continue
            tag = join(label(L), T, U)
            pair, ordinary_pair = (var(L, key, T, U) for key in ("pair", "pair_count"))
            add("eq", "series_"+tag, {ordinary_pair: -1, **counts.pop(ordinary_pair)})
            debit = Counter({pair: 1, ordinary_pair: -1})
            debit[var(L, "charge", T, U)] -= 1
            debit[var(L, "charge", U, T)] -= 1
            for r, count in sorted((mult-Counter((T[1], U[1]))).items()):
                key = rest(L, T, U, r)
                columns.append(key)
                debit[key] -= 1
                add("ge", join("rest", tag, r), {key: 1, ordinary_pair: -count*price[r]})
            add("eq", "energy_"+tag, debit)

        for T in types:
            others = [U for U in types if T[1] != U[1] or mult[T[1]] > 1]
            inbound = Counter({name(L, "copies", T): 1, name(L, "energy", T): -1,
                               name(L, "count", T): -1})
            for U in others:
                inbound[var(L, "charge", U, T)] -= 1
                for key, p in MAP.items():
                    if T > U and key in ("pair", "pair_count"):
                        continue
                    col = var(L, key, T, U)
                    columns.append(col)
                    parent[join(p, c, T, U)].append(col)
                e, d, x, y = (var(L, k, T, U) for k in
                              ("charge", "pair_count", "retained_forward", "retained_reverse"))
                tag = join(label(L), T, U)
                add("ge", "base_"+tag, {e: 1, d: -rp.floor_energy(T)})
                add("ge", "reverse_"+tag, {y: 1, d: -T[1]*rp.RHO})
                if T[1] == 1:
                    add("eq", "axis_"+tag, {x: 1, e: -1})
                else:
                    I = tuple(range(T[1]))
                    lo, b = rp.lower(T, I)
                    hi = rp.perspective.spectral(T, I)[1]
                    add("ge", "lo_"+tag, {x: 1, e: -lo, d: -b})
                    add("ge", "hi_"+tag, {x: -1, e: hi})
            add("eq", join("inbound", label(L), T), inbound)
            for s, k in sorted((mult-Counter([T[1]])).items()):
                same = [U for U in others if U[1] == s]
                for key, moment in SINGLE.items():
                    expr = {var(L, key, T, U): 1 for U in same}
                    if moment in ("axis", "reversed"):
                        expr.update({name(L, moment, T, i): -k for i in range(T[1])})
                    else:
                        expr[name(L, moment, T)] = -k
                    add("eq", join("sum", label(L), T, s, key), expr)
                for r in sorted(mult-Counter([T[1], s])):
                    m = k-int(r == s)
                    expr = {rest(L, T, U, r): 1 for U in same}
                    expr.update({var(L, "charge", V, T): -m for V in others if V[1] == r})
                    add("eq", join("triple", label(L), T, s, r), expr)
    assert not counts
    for old, splits in sorted(parent.items()):
        add("eq", "recover_"+old, {old: -1, **{k: 1 for k in splits}})
    for kind, tag, row in edge_totals(n):
        add(kind, "shared_"+tag, row)
    assert len(columns) == len(set(columns))
    return columns, rows


def control_point(fixture, sample=None):
    if sample is None:
        sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    point = rp.control_point(fixture, sample=sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    allowed = sorted({T for group in rp.scope(8, False).values() for T in group})
    incidence = defaultdict(list)
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        pieces = rp.rev.am.match_components(I, G, allowed)
        L = tuple(sorted(T[1] for T, _ in pieces))
        H = -dot(z, p)
        H2 = H*H/norm
        energies, axes = [], []
        for T, nodes in pieces:
            C = fixture.inverse([[G[i][j] for j in nodes] for i in nodes], F)
            v = [sum((a*f[j] for a, j in zip(row, nodes, strict=True)), F(0)) for row in C]
            energies.append(sum((a*f[j] for a, j in zip(v, nodes, strict=True)), F(0)))
            axes.append([a*a/C[i][i] for i, a in enumerate(v)])
        assert delta + sum(energies, F(0)) == H2
        for h, (T, nodes) in enumerate(pieces):
            outside = tuple(sorted(U for j, (U, _) in enumerate(pieces) if j != h))
            for i, node in enumerate(nodes):
                J = tuple(sorted(set(I)-{node}))
                x = axes[h][i]
                incidence[J].append(((len(L), T, i, outside), L, H2-x, x))
            for k, (U, _) in enumerate(pieces):
                if k == h:
                    continue
                point[var(L, "charge", T, U)] += energies[h]
                point[var(L, "retained_forward", T, U)] += sum(axes[h], F(0))
                if T <= U:
                    point[var(L, "pair", T, U)] += H2
                    point[var(L, "pair_count", T, U)] += delta
                    for j, (V, _) in enumerate(pieces):
                        if j != h and j != k:
                            point[rest(L, T, U, V[1])] += energies[j]
    channels = {(a, b): (z, x, y) for _, a, b, z, x, y, _ in edge.channels(8)}
    for ends in incidence.values():
        (a, K, Z, X), (b, L, W, Y) = sorted(ends, key=lambda t: t[0])
        assert Z == W and Z.sign() > 0
        for (c, T, i, outside), ranks, opposite in ((a, K, Y), (b, L, X)):
            for U in outside:
                point[var(ranks, "retained_reverse", T, U)] += opposite
        if max(K+L) >= 6:
            zz, xx, yy = channels[a, b]
            point[zz] += Z+W if a == b else Z
            point[xx] += X
            point[yy] += Y
    assert len(incidence) == 164
    return point


def control(fixture):
    sample = fixture.example()
    F = sample[0]
    point = control_point(fixture, sample=sample)
    columns, rows = extension(8)
    assert all(point[v].sign() >= 0 for v in columns)
    for kind, tag, row in rows:
        sign = element_value(row, point, F).sign()
        assert sign == 0 or (kind == "ge" and sign > 0), tag
    return dict(vertices=41, edges=164, rows=len(rows), variables=len(columns),
                nonzero_columns=sum(bool(point[v].sign()) for v in columns))
