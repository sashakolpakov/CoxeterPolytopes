"""One common edge table by retained ranks, shared branches and endpoint roots."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product

from . import compact_angular_contact_moments as contact
from . import compact_angular_conjugates as alg
from . import compact_angular_legs as leg
from . import compact_angular_matching as mat
from . import compact_angular_native as native
from .compact_angular_model import BIG, down, element_value, join, root
from .compact_angular_rank_pairs import combine, name, rp, var

DESCRIPTION = "research/global_formulation/compact_angular_rank_exchange.md"
SUPPLEMENTS = (contact.DESCRIPTION, *contact.SUPPLEMENTS, native.DESCRIPTION, *native.SUPPLEMENTS,
               "research/global_formulation/compact_endpoint_reach.py",
               *("research/global_formulation/compact_angular_"+file for file in (
                   "contact_moments.py", "native.py", "conjugates.py", "legs.py", "matching.py",
                   "incidence.py", "extension.py", "branches.py", "curvature.py",
                   "conjugates.md", "matching.md", "endpoint_prices.md", "strips.md",
                   "affine.md", "common.py", "strips.py")))
# A 7 means any label >= 7, represented by a lower contact. A 0 means disjoint.
CONTACT = {**alg.C, 7: alg.vec(Q(9, 10)), 0: alg.ONE}
CLASSES = {"light": (2, 3), "heavy": (4, 5, 6, 7), "dot": (0,)}


@lru_cache(None)
def options(t):
    T, i = t
    if T == BIG:
        return tuple((alg.recip(alg.sub(alg.ONE, leg.square(CONTACT[m]))),
                      ((("A", 1), 0, m),), m == 7) for m in (5, 6, 7))
    branches = []
    for U, links in alg.strip.branch.profiles(T, (0,), (i,)):
        (_, j, m), = links
        branches.append((U, j, m))
    assert tuple(sorted(u for u, _, _ in branches)) == rp.rev.split(T, i)
    return ((alg.diagonal(t), tuple(branches), False),)


@lru_cache(None)
def overlaps(X, Y):
    """All partial matchings, with the exact mixed inverse entry for each."""
    if not X or not Y:
        return (((), alg.ZERO),)
    T, i, m = X[0]
    out = set(overlaps(X[1:], Y))
    for k, (U, j, h) in enumerate(Y):
        if U != T:
            continue
        A = alg.mark.labels(T)
        D = alg.dual(A)
        for p in alg.strip.branch.isos(A)[1]:
            # For a shared I2 branch the internal bond is exactly five.
            q = alg.prod(alg.prod(CONTACT[m], CONTACT[h]), D[i][p[j]])
            for S, c in overlaps(X[1:], Y[:k]+Y[k+1:]):
                out.add((tuple(sorted((T,)+S)), alg.add(c, q)))
    return tuple(sorted(out))


def detached_affine(m, X):
    """The opposite wall is attached at the root only."""
    bonds = [h for _, _, h in X]
    return (m == 6 and 3 in bonds or
            m == 3 and 6 in bonds or
            m == 4 and (4 in bonds or bonds.count(3) >= 2))


@lru_cache(None)
def estimates(t, u):
    """Minimum cosh, rounded down, indexed by the multiset of common branches."""
    out = defaultdict(dict)
    for (a, X, tail), (b, Y, other_tail) in product(options(t), options(u)):
        ab = alg.prod(a, b)
        for S, q in overlaps(X, Y):
            for kind, labels in CLASSES.items():
                for m in labels:
                    if t[0] == u[0] == native.A1 and m != 0:
                        continue
                    if m in (2, 3) and t[0][0] in "ADE" and u[0][0] in "ADE":
                        continue
                    if not S and (detached_affine(m, X) or detached_affine(m, Y)):
                        continue
                    h = alg.add(q, CONTACT[m])
                    if h == alg.ZERO:
                        continue
                    w = alg.prod(ab, leg.square(h))
                    if m not in (0, 7) and not tail and not other_tail and alg.rational(w, 1) <= 0:
                        continue
                    c = max(Q(1), down(root(leg.enclosure(w)[0])))
                    out[S][kind] = min(c, out[S].get(kind, c))
                    # Contacts of subsequent labels are no smaller.
                    break
    return {s: out[s] for s in sorted(out)}


@lru_cache(None)
def slots(n):
    reps = mat.ex.representatives(n)
    result = defaultdict(lambda: defaultdict(list))
    for L in rp.parts(n):
        for T in rp.types(n, L):
            for i, j in reps[T].items():
                R = rp.residue(L, T, i)
                result[R][T, j].append((L, i))
    for row in result.values():
        assert all(len({L for L, _ in v}) == 1 for v in row.values())
    return {R: dict(sorted(row.items())) for R, row in sorted(result.items())}


def channels(n):
    """Untouched branches are represented only by their ranks."""
    for R, roots in slots(n).items():
        for t, u in combinations_with_replacement(roots, 2):
            A, B = Counter(rp.rev.split(*t)), Counter(rp.rev.split(*u))
            for S, lengths in estimates(t, u).items():
                shared = Counter(S)
                assert shared <= A and shared <= B
                forced = A+B-shared
                used = Counter(T[1] for T in forced.elements())
                if used <= Counter(R):
                    yield (R, t, u, S), lengths, forced, Counter(R)-used


@lru_cache(None)
def axis_floor(t):
    T, i = t
    if T == BIG:
        c = (1+root(5))/4
        return down((1+c)/(1-c))
    lo, hi = rp.cert.Cpair(T)
    return down(sum(lo[i])**2/hi[i][i])


@lru_cache(None)
def branch_rates(t):
    """Minimum coefficient on the energy of each branch type."""
    diagonal, branches, _ = options(t)[0]
    a = leg.enclosure(diagonal)[0]
    rates = {}
    for T, k, m in branches:
        C = alg.dual(alg.mark.labels(T))
        ratio = min(leg.enclosure(alg.div(alg.prod(x, y), C[i][j]))[0]
                    for i, x in enumerate(C[k]) for j, y in enumerate(C[k]))
        rate = down(a*leg.enclosure(leg.square(CONTACT[m]))[0]*ratio)
        assert rate > 0
        rates[T] = min(rate, rates.get(T, rate))
    return a, rates


def bucket(k):
    m = k[1][0][1]
    return "dot" if m == mat.ex.core.DOT else "light" if m in (2, 3) else "heavy"


def price(c, a, b):
    return down((root((a-b)**2+4*a*b*c*c)-a-b)/2)


def extension(n):
    assert n in (8, 9, 10)
    rho = contact.floor(n)
    cost = {T: max(Q(T[1]**2), rp.floor_energy(T)/rp.RHO)
            for group in rp.scope(n, False).values() for T in group}
    cheap = {r: min(c for T, c in cost.items() if T[1] == r) for r in range(1, n+1)}
    columns, rows = [], []
    balances, charges, groups = (defaultdict(Counter) for _ in range(3))
    large = defaultdict(Counter)
    index = slots(n)

    def emit(kind, tag, row):
        clean = {k: v for k, v in row.items() if v}
        if clean:
            rows.append((kind, "edge_rank_"+tag, clean))

    def receive(R, t, u, forced, z, d, x, y):
        T, i = t
        L = index[R][t][0][0]
        other = index[R][u][0][0]
        if max(L+other) >= n-2:
            large[R, t, u, "z"].update(z.values())
            large[R, t, u, "x"][x] += 1
            large[R, t, u, "y"][y] += 1
        if T == u[0] == native.A1:
            assert t == u and set(z) == {"dot"}
            for key, column in (("z", z["dot"]), ("d", d), ("x", x)):
                emit("eq", join("native", rp.label(L), key),
                     {native.var(L, key): 1, column: -1})
        for kind, variable in z.items():
            balances[R, t, "z"][variable] += 1
            groups[t, kind][variable] += 1
        for kind, variable in (("x", x), ("y", y), ("d", d)):
            balances[R, t, kind][variable] += 1
        outside = forced-Counter(rp.rev.split(T, i))
        for U, k in outside.items():
            for kind, values in (("z", z.values()), ("x", [x]), ("y", [y]), ("d", [d])):
                for v in values:
                    charges[L, T, U, kind][v] += k

    for j, ((R, t, u, S), lengths, forced, spare) in enumerate(channels(n)):
        z = {kind: join("rx", kind, j) for kind in lengths}
        x, y, d = (join("rx", key, j) for key in ("x", "y", "d"))
        columns.extend([*z.values(), x, d])
        if t == u:
            y = x
        else:
            columns.append(y)
        receive(R, t, u, forced, z, d, x, y)
        if t != u:
            receive(R, u, t, forced, z, d, y, x)
        level = 1+rho*(sum(cost[T] for T in forced.elements())+sum(cheap[r] for r in spare.elements()))
        emit("ge", join(j, "common"), {**dict.fromkeys(z.values(), 1), d: -down(level)})
        emit("ge", join(j, "left"), {x: 1, d: -down(rho*axis_floor(t))})
        if t != u:
            emit("ge", join(j, "right"), {y: 1, d: -down(rho*axis_floor(u))})
        for a, b in (((1, 1),) if t == u else ((1, 1), (1, 4), (4, 1))):
            row = Counter({v: -price(lengths[k], a, b) for k, v in z.items()})
            row[x] += a
            row[y] += b
            if any(v < 0 for v in row.values()):
                emit("ge", join(j, "length", a, b), row)
        if not spare:
            # Every component of the edge is met at one or both roots.
            alpha, left = branch_rates(t)
            beta, right = branch_rates(u)
            rates = ([left[T] for T in (forced-Counter(rp.rev.split(*u))).elements()] +
                     [right[T] for T in (forced-Counter(rp.rev.split(*t))).elements()] +
                     [left[T]+right[T] for T in S])
            assert len(rates) == len(R)
            g = min(rates)
            row = Counter(dict.fromkeys(z.values(), -g))
            row[x] += 1
            row[y] += 1
            row[d] += g-down(rho*(alpha+beta))
            emit("ge", join(j, "reached"), row)

    reps = mat.ex.representatives(n)

    def recover(a, b, z, x, y):
        _, T, i, outside = a
        _, U, j, _ = b
        t, u = (T, reps[T][i]), (U, reps[U][j])
        R = tuple(sorted(D[1] for D in outside+rp.rev.split(T, i)))
        for key, v in (("z", z), ("x", x), ("y", y)):
            large[R, t, u, key][v] -= 1

    for _, a, b, z, x, y, _ in contact.pairs.edge.channels(n):
        recover(a, b, z, x, y)
        if a != b:
            recover(b, a, z, y, x)
    for (R, t, u, key), row in sorted(large.items()):
        emit("eq", join("strip", rp.label(R), *t, *u, key), row)

    for R, roots in index.items():
        for t, offers in roots.items():
            T, i = t
            L = offers[0][0]
            marks = [j for _, j in offers]
            x = dict.fromkeys((name(L, "axis", T, j) for j in marks), 1)
            y = dict.fromkeys((name(L, "reversed", T, j) for j in marks), 1)
            d = {name(L, "count", T): len(marks)}
            z = combine((len(marks), {name(L, "copies", T): 1}), (-1, x))
            for key, rhs in (("x", x), ("y", y), ("z", z), ("d", d)):
                emit("eq", join("margin", rp.label(R), T, i, key),
                     combine((1, rhs), (-1, balances[R, t, key])))

    for (L, T, U, key), used in sorted(charges.items()):
        x = var(L, "retained_forward", T, U)
        rhs = {"z": {var(L, "pair", T, U): T[1], x: -1},
               "x": {x: 1}, "y": {var(L, "retained_reverse", T, U): 1},
               "d": {var(L, "pair_count", T, U): T[1]}}[key]
        emit("ge", join("outside", rp.label(L), T, U, key),
             combine((1, rhs), (-1, used)))

    labels = {k: i for i, k in enumerate(mat.ex.template_list())}
    for k, ends in mat.indices(n).items():
        for t in ends:
            groups[t, bucket(k)]["cellz_"+mat.name(labels[k], *t)] -= 1
    for ((T, i), kind), row in sorted(groups.items()):
        emit("eq", join("class", T, i, kind), row)
    assert len(columns) == len(set(columns))
    return columns, rows


def control(fixture):
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    point = contact.pairs.control_point(fixture, sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, wall) for wall in walls]
    reps = mat.ex.representatives(8)
    labels = {k: i for i, k in enumerate(mat.ex.template_list())}
    templates = {(p, i): k for p, i, q, k in mat.ex.sample_templates(G, vertices)}
    allowed_cells = mat.indices(8)
    ids = {key: j for j, (key, *_) in enumerate(channels(8))}
    incidence = defaultdict(list)
    allowed = sorted(reps)
    for p, V in enumerate(vertices):
        a = dot(z, rays[p])
        H = a*a/norms[p]
        for T, nodes in rp.rev.am.match_components(V, G, allowed):
            C = fixture.inverse([[G[i][j] for j in nodes] for i in nodes], F)
            for i, h in enumerate(nodes):
                v = sum((u*f[j] for u, j in zip(C[i], nodes, strict=True)), F(0))
                x = v*v/C[i][i]
                t = T, reps[T][i]
                k = templates[p, h]
                assert t in allowed_cells[k]
                point["cellz_"+mat.name(labels[k], *t)] += H-x
                incidence[tuple(sorted(set(V)-{h}))].append(
                    (t, frozenset(nodes)-{h}, H-x, x, bucket(k)))
    coverage = Counter()
    for J, ends in incidence.items():
        (t, A, Z, X, kind), (u, B, W, Y, other) = sorted(ends, key=lambda e: e[0])
        assert kind == other and Z == W
        R = tuple(sorted(T[1] for T, _ in rp.rev.am.match_components(J, G, allowed)))
        S = tuple(sorted(T for T, _ in rp.rev.am.match_components(sorted(A & B), G, allowed))) if A & B else ()
        j = ids[R, t, u, S]
        point[join("rx", kind, j)] += Z*(2 if t == u else 1)
        point[join("rx", "d", j)] += delta*(2 if t == u else 1)
        point[join("rx", "x", j)] += X
        point[join("rx", "x" if t == u else "y", j)] += Y
        if t[0] == u[0] == native.A1:
            L = (1,)+R
            point[native.var(L, "z")] += Z+W
            point[native.var(L, "x")] += X+Y
            point[native.var(L, "d")] += 2*delta
        coverage[kind] += 1
        coverage["shared"] += int(bool(S))
    cols, rows = extension(8)
    assert len(incidence) == 164 and all(point[k].sign() >= 0 for k in cols)
    assert {k for k in point if k.startswith("rx_")} <= set(cols)
    for kind, tag, row in rows:
        sign = element_value(row, point, F).sign()
        assert sign == 0 or kind == "ge" and sign > 0, tag
    return dict(vertices=41, edges=164, rows=len(rows), variables=len(cols),
                channels=len(ids), tested=dict(coverage))
