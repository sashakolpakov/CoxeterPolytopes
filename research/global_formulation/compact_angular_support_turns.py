"""Transport the same polygon turns and widths to the supporting faces."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

from . import compact_angular_unequal as unequal
from . import compact_angular_walk_capacity as cap
from .compact_all_vertices import bracket
from .compact_angular_walk_capacity import am, combine, compact_incenter_example, join, walks

DESCRIPTION = "research/global_formulation/compact_angular_support_turns.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    cap.DESCRIPTION, *cap.SUPPLEMENTS, unequal.DESCRIPTION, unequal.sizes.DESCRIPTION,
    am.DESCRIPTION, am.cert.DESCRIPTION,
    "research/global_formulation/compact_angular_marked_turns.md",
    "research/global_formulation/compact_angular_walk_capacity.py",
    "research/global_formulation/compact_angular_unequal.py",
    "research/global_formulation/compact_angular_sizes.py",
    "research/global_formulation/compact_angular_incidence.py",
    "research/global_formulation/compact_angular_dual.py",
    "research/global_formulation/compact_angular_model.py",
    "research/global_formulation/compact_angular_signs.py",
    "research/global_formulation/compact_all_vertices.py",
    "research/global_formulation/compact_distances.py",
    "research/global_formulation/data.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "data/known_examples/bugaenko_compact_h8.json",
)))
BUCKETS = range(5)
SIZES = (3, 4, 5)
FIELDS = ("z", "angle", "width")
TANGENTS = (Q(1, 2), Q(2, 3), Q(3, 4), Q(1), Q(5, 4), Q(7, 4), Q(5, 2), Q(4))


def bucket(key):
    """Only the recorded size key is used, even at a rounding boundary."""
    _, _, path, decile = key
    return 0 if not path else 1+sum(decile >= t for t in (5, 7, 8))


def cell(m, j, b, field):
    return join("support_turn", m, j, b, field)


def supplies(n):
    """Lower and upper masses of internal corners surviving each support size."""
    lower, upper = defaultdict(Counter), defaultdict(Counter)

    def credit(k, counts, lo, hi):
        for b, times in counts.items():
            for table, block in ((lower, lo), (upper, hi)):
                dest = table[n-k, b]
                for name, value in block.items():
                    dest[name] += times*value

    for c, types in am.scope(n, False).items():
        for T in types:
            pairs = {(i, j): bucket(unequal.sizes.category(c, T, i, j)[0])
                     for i, j in combinations(range(T[1]), 2)}
            if not pairs:
                continue
            for J, lo, hi in cap.supports(c, T):
                kept = Counter(b for (i, j), b in pairs.items() if i not in J and j not in J)
                credit(len(J), kept, lo, hi)
            full = Counter(pairs.values())
            for U in types:
                if am.types_together(n, c, U, T):
                    for k, form in cap.transport(c, U, T).items():
                        credit(k, full, form, form)
    return lower, upper


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    dims = range(2, n+1)
    keys = defaultdict(list)
    ceiling = {b: Q() for b in BUCKETS}
    for key in sorted(unequal.categories(n)[0]):
        keys[bucket(key)].append(key)
    for *_, key, lo, hi in unequal.corners(n):
        b = bucket(key)
        assert b > 0 and 0 < lo <= hi <= 1
        ceiling[b] = max(ceiling[b], hi)
    assert all(keys[b] for b in BUCKETS)

    def put(kind, label, *terms):
        row = combine(*terms)
        assert row
        rows.append((kind, "support_turn_"+label, row))

    def total(ms, js, bs, field):
        return {cell(m, j, b, field): 1 for m, j, b in product(ms, js, bs)}

    def old(b, j, field):
        return {join("size_"+field, j, *key): 1 for key in keys[b]}

    for b in BUCKETS:
        k = ceiling[b]
        angle = Q(1, 4)+am.excess(k, True)/2
        floor = am.down((1-k)/(1+k))
        for j in SIZES:
            for field in FIELDS:
                put("eq", join("parent", j, b, field), (1, total(dims, (j,), (b,), field)),
                    (-1, old(b, j, field)))
            if j < 5:
                tag = "ordinary_tri" if j == 3 else "ordinary_quad"
                put("eq", join("empty", j, b), (1, {cell(n, j, b, "z"): 1}),
                    (-1, {join(tag, *key): 1 for key in keys[b]}))
            for m in dims:
                z, a, d = ({cell(m, j, b, field): 1} for field in FIELDS)
                columns.extend(cell(m, j, b, field) for field in FIELDS)
                tag = join(m, j, b)
                put("ge", "cap_"+tag, (angle, z), (-1, a))
                if floor:
                    put("ge", "floor_"+tag, (1, d), (-floor, z))
                for index, t in enumerate(TANGENTS):
                    intercept, cost = am.tangent(t)
                    put("ge", join("plane", tag, index), (1, a), (-intercept, z), (cost, d))

    lo, hi = supplies(n)
    for m in dims:
        vertices = "slack" if m == n else join("walk_vertex", m)
        faces = join("face_units", n-2) if m == n else join("walks", m, "face", 2)
        put("eq", join("corners", m), (1, total((m,), SIZES, BUCKETS, "z")),
            (-comb(m, 2), {vertices: 1}))
        put("eq", join("polygons", m), (1, total((m,), SIZES, BUCKETS, "angle")),
            (-1, {faces: 1}))
        for j in SIZES:
            z = total((m,), (j,), BUCKETS, "z")
            a = total((m,), (j,), BUCKETS, "angle")
            put("eq" if j < 5 else "ge", join("sum", m, j), (1, z), (-j, a))
            if j < 5:
                put("ge", join("right", m, j), (2*j-5, a), (-1, {cell(m, j, 0, "z"): 1}))
            if m < n and j < 5:
                term = join("walks", m, "triangle" if j == 3 else "quad")
                put("eq", join("short", m, j), (1, a), (-1, {term: 1}))
        if m == n:
            continue
        for b in range(1, 5):
            z = total((m,), SIZES, (b,), "z")
            if lo[m, b] == hi[m, b]:
                put("eq", join("mass", m, b), (1, z), (-1, lo[m, b]))
            else:
                put("ge", join("lower", m, b), (1, z), (-1, lo[m, b]))
                put("ge", join("upper", m, b), (-1, z), (1, hi[m, b]))
    assert len(columns) == len(set(columns)) <= 405
    assert len(rows) == len({tag for _, tag, _ in rows})
    return columns, rows


def control(fixture):
    """Compute the H8 support masses and enclose each individual corner turn."""
    sample = fixture.example()
    F, _, dot, walls, G, V, rays, norms, _ = sample
    centre, info = compact_incenter_example.center(sample)
    f = [-dot(centre, w) for w in walls]
    delta = -dot(centre, centre)
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
    n = 8
    point = defaultdict(lambda: F(0))
    point["slack"] = len(V)*delta
    allowed = sorted({T for types in am.scope(n, False).values() for T in types})
    faces = defaultdict(list)
    for v, I in enumerate(V):
        for J in walks.subsets(I):
            faces[frozenset(J)].append(v)
    energy, weight = {}, {}
    for J in sorted(faces, key=len):
        I = sorted(J)
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F) if I else []
        energy[J] = sum((f[i]*v*f[j] for i, row in zip(I, C, strict=True)
                         for j, v in zip(I, row, strict=True)), F(0))
        weight[J] = delta+energy[J]-sum((weight[frozenset(K)] for K in walks.subsets(I)
                                        if len(K) < len(I)), F(0))
        assert weight[J].sign() >= 0
        if 0 < len(J) <= n-2:
            point[join("walk_vertex", n-len(J))] += len(faces[J])*weight[J]

    polygons = defaultdict(list)
    for v, I in enumerate(V):
        H2 = delta+energy[frozenset(I)]
        p = dot(centre, rays[v])
        assert p*p == norms[v]*H2
        parts = am.match_components(I, G, allowed)
        c = len(parts)
        axes = {}
        for a, (T, L) in enumerate(parts):
            R = frozenset(L)
            point[join("energy", c, T)] += energy[R]
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            for i, s in enumerate(L):
                x = energy[R]-energy[R-{s}]
                assert x.sign() >= 0
                point[join("axis", c, T, i)] += x
                axes[s] = a, T, i, x, C
                if T != am.BIG:
                    for j in range(i, len(L)):
                        point[join("wall", c, T, i, j)] += f[s]*f[L[j]]/2
            for d, (U, _) in enumerate(parts):
                if a == d:
                    continue
                point[join("charge", c, T, U)] += energy[R]
                point[join("retained_forward", c, T, U)] += sum((axes[s][3] for s in L), F(0))
                for K in walks.subsets(L):
                    if 1 < len(K) < len(L):
                        point[cap.cell(c, T, U, len(K))] += weight[frozenset(K)]
        for s, t in combinations(I, 2):
            a, T, i, x, C = axes[s]
            d, U, j, y, _ = axes[t]
            R = frozenset(I)-{s, t}
            W = delta+energy[R]
            if a == d:
                key, l, h = unequal.sizes.category(c, T, i, j)
                kk = C[i][j]*C[i][j]/(C[i][i]*C[j][j])
                assert (kk-l*l).sign() >= 0 and (h*h-kk).sign() >= 0
            else:
                key = unequal.sizes.outside(c, am.degrees(T)[i], am.degrees(U)[j])
                kk = F(0)
            _, B, E = unequal.sizes.amounts(H2, W, x+y)
            assert B.sign() >= 0 and E.sign() >= 0
            prod = (H2-x-W)*(H2-y-W)/(W*W)
            low, high, _, h = unequal.turn_interval(kk, prod, B/W)
            width = (W+E/h)*((1-h)/(1+h)) if a == d else W+2*bracket(x*y, True)[0]
            polygons[R].append((key, low, high, width/W))

    bounds = defaultdict(lambda: [F(0), F(0)])
    for R, corners in polygons.items():
        j = min(5, len(corners))
        W = delta+energy[R]
        shares = defaultdict(lambda: F(0))
        for J in walks.subsets(R):
            shares[n-len(J)] += weight[frozenset(J)]
        assert sum(shares.values(), F(0)) == W
        point[join("face_units", n-2)] += delta
        for m, mass in shares.items():
            if m < n:
                point[join("walks", m, "face", 2)] += mass
                if j < 5:
                    point[join("walks", m, "triangle" if j == 3 else "quad")] += mass
        residual = 1-sum(x[1] for x in corners)
        assert residual >= 0
        for key, low, high, ratio in corners:
            step = min(residual, high-low)
            residual -= step
            turn = low+step
            b = bucket(key)
            if j < 5:
                point[join("ordinary_tri" if j == 3 else "ordinary_quad", *key)] += delta
            for field, factor in zip(FIELDS, (1, turn, ratio), strict=True):
                point[join("size_"+field, j, *key)] += W*factor
                for m, mass in shares.items():
                    point[cell(m, j, b, field)] += mass*factor
            for m, mass in shares.items():
                interval = bounds[cell(m, j, b, "angle")]
                interval[0] += mass*low
                interval[1] += mass*high
        assert residual == 0
    assert len(polygons) == 316 and sum(map(len, polygons.values())) == 41*28
    columns, rows = extension(n)
    for name in columns:
        assert point[name].sign() >= 0
    for kind, label, row in rows:
        result = am.element_value(row, point, F)
        if label.startswith(("support_turn_plane_", "support_turn_cap_")):
            for name, price in row.items():
                if name in bounds:
                    result += price*(bounds[name][int(price < 0)]-point[name])
        assert result.sign() >= 0 and (kind == "ge" or not result.sign()), label
    return dict(rows=len(rows), variables=len(columns), center=info, polygons=len(polygons),
                positive_cells=sum(point[v].sign() > 0 for v in columns if v.endswith("_z")))
