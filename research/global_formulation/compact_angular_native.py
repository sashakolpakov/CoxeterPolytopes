"""Singleton exchanges with an isolated wall at both ends."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_brief_edges as brief
from . import compact_angular_rank_parts as rp
from .compact_angular_model import element_value, join
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_native.md"
SUPPLEMENTS = (*rp.SUPPLEMENTS, rp.DESCRIPTION, *brief.SUPPLEMENTS, brief.DESCRIPTION,
               "research/global_formulation/compact_angular_rank_parts.py",
               "research/global_formulation/compact_angular_brief_edges.py",
               "research/global_formulation/compact_angular_contact_floor.md",
               "research/global_formulation/compact_angular_contact_moments.md")
A1 = ("A", 1)
BASE, SLOPE = Q(3, 10), Q(21, 25)
LOW, HIGH = Q(263, 2000), Q(93, 400)


def cost(t):
    return 3*t/(7+3*t)


def floor_sum(k):
    if k <= 1:
        return Q(0)
    if k == 2:
        return 2*cost(Q(1, 2))
    return LOW+(k-1)*HIGH


def prices(s):
    """The first row has no charges. The other two buy only actual corners."""
    assert s >= 2
    t = Q(7071, 10000)
    assert t*t < Q(1, 2) and cost(t) >= HIGH and cost(t/2) >= LOW
    assert floor_sum(8) > Q(7, 4)
    direct = min(floor_sum(k)/(k-1) for k in range(2, s+1))
    yield "direct", direct, Q(0)
    for label in ("all", "heavy"):
        heavy = label == "heavy"
        factor = BASE if heavy else BASE*s/(s-1)
        if factor <= direct:
            continue
        rate = Q(0)
        for k in range(2, s+1):
            target = factor*(k-1)
            lo = floor_sum(k)
            if target <= lo:
                continue
            hi = BASE*(k-1)+cost(Q(1, 4)) if heavy else BASE*k
            degree = k-2 if heavy else k-1
            assert degree > 0 and lo < target <= hi
            rate = max(rate, SLOPE*(target-lo)/(degree*(hi-lo)))
        assert rate > 0
        yield label, factor, rate


def var(L, key):
    return join("native", key, rp.label(L))


def receiving(n):
    """The nonsingleton end determines the only compatible singleton partition."""
    table = defaultdict(list)
    for P in rp.parts(n):
        for T in rp.types(n, P):
            if T == A1:
                continue
            for i in range(T[1]):
                L = (1, *rp.residue(P, T, i))
                table[L].append((P, T, i))
    return table


def dot_cells(n):
    mat = brief.mat
    order = {k: i for i, k in enumerate(mat.ex.template_list())}
    return [(mat.name(order[k], T, j), T == A1)
            for k, entries in mat.indices(n).items() if k[1][0][1] == mat.ex.core.DOT
            for T, j in entries]


def extension(n):
    assert n in (8, 9, 10)
    rho = Q(1, 232 if n == 8 else 70)
    columns, rows = [], []
    slots = receiving(n)
    ranks = [L for L in rp.parts(n) if 1 in L]

    def add(tag, *terms):
        row = combine(*terms)
        assert row
        rows.append(("ge", "native_bound_"+tag, row))

    for L in ranks:
        s, tag = L.count(1), rp.label(L)
        m, d = (rp.name(L, key) for key in ("mass", "ordinary"))
        e, y = rp.name(L, "energy", A1), rp.name(L, "reversed", A1, 0)
        z, x, u = (var(L, key) for key in "zxd")
        columns.extend((z, x, u))
        b = 1+rho*sum(r*r for r in L[1:])
        add("edge_"+tag, (1, {z: 1, u: -b}))
        add("axis_"+tag, (1, {x: 1, u: -rho}))
        # Singleton ends with a nonsingleton reverse.
        mixed = ({d: s, u: -1}, {m: s, e: -1, z: -1}, {e: 1, x: -1}, {y: 1, x: -1})
        D, Z, X, Y = mixed
        add("mixed_count_"+tag, (1, D))
        add("mixed_edge_"+tag, (1, Z), (-b, D))
        add("mixed_axis_"+tag, (1, X), (-rho, D))
        add("mixed_back_"+tag, (1, Y), (-3*rho, D))

        # Subtract the reverses of these same mixed ends.
        count, edge, axis = Counter(), Counter(), Counter()
        for P, T, j in slots[L]:
            count[rp.name(P, "count", T)] += 1
            edge[rp.name(P, "copies", T)] += 1
            edge[rp.name(P, "axis", T, j)] -= 1
            axis[rp.name(P, "axis", T, j)] += 1
        residual = combine((1, count), (-1, D))
        add("rest_count_"+tag, (1, residual))
        add("rest_edge_"+tag, (1, edge), (-1, Z), (-b, residual))
        add("rest_axis_"+tag, (1, axis), (-1, Y), (-3*rho, residual))

        if s < 2:
            continue
        P = tuple(sorted((2, *L[2:])))
        for label, factor, rate in prices(s):
            left = {x: Q(7, 4)-factor, z: -factor, m: factor}
            if not rate:
                add(label+"_"+tag, (1, left))
                continue
            corner = {}
            for T in rp.types(n, P):
                if T[1] != 2 or (label == "heavy" and T == ("A", 2)):
                    continue
                corner[rp.name(P, "copies", T)] = 1
                corner[rp.name(P, "energy", T)] = -1
            assert corner
            add(label+"_opposite_"+tag, (1, left), (rate, corner))
            add(label+"_adjacent_"+tag, (1, left), (rate/2, Z), (-rate*rho/2, D))

    cells = dot_cells(n)
    for key, rev in (("z", "z"), ("x", "y"), ("y", "x")):
        native = {var(L, "z" if key == "z" else "x"): 1 for L in ranks}
        all_single = {join("cell"+key, t): 1 for t, single in cells if single}
        all_other = {join("cell"+rev, t): 1 for t, single in cells if not single}
        assert all_single and all_other
        add("dot_"+key, (1, all_single), (-1, native))
        add("dot_rest_"+key, (1, all_other), (-1, all_single), (1, native))
    return columns, rows


def control(fixture):
    """Check the ordered lengths, charges and both injections in the H8 field."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = rp.rev.compact_incenter_example.center(sample)
    point = rp.control_point(fixture, sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    M = [dot(z, p)*dot(z, p)/v for p, v in zip(rays, norms, strict=True)]
    by_vertex = {frozenset(I): p for p, I in enumerate(vertices)}
    slots, profile = [], []
    mat = brief.mat
    order = {k: i for i, k in enumerate(mat.ex.template_list())}
    reps = mat.ex.representatives(8)
    for I in vertices:
        pieces = mat.am.match_components(I, G, mat.ex.components(8))
        slots.append({i: (T, reps[T][j]) for T, nodes in pieces for j, i in enumerate(nodes)})
        profile.append(tuple(sorted(T[1] for T, _ in pieces)))
    ends, native = {}, defaultdict(dict)
    allowed_cells = mat.indices(8)
    for p, i, q, k in mat.ex.sample_templates(G, vertices):
        h, = set(vertices[q])-set(vertices[p])
        assert (p, i) not in ends
        ends[p, i] = q, h
        c = -G[i][h]/2
        is_dot = k[1][0][1] == mat.ex.core.DOT
        assert is_dot == ((c-1).sign() > 0)
        if not is_dot:
            continue
        I = sorted(set(vertices[p])-{i})
        C = fixture.inverse([[G[a][b] for b in I] for a in I], F)
        w = delta+sum((f[a]*C[j][l]*f[b] for j, a in enumerate(I)
                       for l, b in enumerate(I)), F(0))
        tag = mat.name(order[k], *slots[p][i])
        assert slots[p][i] in allowed_cells[k]
        for key, value in zip("zxy", (w, M[p]-w, M[q]-w), strict=True):
            point[join("cell"+key, tag)] += value
        if slots[p][i][0] != A1 or slots[q][h][0] != A1:
            continue
        L = profile[p]
        assert profile[q] == L
        x, y, t = f[i]*f[i]/2, f[h]*f[h]/2, c*c-1
        assert M[p]-x == M[q]-y == w
        assert (f[h]+c*f[i])*(f[h]+c*f[i]) == 2*t*M[p]
        assert (x+3*y/4-M[p]*cost(t)).sign() >= 0
        point[var(L, "z")] += w
        point[var(L, "x")] += x
        point[var(L, "d")] += delta
        native[p][i] = q, h, t, x
    assert len(ends) == 328
    for (p, i), (q, h) in ends.items():
        assert (i in native[p]) == (slots[p][i][0] == slots[q][h][0] == A1)

    paid, adjacent = set(), set()
    for p, group in native.items():
        L, k = profile[p], len(group)
        total = sum((cost(t) for _, _, t, _ in group.values()), F(0))
        assert (total-floor_sum(k)).sign() >= 0
        budget = dict(all=F(0), heavy=F(0))
        for i, j in combinations(group, 2):
            a, h, t, x = group[i]
            b, l, v, y = group[j]
            mu = -G[h][l]/2
            assert h != l and t*v == mu*mu and (mu-Q(1, 2)).sign() >= 0
            demand = (2*BASE-cost(t)-cost(v))*M[p]
            if (mu-1).sign() >= 0:
                assert demand.sign() <= 0
                continue
            R = frozenset(vertices[p])-{i, j}
            q = by_vertex[R | {h, l}]
            assert profile[q] == tuple(sorted((2, *L[2:])))
            assert (q, R) not in paid
            paid.add((q, R))
            W = M[p]-x-y
            assert W == M[q]-(f[h]*f[h]+2*mu*f[h]*f[l]+f[l]*f[l])/(2*(1-mu*mu))
            assert W.sign() > 0 and (SLOPE*W-demand).sign() >= 0
            budget["all"] += W
            if (mu-Q(1, 2)).sign() > 0:
                budget["heavy"] += W
            for r, old, new, axis in ((a, j, l, y), (b, i, h, x)):
                assert ends[r, old] == (q, new)
                assert slots[r][old][0] == A1 and slots[q][new][0][1] == 2
                assert (r, old) not in adjacent and (M[r]-axis-W-delta/232).sign() >= 0
                adjacent.add((r, old))
        if L.count(1) >= 2:
            for label, factor, rate in prices(L.count(1)):
                assert ((total-factor*(k-1))*M[p]+rate*budget.get(label, F(0))).sign() >= 0
    columns, rows = extension(8)
    assert all(point[k].sign() >= 0 for k in columns)
    for kind, tag, row in rows:
        assert kind == "ge" and element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(rows), variables=len(columns), center=center, vertices=len(vertices),
                native_ends=sum(map(len, native.values())), corners=len(paid),
                mixed_charges=len(adjacent))
