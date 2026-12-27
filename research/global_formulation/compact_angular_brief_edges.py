"""A common budget for short disjoint exchanges and their opposite heavy corners."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_matching as mat
from . import compact_angular_sizes as sizes
from . import compact_incenter_example
from .compact_angular_model import element_value, join, scope

DESCRIPTION = "research/global_formulation/compact_angular_brief_edges.md"
SUPPLEMENTS = (
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/data.py",
    "research/global_formulation/compact_incenter_example.py",
    "research/global_formulation/compact_distances.py",
    "research/global_formulation/compact_endpoint_reach.py",
    "research/global_formulation/compact_endpoint_reach.md",
    *("research/global_formulation/compact_angular_"+s for s in (
        "groups.md", "groups.py", "matching.md", "matching.py",
        "model.md", "model.py", "sizes.md", "sizes.py", "incidence.py",
        "extension.md", "extension.py", "intersection.md", "intersection.py",
        "perspective.md", "perspective.py", "dual.md", "dual.py", "walks.py",
        "turn.md", "turn.py", "speed.md", "polar.py", "product.md")))

HALF = Q(1, 2)
FLOORS = {4: Q(2071, 5000), 5: Q(559, 1250)}
LEVELS = (*FLOORS.values(), HALF)
ANCHORS = (Q(0), Q(1, 8), Q(1, 4), Q(3, 10))


def price(a, label):
    """Fraction needed of the opposite corner's squared polygon height."""
    b = FLOORS[label]
    return max(Q(0), (a-b)/(1-2*b))


def tangent(a, z):
    """Coefficients on the common projection and the sum of the two excesses."""
    u = 1+z
    value = (1+z/2)*(a-1+1/(u*u))
    slope = (a-1)/2-1/(2*u*u)-1/u**3
    return value-slope*z, slope


def heavy_keys(n):
    return sorted({sizes.category(c, T, i, j)[0]
                   for c, types in scope(n, False).items() for T in types
                   for i, j in combinations(range(T[1]), 2)
                   if sizes.mark.labels(T)[i][j] >= 4})


def rows(n):
    assert n in (8, 9, 10)
    order = {k: i for i, k in enumerate(mat.ex.template_list())}
    # Any subset of oriented ends can use the nonnegative symmetric charge.
    ends = [(mat.name(order[k], T, i), T[1])
            for k, entries in mat.indices(n).items() if k[1][0][1] == mat.ex.core.DOT
            for T, i in entries if T[0] == "A" and i in (0, T[1]-1)]
    keys = heavy_keys(n)
    for index, a in enumerate(LEVELS):
        budget = {"total": a}
        for key in keys:
            cost = price(a, key[1])
            if cost:
                budget[join("size_z", 4, *key)] = cost
        for h, z in enumerate(ANCHORS):
            intercept, slope = tangent(a, z)
            for r in (1, 2, n):
                row = dict(budget)
                for tag, rank in ends:
                    if rank <= r:
                        row["cellz_"+tag] = -intercept
                        row["cellx_"+tag] = -slope
                        row["celly_"+tag] = -slope
                assert len(row) > len(budget) and all(row.values())
                yield "ge", join("brief_edges", index, h, r), row


def control(fixture):
    """Direct H8 length, corner, opposite and common-height checks at the incenter."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    M = [dot(z, r)*dot(z, r)/s for r, s in zip(rays, norms, strict=True)]
    point = defaultdict(lambda: F(0))
    point["total"] = sum(M, F(0))
    heights = {}

    def height(J):
        key = tuple(sorted(J))
        if key not in heights:
            C = fixture.inverse([[G[i][j] for j in key] for i in key], F)
            heights[key] = delta+sum((f[i]*C[a][b]*f[j] for a, i in enumerate(key)
                                      for b, j in enumerate(key)), F(0))
        return heights[key]

    # The fixture normals have square two. Use the true polygon sizes.
    polygons = defaultdict(list)
    locations = []
    reps = mat.ex.representatives(8)
    for p, I in enumerate(vertices):
        parts = mat.am.match_components(I, G, mat.ex.components(8))
        loc = {x: (h, T, i) for h, (T, nodes) in enumerate(parts) for i, x in enumerate(nodes)}
        locations.append(loc)
        for i, j in combinations(I, 2):
            R = frozenset(I)-{i, j}
            key = None
            if (G[i][j]+1).sign() < 0:
                h, T, s = loc[i]
                k, U, t = loc[j]
                assert h == k and T == U
                key = sizes.category(len(parts), T, s, t)[0]
                assert key[1] == (4 if G[i][j]*G[i][j] == 2 else 5)
            polygons[R].append((p, key))
    for R, corners in polygons.items():
        if len(corners) == 4:
            for _, key in corners:
                if key is not None:
                    point[join("size_z", 4, *key)] += height(R)

    order = {k: i for i, k in enumerate(mat.ex.template_list())}
    graph = mat.indices(8)
    short = defaultdict(dict)
    disjoint = 0
    for p, i, q, k in mat.ex.sample_templates(G, vertices):
        h, = set(vertices[q])-set(vertices[p])
        assert ((G[i][h]+2).sign() < 0) == (k[1][0][1] == mat.ex.core.DOT)
        if k[1][0][1] != mat.ex.core.DOT:
            continue
        disjoint += 1
        _, T, s = locations[p][i]
        root = T, reps[T][s]
        assert root in graph[k]
        tag = mat.name(order[k], *root)
        W = height(set(vertices[p])-{i})
        X, Y = M[p]-W, M[q]-W
        point["cellz_"+tag] += W
        point["cellx_"+tag] += X
        point["celly_"+tag] += Y
        product = dot(rays[p], rays[q])
        y = F(1)-norms[p]*norms[q]/(product*product)
        assert y.sign() > 0 and (1-y).sign() > 0
        for a in LEVELS:
            deficit = a-y if (a-y).sign() > 0 else F(0)
            for z0 in ANCHORS:
                intercept, slope = tangent(a, z0)
                assert ((M[p]+M[q])*deficit/2-W*intercept-(X+Y)*slope).sign() >= 0
        if (HALF-y).sign() > 0:
            short[p][i] = h, y

    pairs = heavy_pairs = 0
    paid = set()
    for p, group in short.items():
        degrees = {a: {i: 0 for i, (_, y) in group.items() if (a-y).sign() > 0}
                   for a in LEVELS}
        for i, j in combinations(sorted(group), 2):
            pairs += 1
            h, y = group[i]
            k, w = group[j]
            R = frozenset(vertices[p])-{i, j}
            corners = polygons[R]
            assert len(corners) == 4 and h != k and G[i][j] == 0
            q, = [v for v, _ in corners if {h, k} <= set(vertices[v])]
            assert (height(R)-M[p]*(1-y-w)).sign() >= 0
            assert (y+w-Q(2, 3)).sign() >= 0
            if G[h][k] == 0:
                assert G[h][j] != 0 or G[k][i] != 0
                assert (y+w-Q(5, 6)).sign() >= 0
            if (G[h][k]+1).sign() < 0:
                label = dict(corners)[q][1]
                for a, degree in degrees.items():
                    if i in degree and j in degree:
                        assert (a, q, R) not in paid
                        paid.add((a, q, R))
                        degree[i] += 1
                        degree[j] += 1
                        heavy_pairs += int(a == HALF)
                        assert (height(R)*price(a, label)-M[p]*(2*a-y-w)/2).sign() >= 0
        for a, degree in degrees.items():
            u = {i: a-group[i][1] for i in degree}
            expected = sum((u[i]/(d+1) for i, d in degree.items()), F(0))
            charge = sum((u[i]*d/2 for i, d in degree.items()), F(0))
            assert (a-expected).sign() >= 0
            assert (expected+charge-sum(u.values(), F(0))).sign() >= 0
    checks = list(rows(8))
    for kind, label, row in checks:
        assert kind == "ge" and element_value(row, point, F).sign() >= 0, label
    return dict(rows=len(checks), variables=0, center=center, disjoint_ends=disjoint,
                short_ends=sum(map(len, short.values())), pairs=pairs, heavy_pairs=heavy_pairs)
