"""Transfer the enclosing-ball and diameter bounds to the incenter measurements."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from .compact_angular_model import data, element_value, join, scope, types_together
from . import compact_angular_contact_moments as contact

DESCRIPTION = "research/global_formulation/compact_angular_contact_balance.md"
SUPPLEMENTS = (*contact.SUPPLEMENTS, contact.DESCRIPTION,
    *("research/global_formulation/compact_"+f for f in (
        "angular_contact_moments.py", "angular_rank_parts.py", "angular_model.py",
        "small_side.md", "terminal_distances.md", "walls/linear_program.md",
        "walls/projections.md")),
    "research/global_formulation/data.py",
    "results/compact_distance_20261223/n9/terminallp/soplex/original_check.json",
    "results/compact_distance_20261223/n10/wall95lp/soplex/original_check.json",
    *("results/compact_"+key+"_20261223.json" for key in (
        "energy9audit7", "energy9audit21", "energy10audit8", "energy10audit9",
        "energy10audit22", "cw176", "cw177", "cw194", "cw199")))
UNIT = "face_units_0"


def add(target, source, scale=1):
    for name, value in source.items():
        target[name] += value*scale


def ordinary(n, c, T):
    group = scope(n, False)[c]
    assert T in group
    return {join("copies", c, T): 1, join("energy", c, T): -1,
            **{join("charge", c, U, T): -1 for U in group if types_together(n, c, U, T)}}


def branch(c, T):
    graph = data.graph(*T)
    center, = [i for i, adj in enumerate(graph) if len(adj) == 3]
    indices = sorted({center, *graph[center]})
    # G has diagonal one, with -1/2 on the three arms.
    def entry(i, j):
        return 4 if i == j == center else 2 if center in (i, j) or i == j else 1
    assert all(entry(i, j)-sum(Q(entry(h, j), 2) for h in graph[i] if h in indices)
               == int(i == j) for i in indices for j in indices)
    return {join("wall", c, T, i, j): entry(i, j)*(1+(i != j))
            for i, j in combinations_with_replacement(indices, 2)}


def observations(n):
    """One large component per marked vertex. Dimension eight uses all vertices."""
    if n == 8:
        mass, count = Counter(), Counter()
        for c, types in scope(n, False).items():
            for T in types:
                mass[join("copies", c, T)] += Q(1, c)
                add(count, ordinary(n, c, T), Q(1, c))
        return mass, count
    raise ValueError(n)


def rows(n):
    assert n in (8, 9, 10)
    def emit(tag, row, rhs):
        result = Counter(row)
        result[UNIT] -= rhs
        return "ge", join("enclosing_ball", n, tag), {v: x for v, x in result.items() if x}

    if n == 8:
        mass, count = observations(8)
        yield emit("mass", mass, 2)
        add(mass, count, -1)
        yield emit("excess", mass, 0)
        return
    nine = n == 9
    M, B, b = (10, Q(351, 70), Q(81, 100)) if nine else (20, Q(479, 70), Q(439, 500))
    d = Q((n+1)*M-1, n)
    F = B-Q(28, 70)
    rho = contact.floor(n)
    mass, count, projected, endpoints, pairs = (Counter() for _ in range(5))
    family = [(1, ("D", n)), (2, ("D", n-1))]
    if nine:
        family += [(1, ("B", 9)), (2, ("B", 8)), (2, ("E", 8)), (2, ("E", 7))]
    for c, T in family:
        H = {join("copies", c, T): 1}
        N = ordinary(n, c, T)
        add(mass, H)
        add(count, N)
        if not nine or T in (("D", 8), ("E", 8), ("E", 7)):
            add(projected, H)
            add(projected, branch(c, T), -1)
        else:
            add(projected, H, Q(9, 10))
        if T == ("E", 7):
            continue
        add(endpoints, N, 3-c)
        if c == 1:
            add(pairs, H)
        else:
            add(pairs, H, Q(1, 2))
            pairs[join("charge", 2, ("A", 1), T)] += Q(1, 2)
            add(pairs, N, -rho/2)
    add(mass, count, -B)
    add(projected, count, -F)
    yield emit("excess", mass, 2*(M-B))
    yield emit("projection", projected, 2*(b*M*M/(M-1)-F))
    yield emit("multiplicity", endpoints, 4)
    yield emit("paired", pairs, d+1)
    add(pairs, endpoints, -B/2)
    yield emit("paired_excess", pairs, d+1-2*B)


def control(fixture):
    sample = fixture.example()
    F, _, dot, _, _, vertices, rays, norms, _ = sample
    point = contact.rp.control_point(fixture, sample)
    z, _ = contact.rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    point[UNIT] = delta
    mass, count = observations(8)
    total = sum((dot(z, p)*dot(z, p)/r for p, r in zip(rays, norms, strict=True)), F(0))
    assert element_value(mass, point, F) == total
    assert element_value(count, point, F) == len(vertices)*delta
    tests = list(rows(8))
    for _, tag, row in tests:
        assert element_value(row, point, F).sign() >= 0, tag
    # Check the distinct branch matrices on the actual node numbering.
    for T in (("D", 8), ("D", 9), ("D", 10), ("E", 7), ("E", 8)):
        assert sum(branch(2, T).values()) == 28
    return dict(rows=len(tests), vertices=len(vertices), branch_inverses=5,
                higher_dimensional_scope_checked=False)
