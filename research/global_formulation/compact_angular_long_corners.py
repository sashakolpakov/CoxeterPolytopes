"""Long polygons and failed exchanges, with no new LP variables."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb

from .compact_angular_links import partitions, token
from . import compact_angular_model as am

DESCRIPTION = "research/global_formulation/compact_angular_outer_polygon.md"
SUPPLEMENTS = tuple("research/global_formulation/" + name for name in (
    "compact_angular_flag_groups.py", "compact_angular_flag_groups.md",
    "compact_angular_links.py", "compact_angular_links.md",
    "compact_angular_weighted.py", "compact_angular_weighted.md",
    "compact_angular_walks.md", "compact_angular_groups.md",
    "compact_angular_gale.md", "compact_endpoint_reach.md",
    "compact_angular_model.py", "compact_angular_model.md",
    "compact_angular_dual.py", "compact_distances.py", "data.py",
    "compact_angular_surplus.md", "compact_angular_sections8.md",
    "compact_angular_small_facets.md", "compact_angular_eleven.md",
))


def facet_rows(m):
    prefix = f"walks_{m}_"
    t, q = prefix+"triangle", prefix+"quad"
    yield "ge", "long_exchange_facet_polygons", {
        prefix+"face_2": 1, t: -1, q: -1, prefix+f"face_{m}": -1}
    yield "ge", "long_exchange_facet_corners", {
        f"walk_vertex_{m}": 13*comb(m, 2)-5, t: -39, q: -52}


def heavy_row(n):
    m = n-2
    row = {f"walk_vertex_{m}": 52*comb(m, 2), f"walks_{m}_triangle": -156,
           f"walks_{m}_quad": -208}
    for c, types in am.scope(n, False).items():
        if am.BIG in types:
            row[am.join("energy", c, am.BIG)] = 190
            for i in range(2):
                row[am.join("axis", c, am.BIG, i)] = -105
    return row


def rows(n):
    assert n in (8, 9, 10)
    # At rank zero every group contributes exactly binom(a,2) triangle corners.
    tri = {"fg_part_0_"+token(A): sum(comb(a, 2) for a in A) for A in partitions(n)}
    tri = {x: k for x, k in tri.items() if k}
    yield "ge", "long_exchange_chamber_corners", {
        f"face_units_{n}": 13*comb(n, 2)-(5 if n == 8 else 10),
        "fg_quad_0": -52, **{x: -13*k for x, k in tri.items()}}
    if n >= 9:
        # Multiply the ordinary polygon comparison by three.
        yield "ge", "long_exchange_chamber_polygons", {
            f"face_units_{n-2}": 3*(n-2), "face_units_1": -3, "fg_quad_0": -3*(n-2),
            **{x: -(n-2)*k for x, k in tri.items()}}
        yield from facet_rows(n-1)
        yield "ge", "long_exchange_dihedral", heavy_row(n)
        row = {"total": -5, "slack": 5}
        for m, b in ((n-1, 13*192), (n-2, 13)):
            row[f"walk_vertex_{m}"] = b*comb(m, 2)
            row[f"walks_{m}_triangle"] = -3*b
            row[f"walks_{m}_quad"] = -4*b
        yield "ge", "long_exchange_normalized", row


def control(fixture):
    """Check the actual H8 chamber and the local count in its faces of rank 0,1."""
    traces = {}
    for T in sorted({T for a in am.scope(10, False).values() for T in a if T != am.BIG}):
        upper = am.cert.Cpair(T)[1]
        tr = sum(row[i] for i, row in enumerate(upper))
        assert tr <= 192, T
        traces[am.code(T)] = (tr.numerator+tr.denominator-1)//tr.denominator
    assert traces["E8"] == 192
    vertices = tuple(map(frozenset, fixture.example()[5]))
    n = 8
    faces = Counter()
    for I in vertices:
        assert len(I) == n
        for k in range(n+1):
            faces.update(frozenset(B) for B in combinations(sorted(I), k))
    polygons = {J: s for J, s in faces.items() if len(J) == n-2}
    arrivals = {}
    for I in vertices:
        for i in I:
            q, = (K for K in vertices if K != I and I-{i} <= K)
            arrivals[I, i], = q-I

    def choice(I, A):
        return (I-A).union(arrivals[I, i] for i in A)

    # Check all minimal failures before restriction. Restricting to a face
    # just removes those failures that change a retaining wall.
    failures, images = defaultdict(list), defaultdict(set)
    load = Counter()
    for I in vertices:
        for t in range(2, n+1):
            for B in combinations(sorted(I), t):
                A = frozenset(B)
                J = choice(I, A)
                if len(J) < n or J in faces or any(U <= A for U in failures[I]):
                    continue
                assert t <= 5 and all(choice(I, A-{i}) in faces for i in A)
                failures[I].append(A)
                for i, j in combinations(B, 2):
                    rev = A-{i, j}
                    K = choice(I, rev)
                    assert K in faces and polygons[K-{i, j}] >= 5
                    assert choice(K, {i, j}) == J
                    target = K, i, j
                    reverse = K-I
                    assert len(reverse) == t-2 and choice(K, reverse) == I
                    assert reverse not in images[target]
                    images[target].add(reverse)
                    load[target] += Fraction(1, comb(t, 2))
    assert all(failures[I] for I in vertices)
    for (I, i, j), choices in images.items():
        J = choice(I, {i, j})
        F = J
        for b in sorted(J):
            if F-{b} not in faces:
                F = F-{b}
        assert 2 <= len(F) <= 5 and all(F-{b} in faces for b in F)
        assert J-I <= F and all(B <= F & I for B in choices)
        assert load[I, i, j] <= Fraction(13, 5)

    sizes = Counter(polygons.values())
    data = Counter({f"face_units_{n}": len(vertices), "fg_quad_0": sizes[4]})
    for I in vertices:
        A = tuple(sorted(Counter(arrivals[I, i] for i in I).values(), reverse=True))
        assert A in partitions(n)
        data["fg_part_0_"+token(A)] += 1
    long = sum(k*v for k, v in sizes.items() if k >= 5)
    assert len(load) == long and sum(load.values()) == sum(map(len, failures.values()))
    array = list(rows(n))
    for kind, label, row in array:
        value = sum(k*data[key] for key, k in row.items())
        assert kind == "ge" and value == 13*long-5*len(vertices) >= 0, label

    # No nonproduct hypothesis on all seven-dimensional facets of H8.
    m = n-1
    checked = products = 0
    for R in faces:
        if len(R) != 1:
            continue
        counts = Counter(s for J, s in polygons.items() if R <= J)
        active = [any(A.isdisjoint(R) for A in failures[I]) for I in vertices if R <= I]
        has_long = any(s >= 5 for s in counts)
        assert len(active) == faces[R] and all(v == has_long for v in active)
        if not has_long:
            products += 1
            continue
        values = {f"walk_vertex_{m}": faces[R], f"walks_{m}_face_{m}": 1,
                  f"walks_{m}_face_2": sum(counts.values()), f"walks_{m}_triangle": counts[3],
                  f"walks_{m}_quad": counts[4]}
        for kind, label, row in facet_rows(m):
            assert kind == "ge" and sum(k*values[key] for key, k in row.items()) >= 0, label
        checked += 1
    assert checked and checked + products == 11
    return dict(rows=len(array), vertices=len(vertices), long_corners=long,
                failures=sum(map(len, failures.values())), max_load=str(max(load.values())),
                nonproduct_facets=checked, product_facets=products,
                inverse_trace_ceilings=traces)
