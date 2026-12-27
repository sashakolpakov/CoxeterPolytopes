"""Linear counts from unions of disjoint facets and the common h-vector."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb

from . import compact_angular_fourteen as prior
from . import compact_angular_gale_stars as stars
from .compact_angular_min_vertices import combine, face_minimum, join, sections

DESCRIPTION = "research/global_formulation/compact_angular_pair_union.md"
SUPPLEMENTS = tuple(sorted({
    prior.DESCRIPTION, *prior.SUPPLEMENTS, stars.DESCRIPTION, *stars.SUPPLEMENTS,
    "research/global_formulation/compact_angular_fourteen.py",
    "research/global_formulation/compact_angular_gale_stars.py",
    "research/global_formulation/compact_angular_fifteen.md",
    "research/global_formulation/compact_angular_pair_union_ten.md",
    "research/global_formulation/compact_angular_gale_extension.md",
    "scripts/register_compact_angular_streamed.py",
    "scripts/register_compact_angular_packed.py", "scripts/compact_angular_stream.py",
}))


def rows(n):
    assert n in (8, 9, 10)
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        for b in range(5, 9):
            # The last surplus class contains every b >= 8.
            row = face_minimum(prefix, 8, b, 78)
            row[join("eight_with_product", m, b)] = 14
            yield "ge", join("union_eight", m, b), row
        tag = prefix+"link_g_8_5_"
        yield "ge", join("union_pairs", m), {
            tag+"2": 1, tag+"0": -6, join("eight_with_product", m, 5): 3}
    if n == 8:
        return
    count = {9: 164, 10: 240}[n]
    yield "ge", join("union_whole", n), {join("face_units", n): 1, "face_units_0": -count}
    for b in range(6, n+1):
        yield "ge", join("union_surplus", n, b), face_minimum("", n, b, count)
    if n == 9:
        yield "ge", "union_fifteen", {"link_g_9_6_2": 1, "link_g_9_6_0": -10}
        yield "ge", "union_fifteen_degrees", {
            "link_g_9_6_2": 2, "link_g_9_6_0": -22, "link_g_8_4_0": 1}
    else:
        cost = sections.tree_terms(n)[2]
        for i, price in enumerate(sections.prices()):
            yield "ge", join("union_development", i), combine(
                (1, cost), (164, price), (-164, {"face_units_1": 1}))


def example(points, n):
    """Use actual vertex sets, without a test on rounded dihedral angles."""
    points = list(map(frozenset, points))
    cells = defaultdict(set)
    for v in points:
        assert len(v) == n
        for k in range(n+1):
            for D in combinations(v, k):
                cells[frozenset(D)].add(v)
    labels = frozenset().union(*points)
    sides = {i: cells[frozenset([i])] for i in labels}
    edges = {v: {i: next(iter(cells[v-{i}]-{v})) for i in v} for v in points}
    assert all(len(cells[v-{i}]) == 2 for v in points for i in v)
    counts = Counter()

    def h_vector(retained):
        d = n-len(retained)
        f = Counter(n-len(J) for J in cells if retained <= J)
        h = [sum((-1)**(k-j)*comb(k, j)*f[k] for k in range(j, d+1))
             for j in range(d+1)]
        assert h == h[::-1] and sum(h) == len(cells[retained])
        return h

    h = h_vector(frozenset())
    for i, A in sides.items():
        nonfaces = {D for D, F in cells.items() if i not in D and not F & A}
        minimal = {D for D in nonfaces if all(D-{j} not in nonfaces for j in D)}
        assert all(1 <= len(M) <= 4 for M in minimal)
        diff = [0]*(n+1)
        for D in nonfaces:
            for j in range(n-len(D)+1):
                diff[len(D)+j] += (-1)**j*comb(n-len(D), j)
        hA = h_vector(frozenset([i]))+[0]
        assert all(h[j]-hA[j] == diff[j] >= 0 for j in range(n+1))
        counts["facets"] += 1
        counts["minimal_sets"] += len(minimal)
        deficit = 0
        for p in points:
            if i in p:
                continue
            expected = frozenset.intersection(*(D for D in minimal if D <= p))
            assert expected == {j for j, q in edges[p].items() if i in q}
            deficit += 4-len(expected)
            counts["outside_vertices"] += 1
        assert deficit == 4*(len(points)-len(A))-len(A)
        away = [B for B in sides.values() if not A & B]
        for B in away:
            t = len(points)-len(A)-len(B)
            for F in cells.values():
                if not F & A and not F <= B:
                    assert len(F) <= 5*t
                    counts["outside_faces"] += 1
        for B, C in combinations(away, 2):
            w = len(B & C)
            assert 5*w <= 4*min(len(B), len(C))
            assert 4*len(points) >= 5*len(A)+3*(len(B)+len(C))-2*w
            counts["two_edge_paths"] += 1
    return dict(counts)


def control(fixture):
    eight = tuple(map(frozenset, fixture.example()[5]))
    six = stars.p6_vertices(fixture.field)
    h8, h6 = example(eight, 8), example(six, 6)
    assert h8["facets"] == 11 and h6["facets"] == 10
    assert h8["outside_faces"] and h6["outside_faces"]
    # The stored eight-chamber has surplus three. Only zero classes are
    # available for the new higher-surplus rows, also on its walk supports.
    point = {join("link_g", 8, b, j): 0 for b in range(5, 9)
             for j in range(5) if b == 8 or j != 1}
    point.update({join("eight_with_product", 8, b): 0 for b in range(5, 9)})
    tested = list(rows(8))
    assert len(tested) == 5
    for kind, label, row in tested:
        assert kind == "ge" and sum(v*point[k] for k,v in row.items()) == 0, label
    assert 5*32+3*40+7*32//5 > 4*77 and 11*32-32 > 4*77
    assert 5*66+3*78+7*66//5 > 4*162 and 10*66-2 > 4*162
    assert 5*(162-2*78) < 32
    assert 7*4+4*5 > 3*2+4+9*4
    assert [(a,b) for a in range(6) for b in range(3, 15)
            if 2*a+b == 14 and (a > 4 or b <= (5 if a == 4 else a))] == [(5,4)]
    assert [r for r in range(4) if (2+r)*(4-r) <= 7] == [3]
    assert 4*77+9*64 > 9*98
    return dict(rows=len(tested), variables=0, h8=h8, p6_10=h6,
                higher_dimensional_classes_in_example=False)
