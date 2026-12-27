"""Facet incidence, disjoint pairs, and small vertex counts in dimensions 8–10."""
from collections import Counter
from itertools import combinations
from math import comb

from . import compact_angular_small_facets as small
from .compact_angular_min_vertices import combine, face_minimum, join, sections

DESCRIPTION = "research/global_formulation/compact_angular_facet_transfer.md"
SUPPLEMENTS = (small.DESCRIPTION, *small.SUPPLEMENTS,
               "research/global_formulation/compact_angular_small_facets.py")


def facet_count(prefix, d, b):
    """In the last class use the actual accumulated surplus via g1."""
    tag = prefix+join("link_g", d, b)
    if b == d:
        return {tag+"_0": d+1, tag+"_1": 1}
    return {tag+"_0": d+b}


def rows(n):
    assert n in (8, 9, 10)
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        for b in range(3, 9):
            tag = prefix+join("link_g", 8, b)
            yield "ge", join("facet_transfer_seven", m, b), combine(
                (1, {tag+"_3": 6, tag+"_4": 4}), (-1, facet_count(prefix, 8, b)))
            yield "ge", join("facet_transfer_third", m, b), {tag+"_3": 1, tag+"_0": -2}
        tag = prefix+join("link_g", 8, 4)
        yield "ge", join("facet_transfer_eight_pairs", m), {tag+"_2": 1, tag+"_0": -4}
        yield "ge", join("facet_transfer_eight_vertices", m), combine(
            (2, face_minimum(prefix, 8, 4, 58)), (-3, {tag+"_2": 1}))
        if m < 9:
            continue
        for b in range(4, 10):
            tag = prefix+join("link_g", 9, b)
            yield "ge", join("facet_transfer_eight", m, b), combine(
                (6, {tag+"_4": 1}), (-1, facet_count(prefix, 9, b)))
            yield "ge", join("facet_transfer_fourth", m, b), {tag+"_4": 1, tag+"_0": -3}
            yield "ge", join("facet_transfer_nine_third", m, b), {tag+"_3": 1, tag+"_0": -3}
        tag = prefix+join("link_g", 9, 4)
        yield "ge", join("facet_transfer_thirteen", m), {tag+"_3": 1, tag+"_0": -4}
        tag = prefix+join("link_g", 9, 5)
        yield "ge", join("facet_transfer_nine_pairs", m), {tag+"_2": 1, tag+"_0": -7}
        yield "ge", join("facet_transfer_fourteen", m), combine(
            (3, face_minimum(prefix, 9, 5, 120)), (8, {tag+"_2": 1, tag+"_0": -10}))
    if n == 9:
        yield "ge", "facet_transfer_nine_whole", {"face_units_9": 1, "face_units_0": -132}
        yield "ge", "facet_transfer_nine_five", face_minimum("", 9, 5, 132)
    if n == 10:
        yield "ge", "facet_transfer_ten_whole", {"face_units_10": 1, "face_units_0": -232}
        for b in range(6, 11):
            yield "ge", join("facet_transfer_ten", b), face_minimum("", 10, b, 232)
        cost = sections.tree_terms(n)[2]
        for i, price in enumerate(sections.prices()):
            yield "ge", join("facet_transfer_developed", i), combine(
                (1, cost), (132, price), (-132, {"face_units_1": 1}))


def control(fixture):
    """Check the facet sums and every dimension-eight row on the actual chamber."""
    _, _, _, _, gram, vertices, *_ = fixture.example()
    assert len(gram) == 11 and len(vertices) == 41
    faces = {frozenset(J) for I in vertices for r in range(9)
             for J in combinations(sorted(I), r)}

    def differences(retained):
        d = 8-len(retained)
        f = Counter(8-len(J) for J in faces if retained <= J)
        h = [sum((-1)**(k-j)*comb(k, j)*f[k] for k in range(j, d+1)) for j in range(d+1)]
        assert h == h[::-1] and h[0] == 1 and sum(h) == f[0]
        return [h[0]]+[h[j]-h[j-1] for j in range(1, d//2+1)]

    g = differences(frozenset())
    sides = [differences(frozenset([i])) for i in range(len(gram))]
    assert g[1] == 2 and all(a[3] >= 1 for a in sides)
    for j in range(1, 4):
        assert sum(a[j] for a in sides) == (9-j)*g[j]+(j+1)*g[j+1]
    data = {join("link_g", 8, b, j): g[j] if b == 3 else 0
            for b in range(3, 9) for j in range(5) if j != 1 or b == 8}
    tests = list(rows(8))
    assert len(tests) == len({label for _, label, _ in tests})
    for kind, label, row in tests:
        assert kind == "ge" and sum(v*data[k] for k, v in row.items()) >= 0, label
    return dict(rows=len(tests), variables=0, vertices=len(vertices), facets=len(sides),
                sum_third_differences=sum(a[3] for a in sides), g=g, occupied_surplus=3)
