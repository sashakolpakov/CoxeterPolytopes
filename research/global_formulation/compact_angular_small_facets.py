"""Vertex bounds on actual faces, on every walk support and on the ten-chamber."""
from collections import Counter
from itertools import combinations
from math import comb

from . import compact_angular_min_vertices as minimum
from .compact_angular_min_vertices import face_minimum, join

DESCRIPTION = "research/global_formulation/compact_angular_small_facets.md"
SUPPLEMENTS = (minimum.DESCRIPTION, *minimum.SUPPLEMENTS,
               "research/global_formulation/compact_angular_min_vertices.py")


def rows(n):
    assert n in (8, 9, 10)
    for m in range(7, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        yield "ge", join("prism_free_seven", m), face_minimum(prefix, 7, 3, 32)
        if m >= 8:
            for b in range(4, 9):
                height = 64 if b == 4 else 72
                row = face_minimum(prefix, 8, b, height)
                if height > 64:
                    row[join("eight_with_product", m, b)] = height-64
                yield "ge", join("prism_free_eight", m, b), row
        if m >= 9:
            yield "ge", join("prism_free_nine", m), face_minimum(prefix, 9, 4, 94)
    if n == 10:
        yield "ge", "prism_free_whole", {"face_units_10": 1, "face_units_0": -226}
        for b in range(6, 11):
            yield "ge", join("prism_free_ten", b), face_minimum("", 10, b, 226)


def control(fixture):
    """Check the pointwise prices before any weighting on the eight-chamber."""
    _, _, _, _, gram, vertices, *_ = fixture.example()
    walls = range(len(gram))
    all_faces = {frozenset(J) for I in vertices for r in range(9)
                 for J in combinations(sorted(I), r)}
    assert len(gram) == 11 and len(vertices) == 41
    tests = list(rows(8))
    sizes = Counter()
    for i in walls:
        f = Counter(8-len(J) for J in all_faces if i in J)
        if f[6] == 9:
            assert f[0] == 20
            continue
        assert f[6] == 10
        h = [sum((-1)**(k-j)*comb(k, j)*f[k] for k in range(j, 8)) for j in range(8)]
        assert h == h[::-1] and h[0] == 1 and h[1] == 3 and sum(h) == f[0]
        values = {}
        for prefix in ("", "walks_7_"):
            tag = prefix+"link_g_7_3_"
            values[tag+"0"] = 1
            for j in (2, 3):
                values[tag+str(j)] = h[j]-h[j-1]
        for kind, label, row in tests:
            assert kind == "ge"
            if label.startswith("prism_free_seven"):
                assert sum(values[k]*v for k, v in row.items()) == f[0]-32 >= 0
            else:
                # The only eight-face has surplus three. Higher classes vanish.
                assert label.startswith("prism_free_eight")
                assert all(k.startswith(("link_g_8_", "eight_with_product_8_")) for k in row)
        sizes[f[0]] += 1
    assert sizes == {32: 9}
    return dict(rows=len(tests), seven_faces_at_32=sizes[32], product_facets=2,
                whole_vertices=len(vertices), support_dimensions=[7, 8])
