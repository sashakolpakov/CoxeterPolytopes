"""Transport disjoint pairs between facets of a thirteen-facet nine-face."""
from . import compact_angular_facet_transfer as transfer
from .compact_angular_min_vertices import combine, face_minimum, join

DESCRIPTION = "research/global_formulation/compact_angular_nine_links.md"
SUPPLEMENTS = (transfer.DESCRIPTION, *transfer.SUPPLEMENTS,
               "research/global_formulation/compact_angular_facet_transfer.py",
               "research/global_formulation/compact_angular_product_counts.md",
               "research/global_formulation/compact_angular_disjoint_child.md")


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        q = join("eight_matching_64", m)
        columns.append(q)
        a = join("eight_with_product", m, 4)
        tag = prefix+join("link_g", 8, 4)
        pairs = {tag+"_0": 6, tag+"_2": -1}
        rows.append(("ge", join("links_two_pairs", m), {**pairs, q: -2, a: -2}))
        rows.append(("ge", join("links_eight_vertices", m), combine(
            (1, face_minimum(prefix, 8, 4, 67)), (1, pairs), (1, {q: 1, a: 1}))))
        if m < 9:
            continue
        tag = prefix+join("link_g", 9, 4)
        others = combine(*[(1, transfer.facet_count(prefix, 9, b)) for b in range(5, 10)])
        rows.append(("ge", join("links_matching", m), combine(
            (3, others), (1, {tag+"_3": 1, tag+"_0": -4, q: -3*(m-8)}))))
        rows.append(("ge", join("links_product", m), combine(
            (1, others), (1, {tag+"_0": 2, a: -(m-8)}))))
        rows.append(("ge", join("links_nine_vertices", m), face_minimum(prefix, 9, 4, 96)))
    return columns, rows


def control(fixture):
    _, _, _, _, gram, vertices, *_ = fixture.example()
    assert len(gram) == 11 and len(vertices) == 41
    columns, rows = extension(8)
    values = {join("link_g", 8, 4, j): 0 for j in (0, 2, 3, 4)}
    values.update({"eight_with_product_8_4": 0, "eight_matching_64_8": 0})
    assert columns == ["eight_matching_64_8"]
    for kind, _, row in rows:
        assert kind == "ge" and sum(values[k]*v for k, v in row.items()) == 0
    return dict(rows=len(rows), variables=len(columns), occupied_surplus=3, matching_64=0)
