"""Proposed prism, disjoint-pair and seven-chamber rows in existing columns."""
from collections import Counter
from itertools import combinations

from . import compact_angular_active_loads as active
from . import compact_angular_nine_links as links
from .compact_angular_min_vertices import MARK, combine, face_minimum, join, sections
from .compact_angular_sections8 import A1, A2, A3, B2, B3, H3, curv, pair, single

DESCRIPTION = "research/global_formulation/compact_angular_prism_rigidity.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    links.DESCRIPTION, *links.SUPPLEMENTS, active.DESCRIPTION, *active.SUPPLEMENTS,
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    *("research/global_formulation/"+name+".py" for name in (
        "compact_angular_nine_links", "compact_angular_active_loads",
        "compact_angular_disjoint_child", "compact_angular_census",
        "compact_angular_surplus", "compact_distances", "data")),
)))


def section_rows(n):
    """Seven-dimensional sections obtained from pairs and attached triples."""
    if n == 9:
        for D in sections.HEAVY:
            target = single(2, D)
            facets = {target: -11, pair(3, A1, D): 1}
            if D in (B2, curv.I5):
                facets[single(3, B3 if D == B2 else H3)] = 1
            yield join("facets", D), facets
            if D != curv.I5:  # The two five rows below sum to the vertex bound.
                vertices = {single(n, T): 1 for T in curv.schema(n) if sections.marked(T) == D}
                yield join("vertices", D), {**vertices, target: -40}
        for m, D in active.LABELS.items():
            edges, isolated = active.key("edges", m), active.key("isolated", m)
            yield join("inactive", m), {single(n, D): 1, isolated: -1, single(2, D): -40, edges: 40}
            if D == A2:  # An active three has only the general ten-side minimum.
                yield "three_sides", {pair(3, A1, D): 1, single(3, A3): 2,
                                      single(3, B3): 1, single(3, H3): 1,
                                      edges: 1, single(2, D): -11}
            else:
                yield "five_vertices", {**active.linked(n, m), isolated: 1, edges: -40}
    if n == 10:
        # Count connected triples inside each larger component, including both
        # B3 subpaths of F4. An isolated triple uses its separate pair column.
        for D, bond in ((B3, B2), (H3, curv.I5)):
            for r, minimum in ((4, 11), (n, 40)):
                row = {single(3, D): -minimum}
                if r == 4:
                    row[pair(4, A1, D)] = 1
                for T in curv.schema(r):
                    if T[1] >= (4 if r == 4 else 3) and sections.marked(T) == bond:
                        row[single(r, T)] = 2 if T == sections.F4 else 1
                yield join("attached", D, r), row


def rows(n):
    assert n in (8, 9, 10)
    for m in range(7, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        tag = prefix+"link_g_7_4_"
        yield "ge", join("rigidity_seven_pairs", m), {tag+"2": 1, tag+"0": -3}
        yield "ge", join("rigidity_seven_vertices", m), face_minimum(prefix, 7, 4, 40)
        if m < 8:
            continue
        mark = prefix+MARK
        yield "ge", join("rigidity_prism_pairs", m), {
            prefix+"link_g_7_3_0": 3, prefix+"link_g_7_3_2": -1, mark: -9}
        yield "ge", join("rigidity_prism_groups", m), {prefix+"face_groups_7_3_331": 1, mark: -128}
        yield "ge", join("rigidity_prism_quads", m), {prefix+"link_quads_7_3": 1, mark: -888}
        yield "eq", join("rigidity_no_matching", m), {join("eight_matching_64", m): 1}
        products = join("eight_with_product", m, 4)
        yield "ge", join("rigidity_eight_vertices", m), combine(
            (2, face_minimum(prefix, 8, 4, 67)),
            (1, {prefix+"link_g_8_4_0": 6, prefix+"link_g_8_4_2": -1, products: 4}))
    for label, row in section_rows(n):
        yield "ge", "rigidity_section_"+label, row


def control(fixture):
    """Identify the prism in H8 from its two ends and read its actual flags."""
    _, _, _, _, gram, vertices, *_ = fixture.example()
    assert len(gram) == 11 and len(vertices) == 41
    vertices = [frozenset(v) for v in vertices]
    faces = Counter(frozenset(J) for v in vertices for k in range(9) for J in combinations(v, k))
    data = {MARK: 1, "eight_matching_64_8": 0, "eight_with_product_8_4": 0,
            "face_groups_7_3_331": 0, "link_quads_7_3": 0, "link_g_7_3_0": 0, "link_g_7_3_2": 0}
    for m, d in ((7, 7), (8, 7), (8, 8)):
        for j in (0, *range(2, d//2+1)):
            data[("" if m == 8 else "walks_7_")+join("link_g", d, 4, j)] = 0
    prisms = []
    for h in range(len(gram)):
        sides = [i for i in range(len(gram)) if i != h and faces[frozenset((h, i))]]
        assert len(sides) in (9, 10)
        if len(sides) == 9:
            continue
        pairs = [(i, j) for i, j in combinations(sides, 2) if not faces[frozenset((h, i, j))]]
        data["link_g_7_3_0"] += 1
        data["link_g_7_3_2"] += 3-len(pairs)
        cells = [v for v in vertices if h in v]
        groups = 0
        for v in cells:
            entering = Counter()
            for i in v-{h}:
                end, = [w for w in cells if w != v and v-{i} <= w]
                wall, = end-v
                entering[wall] += 1
            groups += sorted(entering.values()) == [1, 3, 3]
        quads = sum(len(J) == 6 and h in J and size == 4 for J, size in faces.items())
        data["face_groups_7_3_331"] += groups
        data["link_quads_7_3"] += quads
        if any(all(faces[frozenset((h, k))] == 16 for k in p) for p in pairs):
            assert len(cells) == groups == 32 and quads == 120 and len(pairs) == 1
            prisms.append(h)
        else:
            profile = len(cells), len(pairs), groups, quads
            assert profile == (32, 1, 12, 96), (h, profile)
    assert len(prisms) == 1 and data["link_g_7_3_0"] == 9
    tests = list(rows(8))
    for kind, label, row in tests:
        value = sum(v*data[k] for k, v in row.items())
        assert value >= 0 and (kind == "ge" or value == 0), label
    return dict(rows=len(tests), variables=0, prism_facets=prisms,
                prism_vertices=32, prism_quadrilaterals=120, surplus_four_occupied=False)
