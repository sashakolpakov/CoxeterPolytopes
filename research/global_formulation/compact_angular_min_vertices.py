"""Count eight-faces containing products and lift the vertex bounds by surplus."""
from itertools import combinations
from math import comb

from . import compact_angular_sections8 as sections
from .compact_angular_product_counts import MARK, PRODUCT
from .compact_angular_sections8 import combine, join

DESCRIPTION = "research/global_formulation/compact_angular_min_vertices.md"
SUPPLEMENTS = (sections.DESCRIPTION, *sections.SUPPLEMENTS,
               "research/global_formulation/compact_angular_sections8.py",
               "research/global_formulation/compact_angular_product_counts.py",
               "research/global_formulation/compact_angular_mark_transfer.md")


def face_minimum(prefix, dim, b, minimum):
    """Sum the h-vector, with g1 stored separately only in the unbounded class."""
    tag = prefix+join("link_g", dim, b)
    row = {join(tag, j): dim+1-2*j for j in range(2, dim//2+1)}
    row[tag+"_0"] = dim+1-minimum
    if b == dim:
        row[tag+"_1"] = dim-1
    else:
        row[tag+"_0"] += (dim-1)*(b-1)
    return row


def extension(n):
    assert n in (8, 9, 10)
    new, rows = [], []

    def put(tag, row):
        rows.append(("ge", "facet_minimum_"+tag, {k: v for k, v in row.items() if v}))

    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        lower = {prefix+PRODUCT: m-7, prefix+MARK: -2}
        upper = {k: -v for k, v in lower.items()}
        for b in range(4, 9):
            a = join("eight_with_product", m, b)
            new.append(a)
            tag = prefix+join("link_g", 8, b)
            count = tag+"_0"
            lower[a] = -1
            put(join("count", m, b), {count: 1, a: -1})
            if b < 8:
                upper[a] = b-3
                put(join("disjoint", m, b), {count: comb(b, 2), tag+"_2": -1, a: 2-b})
            else:
                upper.update({a: 1, tag+"_1": 1, count: -3})
            if b == 4 and n == 10:
                continue
            h = 64 if b == 4 else 72
            row = face_minimum(prefix, 8, b, h)
            row[a] = h-60
            put(join("eight", m, b), row)
        put(join("lower", m), lower)
        put(join("upper", m), upper)
        if m >= 9:
            for b in range(5 if n == 9 else 6, 10):
                h = (130 if b == 5 else 144) if n == 9 else 120
                put(join("nine", m, b), face_minimum(prefix, 9, b, h))
    if n == 9:
        put("whole", {"face_units_9": 1, "face_units_0": -130})
    if n == 10:
        vertex_cost = sections.tree_terms(n)[2]
        for i, price in enumerate(sections.prices()):
            put(join("developed", i), combine((1, vertex_cost), (130, price),
                                                (-130, {"face_units_1": 1})))
    assert len(rows) == len({label for _, label, _ in rows})
    return new, rows


def control(fixture):
    _, _, _, _, gram, vertices, *_ = fixture.example()
    pairs = {tuple(sorted(J)) for V in vertices for J in combinations(V, 2)}
    m = len(gram)
    products = [i for i in range(m) if sum(i in J for J in pairs) == 9]
    assert m == 11 and len(vertices) == 41 and len(products) == 2
    assert tuple(products) not in pairs
    new, rows = extension(8)
    values = {PRODUCT: len(products), MARK: 1}
    for b in range(4, 9):
        # The only eight-face has surplus three.
        values[join("eight_with_product", 8, b)] = 0
        for j in range(5):
            values[join("link_g", 8, b, j)] = 0
    for kind, label, row in rows:
        assert kind == "ge" and sum(values[k]*v for k, v in row.items()) == 0, label
    return dict(rows=len(rows), variables=len(new), marked_parents=1,
                products=len(products), unmarked_parents=0, vertices=len(vertices))
