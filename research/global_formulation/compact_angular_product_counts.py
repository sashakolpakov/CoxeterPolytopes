"""Disjoint seven-dimensional products and their canonical eight-face parents."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_disjoint_child as child, compact_angular_model as am
from .compact_angular_links import HALF, curv, join

DESCRIPTION = "research/global_formulation/compact_angular_product_counts.md"
SUPPLEMENTS = (child.DESCRIPTION, *child.SUPPLEMENTS,
               "research/global_formulation/compact_angular_disjoint_child.py",
               "research/global_formulation/compact_angular_four_three.md")
PRODUCT = "link_product_7_43"
MARK = "link_g_8_3_0"
H4 = ("H", 4)


def clean(row):
    return {key: v for key, v in row.items() if v}


@lru_cache(None)
def missing(d, b):
    """Upper bound on disjoint pairs in an exact surplus class."""
    assert 8 <= d <= 10 and (3 if d == 8 else 4) <= b < d
    low = 2 if d == 8 else (4 if d == 10 or b <= 7 else 3)
    bounds = [0]
    for q in range(1, b-low+1):
        h = child.surplus.missing(d-1, b-q) if d == 8 else missing(d-1, b-q)
        cost = q*q
        if d == 8 and q == b-2:
            # All maximum-degree vertices are disjoint product facets.
            cost = q*(q-1)+int(b != 4)
        if d == 9 and b == 8 and q == 5:
            # At most one mark, so no neighbor can have degree five.
            cost = q*(q-1)
        bounds.append(min((d+b)*q//2, cost+h))
    return max(bounds)


def product_numbers():
    """Subfaces of one product from its two simplex factors."""
    return {j: sum(comb(5, a+1)*comb(4, j-a+1) for a in range(j+1)) for j in range(8)}


def occurrence_rows(n):
    """Charge components on product subfaces, other marked subfaces and q."""
    _, faces, _ = child.marked_face()
    q = frozenset(range(9))-{4}
    one = {S: D for S, D in faces.items() if 10 in S}
    other = {S: D for S, D in faces.items() if not S.intersection((9, 10)) and S != q}
    assert Counter(8-len(S) for S in one) == product_numbers()
    assert faces[q] == (H4, H4)
    A, B, C = (child.observed(n, cells) for cells in (one, other, {q: faces[q]}))
    for name in sorted(A.keys() | B.keys() | C.keys()):
        # Each product supplies A. Each mark supplies B. There are P-L distinct q's.
        row = {name: 1, PRODUCT: -A[name]-C[name], MARK: C[name]-B[name]}
        yield "ge", "product_counts_occurrence_"+name, clean(row)


def rows(n):
    assert n in (8, 9, 10)
    _, _, marked = child.marked_face()
    weight = Counter()
    marks = Counter()
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        P, L = prefix+PRODUCT, prefix+MARK
        marks[L] += 1
        if m == n-1:
            weight[L] += 2  # Both products of a contained mark release R.
        else:
            weight[P] += 1
        yield "ge", join("product_counts_mark", m), {P: 1, L: -2}
        for j, f in product_numbers().items():
            if m < n and j == 1:
                continue
            name = join("face_units", n-j) if m == n else (
                join("walk_vertex", m) if j == 0 else join("walks", m, "face", j))
            row = {name: 1, P: -f, L: 2*f-marked[j]}
            if j == 0 and m != n-1:
                row[P], row[L] = -21, 1
            yield "ge", join("product_counts_face", m, j), clean(row)
        # Two bounds on how many products the eight-face parents can contain.
        for degree in (False, True):
            row = {P: -(m-7), L: 2, prefix+"link_g_8_8_1": 1, prefix+"link_g_8_8_0": -2}
            for b in range(4, 8):
                tag = prefix+join("link_g", 8, b)
                if degree:
                    row[tag+"_0"] = b-1
                    row[tag+"_2"] = -Q(2, b)
                else:
                    row[tag+"_0"] = b-3
            yield "ge", join("product_counts_parents", m, int(degree)), row
        for d in range(8, m+1):
            for b in range(4, d):
                bound = missing(d, b)
                assert bound <= child.missing(d, b)
                if bound < child.missing(d, b):
                    tag = prefix+join("link_g", d, b)
                    yield "ge", "product_counts_pairs_"+tag, clean({
                        tag+"_2": 1, tag+"_0": bound-comb(b, 2)})
    yield from occurrence_rows(n)
    for kind, factor, bonus in (("energy", 135, 98), ("mass", 303, 90)):
        row = {"total": 8} if kind == "mass" else {
            join("energy", c, T): 8 for c, types in am.scope(n, False).items()
            for T in (child.E8, H4) if T in types}
        for key in weight.keys() | marks.keys():
            row[key] = -factor*weight[key]-bonus*marks[key]
        yield "ge", "product_counts_"+kind, row


def control(fixture):
    """Measure both products, their common exterior vertex and the original H8 counts."""
    F, _, dot, _, gram, V, rays, norms, actual = fixture.example()
    vertices = [frozenset(I) for I in V]
    faces = {frozenset(J) for I in vertices for j in range(9) for J in combinations(I, j)}
    graph = {i: {} for i in range(len(gram))}
    phi = F(HALF, HALF)
    for i, j in combinations(graph, 2):
        if frozenset((i, j)) in faces and gram[i][j].sign():
            assert -gram[i][j] in (1, phi)
            graph[i][j] = graph[j][i] = 3 if -gram[i][j] == 1 else 5
    types = {S: curv.split(graph, S) for S in faces}
    products = [i for i in graph if sum(frozenset((i, j)) in faces for j in graph if j != i) == 9]
    assert set(products) == {9, 10} and frozenset(products) not in faces
    outside, tips = [], []
    for i in products:
        inside = {S for S in faces if i in S}
        assert Counter(8-len(S) for S in inside) == product_numbers()
        tip, = (k for k, S in enumerate(vertices) if i in S and types[S] == (child.E8,))
        tips.append(tip)
        other, = (k for k, S in enumerate(vertices) if not S.intersection(products)
                  and types[S] == (H4, H4))
        outside.append(other)
    assert len(set(outside)) == 1 and len(set(tips)) == 2
    q = outside[0]
    t = phi*phi*phi
    t = t*t
    for p in tips:
        dist = -dot(rays[p], rays[q])
        assert dist.sign() > 0 and dist*dist == t*t*norms[p]*norms[q]
    assert (8*t-143).sign() > 0
    assert missing(8, 4) == 2 and missing(9, 5) == 3
    counts = Counter(8-len(S) for S in faces)
    base = dict(child.observed(8, types))
    base.update({join("face_units", 8-j): k for j, k in counts.items()})
    base.update({PRODUCT: len(products), MARK: 1})
    for b in range(4, 9):
        for j in (0, 1, 2):
            base[join("link_g", 8, b, j)] = 0
    array = list(rows(8))
    active = set()
    for _, centre, *_ in actual.values():
        delta = -dot(centre, centre)
        heights = [dot(centre, p)*dot(centre, p)/r for p, r in zip(rays, norms, strict=True)]
        point = {name: k*delta for name, k in base.items()}
        point["total"] = sum(heights, F(0))
        point[join("energy", 1, child.E8)] = sum((heights[i]-delta for i in tips), F(0))
        for c, allowed in am.scope(8, False).items():
            if H4 in allowed:
                point[join("energy", c, H4)] = heights[q]-delta if c == 2 else F(0)
        for kind, tag, row in array:
            assert kind == "ge" and row.keys() <= point.keys(), tag
            assert am.element_value(row, point, F).sign() >= 0, tag
            if any(point[x].sign() for x in row):
                active.add(tag)
    assert active
    return dict(rows=len(array), active_rows=len(active), products=len(products), faces=len(faces),
                centres=len(actual), shared_vertices=len(set(outside)), higher_rank_controls=False)
