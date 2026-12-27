"""Nested incidence rows for products of a four-simplex and a tetrahedron."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb

from . import compact_angular_links as links

DESCRIPTION = "research/global_formulation/compact_angular_four_three.md"


def linear(*terms):
    """Integer linear combination. Counter addition would drop negative entries."""
    total = Counter()
    for scale, expr in terms:
        for name, value in expr.items():
            total[name] += scale * value
    return {name: value for name, value in total.items() if value}


def totals(m, prefix):
    """D, V, G, L on the supporting face, including the pooled surplus."""
    assert 8 <= m <= 10
    D, V, G, L = {}, {}, {}, {}
    # Of the one- and two-extra-facet classes only 44 can occur here.
    # The parent already fixes that column to zero.
    if m == 8:
        D[prefix + "link_product_8_44"] = 25
    for b in range(3, m+1):
        tag = f"{m}_{b}"
        for A in links.partitions(m):
            if not 2 <= len(A) <= b:
                continue
            key = prefix + "face_groups_" + tag + "_" + links.token(A)
            if A.count(4) == 2:
                D[key] = 1
            if 4 in A and 3 in A:
                V[key] = 1
                G[key] = A.count(3)
            L[key] = comb(m, 2) - sum(comb(a, 2) for a in A)
        L[prefix + "link_quads_" + tag] = -4
    return D, V, G, L


def slice_rows(n, m):
    """Eliminate the number I of products whose extra wall is released."""
    assert 7 <= m <= n <= 10
    prefix = "" if m == n else f"walks_{m}_"
    P = {prefix + "link_product_7_43": 1}
    S3 = {f"surviving_{m}_3_3": 1}
    S4 = {f"surviving_{m}_4_4": 1}
    if m < n:
        N = {f"surviving_{m}_4_3": 1}
    if m == 7:
        if n == 8:
            yield "sources", linear((1, S3), (-16, P))
            yield "truncated", linear((1, N), (-4, P))
        else:
            yield "disconnected", linear((-1, P))
        return

    D, V, G, L = totals(m, prefix)
    yield "sources", linear((1, S3), (-16, P))
    # The upper bounds have the form expr >= factor * I.
    upper = [
        ("targets", D, 4),
        ("fours", linear((1, S4), (-20, P)), 5),
        ("corners", linear((1, L), (-1, V), (20, P)), 44),
        ("pairs", linear((1, L), (-4, D), (-1, V), (20, P)), 26),
    ]
    if m != n-1:
        # Connected walk supports imply I=P, also true in the whole chamber.
        yield "occupied", linear((1, V), (-16, P))
        for tag, expr, factor in upper:
            yield tag, linear((1, expr), (-factor, P))
        if m == 10:  # Only here can a four be paired with two threes.
            yield "all_pairs", linear((1, L), (-4, D), (-1, G), (10, P))
        return
    # In a facet, compare every upper bound to each lower bound on 4I.
    lower = [("zero", {}), ("truncated", linear((4, P), (-1, N))),
             ("occupied", linear((20, P), (-1, V)))]
    for tag, expr, factor in upper + [("products", P, 1)]:
        for source, bound in lower:
            row = linear((4, expr), (-factor, bound))
            if any(value < 0 for value in row.values()):
                yield tag + "_" + source, row


def rows(n):
    """Use only columns of the existing ordinary and walk-weighted face counts."""
    assert n in (8, 9, 10)
    for m in range(7, n+1):
        for tag, row in slice_rows(n, m):
            yield "ge", f"four_three_{m}_{tag}", row


def control(fixture):
    """Check the full eight-dimensional row array on each supporting face."""
    n = 8
    vertices = list(map(frozenset, fixture.example()[5]))
    faces = defaultdict(list)
    for v, I in enumerate(vertices):
        assert len(I) == n
        for r in range(n+1):
            for J in combinations(I, r):
                faces[frozenset(J)].append(v)
    assert len(faces) == 1411
    arrivals = {}
    for v, I in enumerate(vertices):
        for i in I:
            w, = set(faces[I-{i}]) - {v}
            arrivals[v, i], = vertices[w] - I

    data = {}
    for J, points in faces.items():
        m = n - len(J)
        if m < 7:
            continue
        groups = Counter()
        surviving = Counter()
        for v in points:
            full = Counter(arrivals[v, i] for i in vertices[v])
            kept = Counter(arrivals[v, i] for i in vertices[v]-J)
            A = tuple(sorted(kept.values(), reverse=True))
            assert max(A) <= 4
            groups[A] += 1
            for h, size in kept.items():
                surviving[f"surviving_{m}_{full[h]}_{size}"] += 1
        b = len(set().union(*(vertices[v] for v in points)) - J) - m
        cells = Counter()
        if b == 2:
            A, = groups
            assert A == (4, 3) and len(points) == 20
            cells["link_product_7_43"] = 1
        else:
            assert b >= 3
            tag = f"{m}_{min(m,b)}"
            for A, count in groups.items():
                cells["face_groups_" + tag + "_" + links.token(A)] = count
            cells["link_quads_" + tag] = sum(
                len(K) == n-2 and len(W) == 4 and J <= K for K, W in faces.items())
        data[J] = cells, surviving
    checks, products = Counter(), Counter()
    array = list(rows(n))
    for J, (_, surviving) in data.items():
        m = n-len(J)
        prefix = "" if m == n else f"walks_{m}_"
        observed = surviving.copy()
        for K, (cells, _) in data.items():
            if J <= K:
                observed.update({prefix+key: v for key, v in cells.items()})
        products[m] += observed[prefix + "link_product_7_43"]
        for kind, label, row in array:
            if not label.startswith(f"four_three_{m}_"):
                continue
            assert kind == "ge" and row
            value = sum(a*observed[key] for key, a in row.items())
            assert value >= 0, (label, J, value)
            checks[m] += 1
    assert len(data) == 12 and set(checks) == {7, 8}
    return dict(supports=len(data), product_incidences=dict(products),
                slice_row_tests=dict(checks))
