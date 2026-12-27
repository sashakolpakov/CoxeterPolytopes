"""Ordinary corner counts and area bounds for each full retaining type."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_face_series as series
from . import compact_angular_lambert as lambert
from . import compact_angular_areas as areas
from . import compact_angular_divergence as div
from .compact_angular_face_series import am, combine, curv, join

DESCRIPTION = "research/global_formulation/compact_angular_polygon_types.md"
SUPPLEMENTS = (series.DESCRIPTION, lambert.DESCRIPTION, *series.SUPPLEMENTS,
               div.DESCRIPTION, "research/global_formulation/compact_angular_divergence.py",
               "research/global_formulation/compact_angular_areas.py",
               "research/global_formulation/compact_angular_face_series.py",
               "research/global_formulation/compact_angular_lambert.py",
               "research/global_formulation/compact_all_vertices.md",
               "research/global_formulation/compact_endpoint_reach.md")


@lru_cache(None)
def prices(n, T, i, j):
    """A pair in one irreducible. Pairs from distinct components cost zero."""
    assert i < j
    if T[1] == 2:
        return 1, 2 + int(T in (curv.I5, curv.I6, curv.IINF))
    length = am.paths(T)[i][j]
    _, upper = lambert.angle(T, i, j)
    second = (length == 1 or 4*upper > 1 or
              (length <= 7 and bool(lambert.possible(n, T, i, j))))
    return int(length <= 7), 1 + int(second) + int(2*upper > 1)


@lru_cache(None)
def marks(n, T):
    G = curv.weights(T)
    out = Counter()
    for i, j in combinations(range(T[1]), 2):
        left = curv.split(G, set(G)-{i, j})
        a, b = prices(n, T, i, j)
        out[series.monomial(left), a, b] += 1
    return out


def rows(n):
    assert n in (8, 9, 10)
    s = n-2
    epsilon = areas.area_floor()
    q4 = Q(1, 52)
    assert 0 < epsilon <= q4
    counts = series.transfers(n, False)
    terms = defaultdict(list)
    for V in series.indices(n):
        for T, mult in Counter(V).items():
            rest = list(V)
            rest.remove(T)
            for (left, a, b), copies in marks(n, T).items():
                U = tuple(sorted((*rest, *left)))
                terms[U].append((mult*copies*a, mult*copies*b, counts[n, V, 0]))
    for U in series.indices(s):
        C, N = counts[s, U, 0], counts[s, U, 2]
        # With nonnegative source counts, compare costs before expansion.
        low = any(b < 2*a for a, b, _ in terms[U])
        high = any(b > 2*a for a, b, _ in terms[U])
        if high or not low:
            first = combine((1, C), (-5, N), *((a, row) for a, b, row in terms[U]))
            yield "ge", join("polytype_path", s, *U), first
        if low:
            second = combine((2, C), (-10, N), *((b, row) for a, b, row in terms[U]))
            yield "ge", join("polytype_price", s, *U), second
        V = {join("div_volume", 2, *U): 1}
        for j, h, slope in ((3, epsilon, q4-epsilon), (4, q4, Q(1, 4)-q4)):
            row = combine((1, V), (j*slope-h, N), (-slope, C))
            yield "ge", join("polytype_area", j, *U), row


def control(fixture):
    """Compare the series calculation to charges on individual H8 polygons."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    data, direct, volume = Counter(), Counter(), Counter()
    faces = defaultdict(list)

    def record(I, components):
        A = tuple(sorted(T for T, _ in components))
        U = series.monomial(A)
        for (r, S), x in series.direct_angles(A).items():
            if r == n-2:
                volume[S] += (-1)**(n-len(I)+1)*x
        for mu in series.subset_counts(U):
            data[series.column(len(I), mu)] += 1/series.scale(mu)
        return U

    for I in vertices:
        found = am.match_components(I, G, types)
        record(I, found)
        where = {x: (h, i) for h, (_, nodes) in enumerate(found)
                 for i, x in enumerate(nodes)}
        for x, y in combinations(I, 2):
            p, i = where[x]
            q, j = where[y]
            cost = prices(n, found[p][0], *sorted((i, j))) if p == q else (0, 0)
            faces[tuple(sorted(set(I)-{x, y}))].append(cost)
    edges = {tuple(sorted(set(I)-{x})) for I in vertices for x in I}
    for I in edges:
        record(I, am.match_components(I, G, types))
    epsilon, q4 = areas.area_floor(), Q(1, 52)
    for I, corners in faces.items():
        U = record(I, am.match_components(I, G, types))
        m = len(corners)
        a = m-5+sum(x for x, _ in corners)
        b = 2*(m-5)+sum(y for _, y in corners)
        assert m >= 3 and min(a, b) >= 0
        direct[join("polytype_path", n-2, *U)] += a
        direct[join("polytype_price", n-2, *U)] += b
        direct[join("polytype_area", 3, *U)] -= epsilon+(m-3)*(q4-epsilon)
        direct[join("polytype_area", 4, *U)] -= q4+(m-4)*(Q(1, 4)-q4)
    for d, _, U, tag, signed in div.volume_table(n):
        if d == 2:
            assert volume[U] == series.value(signed, data) >= 0
            data[join("div_volume", tag)] = volume[U]
            for j in (3, 4):
                direct[join("polytype_area", j, *U)] += volume[U]
    array = list(rows(n))
    for kind, label, row in array:
        assert kind == "ge" and series.value(row, data) == direct[label] >= 0
    return dict(rows=len(array), variables=0, polygons=len(faces), edges=len(edges),
                corners=sum(map(len, faces.values())), area_floor=str(epsilon),
                area_units=str(sum(volume.values())), row_counts=dict(Counter(
                    label.split("_")[1] for _, label, _ in array)))
