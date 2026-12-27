"""Finite endpoints available to triangles varying in a large affine cycle.

Delete the finite endpoint's extra wall y from its spherical rank-n forest.
For each resulting A_r path P with r >= 9, keep the incidence (edge, P).
When y belongs to P's original component, the component was a tree, so y
has one native contact j with P. Record that contact's bond label. Otherwise
P was an entire A_r component and there are n-r choices of y outside it.
Summing these component counts is exact even for repeated components.

Suppose the other endpoint is a cusp whose varying affine cycle restricts to
this path on the common edge. Let a be its deleted node. For an inside bond
of label 3 or 4 at j, the two square-two Schur tests bound d(j,k)(m-d(j,k))/m
by 2 or 1, respectively, for k=a and every other possible triangle mark b.
Here m=r+1 and a deleted contact (k=j) obeys the same distance bound. For
m>=10 the allowed radii are 2 and 1. The allowed set already contains a,
so it has at most 4 or 2 further marks b. For an outside deletion, the
affine positive kernel forces y to contact a, since it misses the whole
retained path. The same test then allows at most 4 choices of b. The
coarser common-wall test gives at most 8 marks per inside deletion.

row_forms returns extensive COUNTS before any flag multipliers. The raw
finite type bin uses the parent's integration scale and is multiplied by
scale/n^3 here, exactly as in shared_mixed_edges. All formulas count each
path separately even if two outputs of a single deletion are isomorphic.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache

from . import conic, shared_mixed_edges, supporting_counts


N = 57
RANKS = tuple(range(9, N))
SOURCES = ("research/global_formulation/cycle_finite_endpoints.py",
           "research/global_formulation/shared_mixed_edges.py",
           "research/global_formulation/supporting_counts.py",
           "research/global_formulation/finite_rank_packing.py",
           "research/global_formulation/data.py",
           "research/global_formulation/conic.py")


def _path_counts(graph):
    """Count all one-node deletions of a labeled spherical forest."""
    result = Counter()
    for y, neighbors in enumerate(graph):
        remaining = set(range(len(graph))) - {y}
        while remaining:
            first = remaining.pop()
            nodes, stack = {first}, [first]
            while stack:
                for neighbor in graph[stack.pop()]:
                    if neighbor in remaining:
                        remaining.remove(neighbor)
                        nodes.add(neighbor)
                        stack.append(neighbor)
            rank = len(nodes)
            if rank not in RANKS or supporting_counts.family(graph, nodes) != "A":
                continue
            contact = [label for j, label in neighbors.items() if j in nodes]
            if contact not in ([], [3], [4]):
                raise ValueError("Invalid native contact to a large spherical path")
            label = contact[0] if contact else 0
            result[rank, label] += 1
    return result


@cache
def _connected_census(kind, size):
    graph = supporting_counts.labelled_graph(kind, size)
    return _path_counts(graph)


def row_forms(parent):
    """Return counts by path rank, split into inside, inside3, inside4, outside."""
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    forms = {r: {"inside3": {}, "inside4": {}, "outside": {}} for r in RANKS}
    unit = scale / N**3
    for (kind, size), variable in finite.items():
        for (r, label), count in _connected_census(kind, size).items():
            if label not in (3, 4):
                raise ValueError("Internal deletion unexpectedly has no contact")
            forms[r][f"inside{label}"][variable] = count * unit
        if kind == "A" and size in RANKS:
            forms[size]["outside"][variable] = (N-size) * unit
    for values in forms.values():
        values["inside"] = conic.plus(values["inside3"], values["inside4"])
    return forms


def _classical_counts(kind, size, r):
    """Independent path/fork formulas per connected spherical factor."""
    if size <= r:
        return 0, 0
    if kind == "A":
        return 2, 0
    if kind == "B":
        return (0, 1) if size == r+1 else (1, 0)
    if kind == "D":
        return (2 if size == r+1 else int(size >= r+3)), 0
    return 0, 0


def local_checks():
    parent = shared_mixed_edges._fixture()
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    forms = row_forms(parent)
    if scale != N*N:
        raise ValueError("The arithmetic finite vertex fixture has unexpected units")
    checks = 0
    for (kind, size), variable in finite.items():
        for r, rows in forms.items():
            simple, double = _classical_counts(kind, size, r)
            outside = N-size if (kind, size) == ("A", r) else 0
            expected = dict(inside3=simple, inside4=double, inside=simple+double, outside=outside)
            for name, count in expected.items():
                if rows[name].get(variable, 0)*N != count:
                    raise ValueError(f"Finite-endpoint mismatch for {kind}{size}, rank {r}, {name}")
            checks += 1

    controls = {
        55: {"inside3": {("A",57):2, ("B",57):1, ("A",56):2, ("D",56):2},
             "inside4": {("B",56):1}, "outside": {("A",55):2}},
        56: {"inside3": {("A",57):2, ("D",57):2}, "inside4": {("B",57):1},
             "outside": {("A",56):1}},
    }
    for r, entries in controls.items():
        for name, counts in entries.items():
            expected = {finite[key]: F(c, N) for key, c in counts.items()}
            if forms[r][name] != expected:
                raise ValueError(f"The rank-{r} endpoint control failed for {name}")

    forests = [[("A", 57)], [("A", 28), ("A", 28), ("A", 1)],
               [("A", 55), ("B", 2)], [("B", 56), ("A", 1)],
               [("D", 30), ("A", 9), ("A", 9), ("A", 9)],
               [("A", 19), ("A", 19), ("A", 19)],
               [("E", 8), ("A", 9), ("H", 4), ("B", 36)]]
    for forest in forests:
        graph = []
        for kind, size in forest:
            offset = len(graph)
            graph.extend({offset+j: label for j, label in row.items()}
                         for row in supporting_counts.labelled_graph(kind, size))
        if len(graph) != N:
            raise ValueError("The finite vertex fixture has incorrect total rank")
        counts = _path_counts(graph)
        point = {v: N*count for v, count in Counter(finite[key] for key in forest).items()}
        for r, rows in forms.items():
            for label, name in ((0, "outside"), (3, "inside3"), (4, "inside4")):
                value = sum(c*point.get(v, 0) for v, c in rows[name].items())
                if value != counts[r, label]:
                    raise ValueError("Rank-57 forest deletion counts lost a multiplicity")

    windows = 0
    for r in RANKS:
        m = r+1
        for contact_square, radius in ((1, 2), (2, 1)):
            for d in range(m):
                if (contact_square*d*(m-d) <= 2*m) != (min(d, m-d) <= radius):
                    raise ValueError("The finite-edge Schur contact window changed")
                windows += 1
    return dict(finite_type_rank_pairs_checked=checks, finite_vertex_types=len(finite),
                path_ranks=len(RANKS), finite_integer_forests_checked=len(forests),
                top_rank_controls=[55, 56], schur_window_distances_checked=windows,
                finite_inside_and_outside_multiplicities_verified=True)
