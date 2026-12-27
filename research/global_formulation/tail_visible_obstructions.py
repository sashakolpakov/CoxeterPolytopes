"""Unlabelled negative Gram bonds in finite and cuspidal face stars.

Fix an ambient finite-volume Coxeter polytope, a positive-dimensional face,
and a vertex of that face. Eliminate the spherical diagram B of the walls
supporting the face. The inverse of each connected Gram block of B is
entrywise positive. Hence two active walls have a negative projected bond
exactly when a native path joins them with its interior in B.

The finite native components are trees with at most one trivalent vertex.
After pruning unused ends and suppressing white degree-two vertices, a
connected visible graph is a path or a marked tripod, possibly with its
white center replaced by a triangle. Its three ordered arm lengths fit
(1,1,k) or (1,2,4). Disconnected spherical graphs are arbitrary unions.
Every one of these unlabelled connected forms embeds in an affine host
(path in affine C, D in affine B, E in affine E8).

At a simple ideal face vertex, its link is a simplex in a product of
simplices. Exactly one factor varies. In that connected native affine
component the visible graph on all active marks is connected. A proper
induced subset of these marks has a spherical-visible graph: delete each
unselected active wall before eliminating the original B. The remaining
native diagram is a proper principal subdiagram of an irreducible affine
diagram. In particular a nonspherical induced subgraph must exhaust its
factor. At a general ideal face vertex this assertion holds separately for
each varying factor; disconnected graphs with affine-only components are
possible there. Passing to an actual subface changes B and can create new
bonds, a different operation from induced restriction.

In an affine cycle, d>=4 marks are visible in a chordless cycle. An affine
D with all four tips marked gives either a four-clique (no marked point
separates the forks), the native four-star of affine D4, or a tree with
two trivalent vertices and four short terminal arms, with either fork
optionally white. Fewer than four terminal tips leave a spherical host
after pruning an unused tip. In affine E6/E7/E8 the minimal tripod lengths
distinct from spherical ones are (2,2,2), (1,3,3), (1,2,5). Shortening any
arm gives a spherical shape. Every node other than the central branch is
therefore marked; the center may be white or marked. The labels returned
by classify distinguish these affine-only cases. The arguments apply at
arbitrary native rank and ambient dimension. The small atlas is indexed
only by the number of active walls and represents unlabelled graph support.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import comb, prod

from . import cubical_axis_partitions as axes
from . import data


SOURCES = tuple(sorted({*axes.SOURCES, "research/global_formulation/data.py",
                        "research/global_formulation/tail_visible_obstructions.py"}))
AFFINE_E = {(2, 2, 2): 6, (1, 3, 3): 7, (1, 2, 5): 8}


def edge(i, j):
    if i == j or min(i, j) < 0:
        raise ValueError("Expected distinct nonnegative wall indices")
    a, b = sorted((i, j))
    return 1 << (b*(b-1)//2+a)


@cache
def _pairs(d):
    return tuple((i, j, edge(i, j)) for j in range(d) for i in range(j))


def _validate(d, mask):
    if d < 1 or mask < 0 or mask.bit_length() > d*(d-1)//2:
        raise ValueError("Invalid labelled graph mask")


# Each orbit is filled once even when the caller supplies many labellings.
_ORBITS = {d: {} for d in range(1, 8)}


def canonical(d, mask):
    _validate(d, mask)
    if d not in _ORBITS:
        raise ValueError("Canonical atlas labels are implemented for one to seven walls")
    lookup = _ORBITS[d]
    if mask not in lookup:
        pairs = [(i, j) for i, j, bit in _pairs(d) if mask & bit]
        table = [[edge(i, j) if i != j else 0 for i in range(d)] for j in range(d)]
        orbit = {sum(table[p[i]][p[j]] for i, j in pairs) for p in permutations(range(d))}
        lookup.update(dict.fromkeys(orbit, min(orbit)))
    return lookup[mask]


def visible_mask(host, marks, blocked=()):
    """Retain marks, discard blocked nodes, and eliminate all remaining nodes."""
    marks = tuple(marks)
    vertices = set(range(len(host)))
    labels = {v: i for i, v in enumerate(marks)}
    excluded = set(blocked)
    if len(labels) != len(marks) or labels.keys() & excluded or (labels.keys() | excluded) - vertices:
        raise ValueError("Invalid active or blocked vertices")
    value = 0
    for i, start in enumerate(marks):
        seen = excluded | {start}
        frontier = [start]
        while frontier:
            node = frontier.pop()
            for neighbor in host[node] - seen:
                seen.add(neighbor)
                if neighbor in labels:
                    if i < labels[neighbor]:
                        value |= edge(i, labels[neighbor])
                else:
                    frontier.append(neighbor)
    return value


def _component_class(graph, component):
    size = len(component)
    degrees = sorted(len(graph[v]) for v in component)
    if size >= 4 and degrees == [2]*size:
        return "affine_A"
    if degrees in ([3]*4, [1, 1, 1, 1, 4]):
        return "affine_D"
    arms = axes._arms(graph, component)
    if axes._fits(arms, False):
        return "spherical"
    if arms == (1, 1, 1, 1):
        return "affine_D"
    if arms in AFFINE_E:
        return f"affine_E{AFFINE_E[arms]}"
    return "forbidden"


def classify(d, mask):
    """Each component is spherical-visible, uniquely affine-only, or forbidden."""
    _validate(d, mask)
    graph = [set() for _ in range(d)]
    for i, j, bit in _pairs(d):
        if mask & bit:
            graph[i].add(j)
            graph[j].add(i)
    return tuple(sorted(_component_class(graph, part) for part in axes._components(graph)))


def possible_simple_flag(d, mask, *, proper_subset=False):
    """Allows finite or ideal vertices; proper_subset retains the same supports."""
    classes = classify(d, mask)
    if all(c == "spherical" for c in classes):
        return True
    return not proper_subset and len(classes) == 1 and classes[0] != "forbidden"


def _tree(lengths):
    graph = [set() for _ in range(1+sum(lengths))]
    v = 1
    for length in lengths:
        last = 0
        for node in range(v, v+length):
            graph[last].add(node)
            graph[node].add(last)
            last = node
        v += length
    return graph


def _union(d, a, j, b):
    return a | sum(edge(p+d, q+d) for p, q, bit in _pairs(j) if b & bit)


@cache
def _connected(d):
    path = sum(edge(i, i+1) for i in range(d-1))
    spherical = {canonical(d, path)}
    affine_only = set()
    for white_center in (0, 1):
        total = d-1+white_center
        for a in range(1, total//3+1):
            for b in range(a, (total-a)//2+1):
                arms = (a, b, total-a-b)
                finite = axes._fits(arms, False)
                if not finite and arms not in AFFINE_E:
                    continue
                host = _tree(arms)
                visible = visible_mask(host, range(white_center, len(host)))
                (spherical if finite else affine_only).add(canonical(d, visible))
    if d >= 4:
        affine_only.add(canonical(d, path | edge(0, d-1)))
        # Affine D has four one-edge terminal arms; d-4 marks on the
        # spine fit between or on two forks in affine D_(d+1).
        host = data.graph("D", d+1, True)
        tips = [v for v, row in enumerate(host) if len(row) == 1]
        spine = sorted(set(range(len(host)))-set(tips))
        for internal in combinations(spine, d-4):
            affine_only.add(canonical(d, visible_mask(host, [*tips, *internal])))
        if d == 5:
            affine_only.add(canonical(d, sum(edge(0, i) for i in range(1, 5))))
    return frozenset(spherical), frozenset(spherical | affine_only)


@cache
def atlas(d):
    """Return (finite forests, single affine source) as canonical labelled masks."""
    if not 1 <= d <= 7:
        raise ValueError("The retained atlas supports one through seven active walls")
    connected, affine = _connected(d)
    finite = set(connected)
    for j in range(1, d):
        for a in _connected(j)[0]:
            for b in atlas(d-j)[0]:
                finite.add(canonical(d, _union(j, a, d-j, b)))
    return frozenset(finite), affine


def forcing_multiplicities(kind, rank, d):
    """Counts of affine-only graph flags on d marks in a single affine factor."""
    if d < 4:
        raise ValueError("Affine-only graph counts start at four marks")
    if d > rank+1:
        return {}
    if kind == "A":
        return {"affine_A": comb(rank+1, d)}
    if kind == "D":
        return {"affine_D": comb(rank-3, d-4)}
    if kind == "E" and d in (rank, rank+1):
        return {f"affine_E{rank}": 1}
    return {}


def cusp_forcing_counts(factors, d):
    """Simple d-face flags at one cusp, allowing all its invariant factors."""
    orders = [r+1 for _, r in factors]
    choices = prod(orders)
    totals = Counter()
    for kind, rank in factors:
        for label, count in forcing_multiplicities(kind, rank, d).items():
            totals[label] += choices//(rank+1)*count
    return dict(totals)


def local_checks():
    finite = (("A", 8), ("D", 8), ("E", 8))
    affine = (("A", 1), ("A", 2), ("A", 7), ("B", 7), ("C", 7),
              ("D", 4), ("D", 5), ("D", 9), ("E", 6), ("E", 7), ("E", 8))
    sightings = Counter()
    native_checks = Counter()
    for is_affine, hosts in ((False, finite), (True, affine)):
        for kind, rank in hosts:
            host = data.graph(kind, rank, is_affine)
            for d in range(2, min(7, len(host))+1):
                seen = Counter()
                for marks in combinations(range(len(host)), d):
                    mask = visible_mask(host, marks)
                    code = canonical(d, mask)
                    classes = classify(d, mask)
                    if code not in atlas(d)[int(is_affine)] or len(classes) != 1 or "forbidden" in classes:
                        raise ValueError("A native projection was rejected")
                    native_checks["affine" if is_affine else "finite"] += 1
                    if classes[0] != "spherical":
                        seen[classes[0]] += 1
                        for v in marks:
                            subset = [w for w in marks if w != v]
                            induced = visible_mask(host, subset, blocked=(v,))
                            if not possible_simple_flag(d-1, induced, proper_subset=True):
                                raise ValueError("Proper deletion of an affine-forcing pattern did not become spherical")
                expected = forcing_multiplicities(kind, rank, d) if is_affine and d >= 4 else {}
                if seen != Counter(expected):
                    raise ValueError("Native enumeration disagrees with the affine-only flag coefficient")
                sightings.update(seen)
    if cusp_forcing_counts((("E", 6), ("E", 6), ("C", 3)), 6) != {"affine_E6": 56}:
        raise ValueError("Repeated cusp factors lost product-of-simplices multiplicities")
    # The seven-mark net plus isolated vertex is possible in two cusp
    # factors. For a single simple-face star its disconnected graph fails.
    e6 = data.graph("E", 6, True)
    net = visible_mask(e6, range(1, 7))
    if (classify(7, net) != ("affine_E6", "spherical") or possible_simple_flag(7, net)
            or not possible_simple_flag(6, net) or possible_simple_flag(6, net, proper_subset=True)):
        raise ValueError("Simple and multi-factor cusp domains were conflated")
    # At d=2 a spherical pair can be disconnected; any two marks in a
    # single affine factor have a negative bond, including rank-one affine A.
    if atlas(2) != (frozenset({0, 1}), frozenset({1})):
        raise ValueError("Two-wall endpoint scope changed")
    return dict(native_markings=dict(native_checks), affine_only_sightings=dict(sightings),
                atlas_sizes={d: [len(x) for x in atlas(d)] for d in range(2, 8)},
                repeated_factor_flag_count=56, proper_induced_subsets_checked=True)
