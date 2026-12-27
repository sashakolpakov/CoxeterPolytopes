"""Two short paths in the native diagrams of an all-finite triangle.

Write a,b,c for the original sidewalls of a triangular two-face with three
finite vertices. Deleting any mark from the full supporting-and-side diagram
gives a spherical vertex diagram. Its full Gram matrix has a negative
direction: the projected sidewalls span the Lorentz three-space of the face.
Every pair of nodes survives some marked deletion, so its bond is a finite
Coxeter bond, including orthogonality. Take an inclusion-minimal indefinite
principal diagram L. It is connected, contains all three marks, and every
proper principal diagram is positive semidefinite. Chein (1969), p. 4, gives
the connected-diagram criterion and the Vinberg order bound |L| <= 10. If
every proper principal diagram is definite, L is compact Lanner, of order
at most five. Otherwise take one connected affine component T of a singular
proper principal diagram. Again it contains all marks, since removing any
one mark leaves a positive definite diagram. T has at most nine nodes.

At a finite corner charge one for a pair in the same component at graph
distance <=4. Also charge one at distance 5 or 6 if at least one member
is within one edge of a trivalent node in its component. Count each pair
at most once. Allow an additional two for every corner of a vertex with
a B component of rank >=6 or a spherical E component. These exceptions
cover the entire triangle as soon as one of its vertices qualifies.

If a connected graph with at most six nodes contains three marks, choose
a spanning tree and the minimal subtree containing them. At least two of
the marks are leaves of that subtree. After deleting either leaf, the
path between the remaining marks has at most four edges. This handles L
in the compact case, and T of order <=6, including the exceptional
affine F and G cases. An affine two-node parallel pair cannot hold three
marks. For T of order m=7,8,9, assume no exceptional vertex occurs:

* Affine A is a cycle. Its three cyclic gaps have sum m, so at least two
  are <=4. Each corresponding path avoids the opposite mark.
* Affine C is a path with heavy terminal bonds. Fix one heavy endpoint e.
  If any mark is at distance >=6 from e, deleting it preserves a connected
  heavy-bond path of at least six nodes. Its spherical host must be B of
  rank >=6 by classification. Thus the marks span at most five edges, and
  both consecutive gaps are <=4. In affine B the two short fork leaves
  cannot be marks: deleting one leaves a heavy-bond path of m-1 >=6
  nodes. The remaining marks lie on the stem. The same argument from its
  heavy endpoint puts them in a path segment of at most five edges.
* Affine E has arms (2,2,2), (1,3,3) or (1,2,5). Deleting a mark farther
  than two edges from the fork preserves a central subtree with three arms,
  at least two of length >=2. Its spherical host must be E. Hence the marks
  lie within two edges of the fork. At least two intermark paths avoid the
  opposite mark by the subtree-leaf argument, and have length <=4.
* In affine D, deleting a short leaf gives D_(m-1). A deletion on its
  spine gives D components, three-node paths, or singletons. In each
  surviving D of order <=8 the long arm has length <=5. A path between
  two vertices outside distance one of the fork has length <=3, and the
  whole tree has diameter <=6. Every connected pair therefore qualifies.
  The subtree-leaf argument again supplies two connected pairs.

Every path used above survives in the original marked deletion. Its length
is unchanged since the ambient spherical component is a tree. A trivalent
node in a connected deletion component remains trivalent in the ambient
spherical tree, by the degree bound. A heavy B path or E subtree can only
embed into the exceptional spherical types already charged. Each unordered
pair at a finite vertex represents just one two-face corner. Summing gives
2*T0 <= sum_C [W(C) + 2*binomial(n,2)*exceptional(C)] * N_C, where N_C
counts component occurrences in the common face units. Multiple exceptional
components at one vertex only increase the right hand side. The argument
requires no hypotheses on other vertices of the ambient polytope.
"""

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, data, shared_mixed_edges as mixed, supporting_counts
from .moments import Program


N = mixed.N
BANK = "finite_triangle_short_core"
DEMAND = "triangles_with_0_ideals"
SOURCES = (*mixed.SOURCES, "research/global_formulation/finite_triangle_short_core.py")
REFERENCE = "M. Chein (1969), pp. 4–5 and classification tables, https://www.numdam.org/item/M2AN_1969__3_3_3_0/"


def _distances(graph, start, deleted=None):
    distance = {start: 0}
    pending = [start]
    for node in pending:
        for neighbor in graph[node]:
            if neighbor != deleted and neighbor not in distance:
                distance[neighbor] = distance[node] + 1
                pending.append(neighbor)
    return distance


def _fork_neighborhood(graph, deleted=None):
    near = set()
    for i, row in enumerate(graph):
        if i == deleted:
            continue
        neighbors = set(row) - {deleted}
        if len(neighbors) == 3:
            near.update((i, *neighbors))
    return near


def _ordinary(distance, a, b, near):
    return distance <= 4 or (distance <= 6 and (a in near or b in near))


def _exceptional(kind, rank):
    return kind == "E" or (kind == "B" and rank >= 6)


@cache
def _cost(kind, rank):
    graph = data.graph(kind, rank)
    near = _fork_neighborhood(graph)
    pairs = sum(_ordinary(d, a, b, near) for a in range(rank)
                for b, d in _distances(graph, a).items() if a < b)
    return pairs + 2 * comb(N, 2) * _exceptional(kind, rank)


def row_form(parent):
    finite, _, scale, _ = mixed._populations(parent)
    if DEMAND not in parent["variables"]:
        raise ValueError("The all-finite triangle count is missing")
    row = {DEMAND: F(-2)}
    for (kind, rank), slot in finite.items():
        cost = _cost(kind, rank)
        if cost:
            row[slot] = scale * cost / N**3
    return row


def extend(parent):
    if BANK in parent["metadata"]:
        raise ValueError("The two-short-path capacity is already present")
    p = Program()
    p.ge(BANK, row_form(parent))
    details = dict(n=N, uniform_lift=__doc__, classification_reference=REFERENCE,
                   compact_core_max_order=5, affine_subcore_max_order=9,
                   added_variables=0, added_scalar_rows=1, accepted_bounds_changed=False)
    return conic.model(parent["variables"], [*parent["blocks"], *p.blocks],
                       parent["equations"], dict(parent["metadata"], **{BANK: details})), details


def _small_trees(graph):
    # Every finite tree arises by adjoining a leaf to a smaller tree, up
    # to relabelling. All insertion choices are retained, including repeats.
    if len(graph) >= 3:
        yield graph
    if len(graph) == 6:
        return
    for parent in range(len(graph)):
        child = [set(row) for row in graph] + [{parent}]
        child[parent].add(len(graph))
        yield from _small_trees(child)


def _deletion_profile(graph, deleted):
    remaining = set(range(len(graph))) - {deleted}
    exceptional = False
    ordinary = set()
    near = _fork_neighborhood(graph, deleted)
    while remaining:
        nodes = set(_distances(graph, min(remaining), deleted))
        remaining.difference_update(nodes)
        family = supporting_counts.family(graph, nodes)
        exceptional |= _exceptional(family[0], len(nodes))
        for a in nodes:
            for b, d in _distances(graph, a, deleted).items():
                if a < b and _ordinary(d, a, b, near):
                    ordinary.add((a, b))
    return ordinary, exceptional


def local_checks():
    tree_tests = 0
    for graph in _small_trees([set()]):
        for marks in combinations(range(len(graph)), 3):
            short = 0
            for deleted in marks:
                a, b = (node for node in marks if node != deleted)
                short += _distances(graph, a, deleted).get(b, 7) <= 4
            if short < 2:
                raise ValueError("A small connected spanning tree lost two short deletion paths")
            tree_tests += 1

    affine_tests = {}
    escaped_triples = 0
    for kind, rank in data.affine_types():
        if rank > 8:
            continue
        graph = supporting_counts.labelled_graph(kind, rank, affine=True)
        profiles = [_deletion_profile(graph, i) for i in range(len(graph))]
        tested = 0
        for marks in combinations(range(len(graph)), 3):
            score = 0
            for deleted in marks:
                ordinary, exceptional = profiles[deleted]
                pair = tuple(node for node in marks if node != deleted)
                score += (pair in ordinary) + 2 * exceptional
            if score < 2:
                raise ValueError(f"Two short paths failed on affine {kind}{rank} with marks {marks}")
            escaped_triples += any(profiles[i][1] for i in marks)
            tested += 1
        affine_tests[f"{kind}{rank}"] = tested
    if (set(key[0] for key in affine_tests) != set("ABCDEFG")
            or affine_tests["A1"] != 0 or affine_tests["E8"] != comb(9, 3)
            or escaped_triples == 0):
        raise ValueError("Incomplete coverage of the small affine families or their exceptional deletions")

    costs = {("A", 1): 0, ("A", 17): 58, ("B", 5): 10, ("D", 5): 10, ("D", 57): 227}
    populations = {("A", 1): F(1, 568), ("A", 17): F(3, 568), ("B", 5): F(1, 710),
                   ("D", 5): F(1, 2840), ("D", 57): F(1, 1420)}
    if any(_cost(*key) != cost for key, cost in costs.items()):
        raise ValueError("A short-path inventory at the recorded support changed")
    fixture = mixed._fixture()
    parent = conic.model([*fixture["variables"], DEMAND], [], (), fixture["metadata"])
    finite, _, scale, _ = mixed._populations(parent)
    row = row_form(parent)
    point = dict.fromkeys(row, F(0))
    point.update({finite[key]: mass * N**3 / scale for key, mass in populations.items()})
    supply = conic.value(row, point)
    point[DEMAND] = F(3221130061, 10280743200)
    if (supply != F(687, 1420) or conic.value(row, point) != supply - 2 * point[DEMAND]
            or supply >= 2 * point[DEMAND]):
        raise ValueError("The polygon zero-mixed witness supply, demand or scale changed")
    return dict(status="FINITE_TRIANGLE_SHORT_CORE_CHECKS_PASSED", small_tree_marked_triples=tree_tests,
                affine_marked_triples_by_type=affine_tests, triples_with_exceptional_deletion=escaped_triples,
                prior_zero_edge_supply=str(supply), prior_zero_edge_demand=str(2 * point[DEMAND]),
                classification_reference=REFERENCE, accepted_bounds_changed=False)
