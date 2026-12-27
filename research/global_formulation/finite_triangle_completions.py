"""Full-rank spherical diagrams at the three endpoints of a compact triangle.

For n >= 9 the connected spherical rank-n diagrams are A, B and D.
At a triangle with three such finite endpoint diagrams, let G be the graph
on the n-2 supporting and three side walls. Removing any marked sidewall
gives a connected tree. G is connected: an isolated side wall would give
a disconnected deletion at either other mark. Its Gram has a negative
direction: projection off the supporting walls gives the three normals
of a genuine hyperbolic triangle, which span its Lorentz three-space.
(Three dependent side covectors have a common projective intersection,
whereas the vertices of a genuine triangle are distinct.) In particular
G cannot be an all-simple chordless cycle, whose Gram is a Laplacian.
Every bond is seen in some deletion and hence is simple or double.

All three marks have the same degree d, by edge counting in each deletion.
If a mark x has three neighbors, remove x. The path between any pair of
those neighbors in the remaining tree, together with x, forms a cycle.
Each other mark hits every such path, as removing it gives a tree.
The three pairwise paths have exactly one common vertex (the tree
median), so the two other marks would coincide. Hence d is 1 or 2.

For d=1 the marks are distinct leaves, pairwise nonadjacent. Each of the
three corners sees two surviving leaves. Give every pair of leaves weight
1/3. For d=2 the graph is unicyclic and each mark lies on the unique
cycle, since deleting it destroys the cycle. If a cycle vertex v supports
an off-cycle branch, v is not marked. Every deletion must be within cyclic
distance two of v: otherwise the surviving fork would have two arms of
length at least two, impossible in A, B or D. At most two marks are at
distance one. Delete one at distance two. Both other marks are within
distance two of v in this deletion: reaching either along its arc of
length at most two cannot pass the deleted vertex. The surviving diagram
is D and v is its trivalent node. Give weight one to every pair in the
closed ball of radius two about that node. For a cycle of length three
there are only two positions besides v, so the branch case cannot occur.

On a pure cycle with a double bond uv, every deletion is a path. A
surviving double bond must be terminal in a B path. Each deletion is
therefore one of the consecutive cycle vertices u-1,u,v,v+1. Delete a
mark outside {u,v}. The other two marks are in the closed one-neighborhood
of the surviving bond in that B path. Give any such pair weight one.
These cases pay at least one per connected compact triangle.

Use the maximum of applicable weights for each pair. A finite vertex
with disconnected diagram may supply one for every corner. The full-rank
component bins count exactly the connected vertices. Ideal corners supply
one each; on each two-ideal long-cycle triangle one charge is redundant.
Its count is unique by the parent's closed-face lift. This covers every
finite forest and product cusp. One unordered wall pair at a finite vertex
specifies one actual two-face, so capacities summed over all finite wall
pairs bound the total contribution of participating triangular corners.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb

from . import conic, cycle_finite_endpoints, product_cycle_triangles, shared_mixed_edges, supporting_counts
from .moments import Program


N = 57
BANK = "finite_triangle_tree_capacity"
SOURCES = (*product_cycle_triangles.SOURCES, "research/global_formulation/product_cycle_triangles.py",
           "research/global_formulation/finite_triangle_completions.py")


def _weights(graph):
    leaves = [i for i, neighbors in enumerate(graph) if len(neighbors) == 1]
    weights = {tuple(sorted(pair)): F(1, 3) for pair in combinations(leaves, 2)}
    for i, neighbors in enumerate(graph):
        if len(neighbors) == 3:
            ball = {i, *neighbors}
            for node in neighbors:
                ball.update(graph[node])
            for pair in combinations(sorted(ball), 2):
                weights[pair] = F(1)
        for j, label in neighbors.items():
            if i < j and label != 3:
                ball = {i, j, *neighbors, *graph[j]}
                for pair in combinations(sorted(ball), 2):
                    weights[pair] = F(1)
    return weights


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"], meta["upper_dimension"]) != (N, N) or BANK in meta:
        raise ValueError("Expected dimension 57 without the finite triangle tree capacity")
    if product_cycle_triangles.BANK not in meta["moment_coordinates"]:
        raise ValueError("Missing the parent's two-ideal triangle counts")
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    ncorner = comb(N, 2)
    costs = {}
    row = conic.form(triangles=-1, triangle_ideal_corner=1)
    for r in cycle_finite_endpoints.RANKS:
        row[f"long_cycle_{r}_two_ideal"] = -1
    for (kind, rank), var in finite.items():
        if rank == N:
            weight = sum(_weights(supporting_counts.labelled_graph(kind, rank)).values(), F(0))
            costs[kind] = weight
        else:
            # The ranks in each disconnected vertex sum to N.
            weight = F(rank * ncorner, N)
        row[var] = scale * weight / N**3
    if set(costs) != {"A", "B", "D"} or not row.keys() <= set(parent["variables"]):
        raise ValueError("Missing a spherical rank-57 type or face coordinate")
    p = Program()
    p.ge(BANK, row)
    details = dict(ambient_rank=N, uniform_graph_lemma_minimum_rank=9, full_rank_costs=costs,
                   disconnected_vertex_capacity=ncorner, two_ideal_triangle_credit=True,
                   added_variables=0, added_scalar_rows=1)
    return conic.model(parent["variables"], [*parent["blocks"], *p.blocks], parent["equations"],
                       dict(meta, **{BANK:details})), details


def _graph(order, edges):
    result = [{} for _ in range(order)]
    for i, j, label in edges:
        result[i][j] = label
        result[j][i] = label
    return result


def _corner_weight_sum(graph, marks):
    total = F(0)
    for deleted in marks:
        nodes = [i for i in range(len(graph)) if i != deleted]
        index = {v:i for i,v in enumerate(nodes)}
        surviving = [{index[j]:lab for j,lab in graph[i].items() if j != deleted} for i in nodes]
        total += _weights(surviving).get(tuple(sorted(index[i] for i in marks if i != deleted)), 0)
    return total


def local_checks():
    expected = {"A":F(1,3), "B":F(10,3), "D":F(32,3)}
    for n in range(9,N+1):
        for kind, cost in expected.items():
            if sum(_weights(supporting_counts.labelled_graph(kind,n)).values()) != cost:
                raise ValueError("Unexpected connected vertex triangle capacity")
        full_tree = _graph(n+1, [(0,j,3) for j in range(1,5)]+[(j,j+1,3) for j in range(4,n)])
        ring = [(i,(i+1)%n,3) for i in range(n)]
        with_fork = _graph(n+1, [*ring,(0,n,3)])
        heavy_ring = _graph(n+1, [(i,(i+1)%(n+1),4 if i == 0 else 3) for i in range(n+1)])
        fixtures = ((full_tree, (1,2,3)), (with_fork, (n-1,1,2)), (heavy_ring, (0,1,2)))
        if any(_corner_weight_sum(graph, marks) < 1 for graph,marks in fixtures):
            raise ValueError("A three-deletion tree or cycle control lost its charge")
    parent = shared_mixed_edges._fixture()
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    meta = parent["metadata"]
    names = ["triangles","triangle_ideal_corner",
             *(f"long_cycle_{r}_two_ideal" for r in cycle_finite_endpoints.RANKS)]
    stub = conic.model([*parent["variables"],*names[2:]], [], (),
        dict(meta,moment_coordinates={**meta["moment_coordinates"],product_cycle_triangles.BANK:[]}))
    child, _ = extend(stub)
    entry = child["blocks"][0]["entries"][0][0]
    unit = -entry["triangles"]
    if unit <= 0:
        raise ValueError("The triangle charge has the wrong sign")
    for forest, expected_cost in (
            ([("A",N)],expected["A"]), ([("B",N)],expected["B"]), ([("D",N)],expected["D"]),
            ([("A",N-1),("A",1)],comb(N,2)), ([("D",19)]*3,comb(N,2))):
        cost = sum(entry[finite[k]] for k in forest)*N**3/(scale*unit)
        if cost != expected_cost:
            raise ValueError("The spherical forest capacity has incorrect units")
    if any(entry[v] != -unit for v in names[2:]) or entry[names[1]] != unit:
        raise ValueError("The ideal triangle subtraction has incorrect multiplicity")
    return dict(independent_full_rank_costs=expected, ranks_checked=[9,N],
                three_graph_fixtures_per_rank=True, actual_face_claim_for_graph_fixtures=False,
                disconnected_rank_partition_units_checked=True, two_ideal_credit_units_checked=True)
