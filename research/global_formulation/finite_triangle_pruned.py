"""Triangle capacities after removing components private to each sidewall.

Fix integers n and k>=1 with n-3k>=9. A finite corner is eligible if its
two marks lie in one spherical component of rank at least n-k. Pay one
for a right triangle or any corner in a smaller component. It suffices
to examine a compact triangle with all three corners eligible.

In the native star of the triangle all marks lie in one component G,
since after each marked deletion the other marks remain connected.
Components outside G are positive definite, so G has a negative
direction by the triangle-normal argument in finite_triangle_completions.
For each mark a, let C_a be the component of G-a containing the other
marks, and U_a the remaining nodes of G-a. The eligible finite diagram
C_a has at least n-k nodes. Its complement U_a has at most k. Each
component of U_a attaches only at a. For b distinct from a, U_a can
reach a avoiding b, so U_a lies in C_b. Thus the three U_a are disjoint.

Remove all the U_a from G to give H. Each H-a is obtained from C_a by
pruning U_b,U_c, pendant subtrees attached to b,c. It is connected,
positive definite and has at least n-3k nodes. Thus every H-a is an A,
B or D tree; the equal-degree and tree-median arguments of the parent
apply to H even if H is positive semidefinite.

If the marked degree in H is one, at each corner the two surviving marks
are leaves of H-a. Reattaching their private subtrees puts them within k
edges of leaves of C_a: each nonempty attached tree has a leaf at most
its order away from the mark. If H is unicyclic with a hanging branch,
one H-a is D, with both surviving marks at distance at most two from its
fork, by the parent's cycle argument. It stays a fork in C_a. On a pure
cycle with a double bond the parent gives a corner with both marks in
the closed one-neighborhood of the surviving double bond. The full
spherical path C_a still contains this bond and these distances.

There is one extra possibility: H is a pure simple cycle. It is affine,
whereas G has a negative direction. Hence some U_a is nonempty. Mark a
has a hanging branch in G. Each OTHER deletion is within cyclic distance
two of a: a more distant deletion would retain the fork at a with two
arms of length at least two. If one other mark is distance two from a,
deleting it gives C_b a fork at a with both remaining marks within its
closed ball of radius two. If both others are at distance one, deleting
a makes the two marks endpoints of the remaining path H-a. Their private
subtrees put them within k of leaves in C_a as above.

Thus unit weight suffices for any pair in the k-neighborhood of the leaves,
in the two-neighborhood of a fork, or in the one-neighborhood of a double
bond, in each large component. Count their union. A pair in a small
component can supply one. Distinct two-faces at a finite vertex use
distinct wall pairs. Globally each triangle that escaped these cases
has either an ideal corner or a right corner, which gives the two actual
face-side charges. Every long-cycle triangle with two ideals gives a
duplicate ideal charge; every long-cycle triangle with an ideal and a
right corner also gives one duplicate. The parent counts both classes
exactly by rank. The inequalities below cover every finite forest and
product cusp, including triangles with small marked factors and large
spectator factors. There is no enumeration of vertex forests.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb

from . import conic, cycle_finite_endpoints, finite_triangle_completions as connected
from . import product_cycle_triangles, shared_mixed_edges, supporting_counts
from .moments import Program


N = 57
MAX_K = (N-9)//3
BANK = "finite_triangle_pruned_capacities"
SOURCES = (*connected.SOURCES, "research/global_formulation/finite_triangle_pruned.py")


def _paid_pairs(graph, k):
    pairs = set(connected._weights(graph))
    near = {i for i, adj in enumerate(graph) if len(adj) == 1}
    fringe = near.copy()
    for _ in range(k):
        fringe = {j for i in fringe for j in graph[i]} - near
        near.update(fringe)
    pairs.update(combinations(sorted(near), 2))
    return pairs


def _cost(kind, rank, k):
    if rank < N-k:
        return comb(rank, 2)
    return len(_paid_pairs(supporting_counts.labelled_graph(kind, rank), k))


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"], meta["upper_dimension"]) != (N,N) or BANK in meta:
        raise ValueError("Expected the original fixed dimension and a fresh pruned triangle family")
    if connected.BANK not in meta or product_cycle_triangles.BANK not in meta["moment_coordinates"]:
        raise ValueError("The connected triangle and long-cycle face models must be present")
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    program = Program()
    for k in range(1, MAX_K+1):
        row = conic.form(triangles=-1, triangle_right_corner=1, triangle_ideal_corner=1)
        for r in cycle_finite_endpoints.RANKS:
            row[f"long_cycle_{r}_two_ideal"] = -1
            row[f"long_cycle_{r}_one_ideal_one_right"] = -1
        for (kind, rank), slot in finite.items():
            weight = _cost(kind, rank, k)
            if weight:
                row[slot] = scale * weight / N**3
        if not row.keys() <= set(parent["variables"]):
            raise ValueError("Missing finite component population or triangular face count")
        program.ge(f"{BANK}_{k}",row)
    details = dict(n=N, private_branch_orders=list(range(1,MAX_K+1)), uniform_scope="n-3k>=9",
                   added_variables=0, added_scalar_rows=len(program.blocks))
    return conic.model(parent["variables"], [*parent["blocks"], *program.blocks], parent["equations"],
                       dict(meta, **{BANK:details})), details


def local_checks():
    # In a path the relevant nodes form the two end intervals, together
    # with the three terminal-bond nodes of B when the intervals miss one.
    expected = 0
    for k in range(1, MAX_K+1):
        for r in range(N-k, N+1):
            width = min(r,2*(k+1))
            if _cost("A",r,k) != comb(width,2):
                raise ValueError("Wrong near-leaf supply on a long path")
            # For k=1 only the third node of the double bond end is missing:
            # two extra pairs to that endpoint and its nearest neighbor.
            if _cost("B",r,k) != comb(width,2)+(2 if k==1 else 0):
                raise ValueError("Wrong near-leaf and double-bond union")
            expected += 2
    if _cost("A",N-1,1)+_cost("A",1,1) != 6:
        raise ValueError("An A56+A1 vertex should supply six same-component pairs at k=1")
    # A decorated affine cycle with a private pendant path of length k at
    # mark a. If the other marks are both neighbors of a, deleting a leaves
    # two ends; if one is distance two, deleting it leaves a trivalent node.
    checked = 0
    for k in range(1,MAX_K+1):
        for distance, branch_length in ((1,k),(2,1)):
            m = N+1-branch_length
            edges = [(i,(i+1)%m,3) for i in range(m)]
            edges.extend([(0,m,3), *((j,j+1,3) for j in range(m,N))])
            graph = connected._graph(N+1,edges)
            marks = (m-1,0,distance)
            missing = 0 if distance == 1 else 2
            component = set(marks)-{missing}
            stack = list(component)
            while stack:
                node = stack.pop()
                new = set(graph[node]) - component - {missing}
                component.update(new)
                stack.extend(new)
            nodes = sorted(component)
            index = {node:i for i,node in enumerate(nodes)}
            subgraph = [{index[j]:label for j,label in graph[i].items() if j in index} for i in nodes]
            pair = tuple(sorted(index[j] for j in marks if j != missing))
            kind = supporting_counts.family(subgraph,set(range(len(subgraph))))
            if kind != ("A" if distance == 1 else "D"):
                raise ValueError("The decorated-cycle control has the wrong spherical marked component")
            if pair not in _paid_pairs(subgraph,k):
                raise ValueError("A marked private branch lost its charge")
            checked += 1
    return dict(path_and_double_bond_costs_checked=expected, private_affine_core_controls=checked,
                controlled_private_order_range=[1,MAX_K], A56_plus_A1_capacity_at_one=6,
                graph_controls_are_not_polytope_realizability_claims=True)
