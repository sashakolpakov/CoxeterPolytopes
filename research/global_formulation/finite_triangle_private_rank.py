"""Bound a compact triangle's payment at the corner with the largest private set.

Use the three private sets U_a and their common pruned graph H from
finite_triangle_pruned. This time a corner is eligible whenever the two
marks lie in a single spherical component C_a of type A, B or D, in any
rank. An ineligible finite corner either is right or has marks in a
different spherical family. The latter can pay one at any marked pair.

The forests H-a are connected induced subgraphs of C_a. Any connected
subgraph of an A or B path is a path, with any double bond still terminal.
Any fork retained in a connected subgraph of D still has its two short
leaf arms. Hence the three-deletion proof applies regardless of the ranks
of H-a. The actual corner of rank r has |U_a|<=n-r, since the other
vertex components, including U_a, have total rank n-r.

If H is a tree with marked leaves, choose a with maximal |U_a|. The two
marks b,c in C_a are within |U_b|,|U_c| edges of leaves. Give them a unit
if each is within n-r of a leaf. If U_a is empty, all private sets are
empty, and the three leaf pairs can instead receive one third each.

If H is unicyclic and has an off-cycle branch or a nonsimple cycle bond
with no branch, the fork ball or terminal-bond neighborhood from the
parent proof supplies one. These subgraphs survive in the original C_a.
If H itself is a simple affine cycle, choose a with maximal |U_a|. It is
nonempty because the full marked component is indefinite. Either deleting
one of the other marks leaves a fork at a with both surviving marks in its
two-ball, or deleting a puts both its neighbors in the leaf neighborhoods
of C_a with radii |U_b| and |U_c|, each at most n-r. In particular the
rank of the charged corner in this latter case is strictly less than n.

Thus in each A/B/D component of rank r<n count the union of three sets
of pairs: both marks within n-r of leaves, both within two of a fork, or
both in the one-neighborhood of a terminal double bond. For rank n only
one third is needed for leaf pairs outside the two other sets: selecting
a maximal private set with r=n forces all three to be empty. In that
case there are no static spectators either, as the full vertex at a has
none, and all three marked corners have full rank n. In other spherical
families count all same-component pairs. Right and ideal triangle counts,
with the known overlapping long-cycle incidences removed, provide the
other allowances. This single inequality covers all component ranks,
all spherical forests and every product cusp.
"""
from fractions import Fraction as F
from math import comb

from . import conic, cycle_finite_endpoints, finite_triangle_completions as connected
from . import finite_triangle_pruned as pruned, shared_mixed_edges, supporting_counts
from .moments import Program


N = 57
BANK = "finite_triangle_private_rank_capacity"
SOURCES = (*pruned.SOURCES, "research/global_formulation/finite_triangle_private_rank.py")


def _cost(kind, rank):
    if kind not in ("A","B","D"):
        return comb(rank,2)
    graph = supporting_counts.labelled_graph(kind,rank)
    if rank == N:
        return sum(connected._weights(graph).values(),F(0))
    return len(pruned._paid_pairs(graph,N-rank))


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"]) != (N,N) or BANK in meta:
        raise ValueError("Expected dimension 57 and an unused private-rank capacity")
    if pruned.BANK not in meta:
        raise ValueError("Missing the private-branch parent")
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    row = conic.form(triangles=-1, triangle_right_corner=1, triangle_ideal_corner=1)
    for r in cycle_finite_endpoints.RANKS:
        row[f"long_cycle_{r}_two_ideal"] = -1
        row[f"long_cycle_{r}_one_ideal_one_right"] = -1
    for (kind, rank), slot in finite.items():
        weight = _cost(kind,rank)
        if weight:
            row[slot] = scale * weight / N**3
    if not row.keys() <= set(parent["variables"]):
        raise ValueError("Missing private-branch capacity coordinate")
    program = Program()
    program.ge(BANK,row)
    details = dict(n=N, complete_finite_types=len(finite), rank_dependent_leaf_radius="n-r",
                   uniform_connected_types=["A","B","D"], added_variables=0, added_scalar_rows=1)
    return conic.model(parent["variables"], [*parent["blocks"],*program.blocks], parent["equations"],
                       dict(meta, **{BANK:details})), details


def local_checks():
    types = shared_mixed_edges._types(False)
    for kind,rank in types:
        value = _cost(kind,rank)
        if not 0 <= value <= comb(rank,2):
            raise ValueError("Finite private-rank support is outside pair bounds")
        for k in range(1,pruned.MAX_K+1):
            if value > pruned._cost(kind,rank,k):
                raise ValueError("A threshold charge is unexpectedly sharper than the private-rank charge")
    expected = {("A",57):F(1,3), ("B",57):F(10,3), ("D",57):F(32,3),
                ("A",56):6, ("A",55):15, ("A",54):28, ("A",40):630}
    if any(_cost(*key) != value for key,value in expected.items()):
        raise ValueError("The private-radius or connected-rank controls changed")
    return dict(complete_spherical_types_checked=len(types), coefficientwise_threshold_comparisons=16*len(types),
                explicit_private_radius_controls={f"{k}{r}":c for (k,r),c in expected.items()})
