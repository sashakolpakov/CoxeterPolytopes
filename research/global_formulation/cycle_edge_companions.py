"""Match the entire shared edge between a cycle cusp and a connected finite vertex.

At an ideal corner varying in affine A_r, an incident edge retains the path
A_r and a one-node deletion from EVERY spectator affine factor. Each deletion
has positive rank. At a connected finite endpoint the same edge is a one-node
deletion of A_n, B_n or D_n (n=57 here). After removing the tagged A_r from
this diagram, what remains is one component of rank s=n-1-r, with just one
exception: deleting the trivalent node of D_n leaves A_(n-3)+A1+A1.
We use all long-cycle ranks with a nonempty complement, 9 <= r <= n-2.

In the one-spectator case it has rank s. Fix the deleted spectator node z
and vary the pair of cycle marks. Both incident edges have exactly the same
unrooted component types. Only those z whose entire deletion fits one of
the connected finite endpoint diagrams can supply a corner with such an
endpoint. A pair of marks occurs once per choice of z in this product.
If V is its link vertex count, the eligible fraction is #good(z)/(s+1).
The source allowance is V times this fraction times the pair-weight degree
(sum over unordered cycle pairs divided by r+1). This argument includes
the one-spectator deletion A1+A1 when s=2. The only two-spectator case
has two rank-one factors, so their integrated count divided by two bounds
its eligible source mass. Summing over ALL factors of complementary rank
in the ideal measure is an upper bound: extra occurrences in unrelated
cusps only increase it. For r=s, the other factor is still well defined,
and swapping the two factors is injective on eligible tagged occurrences.

Every cycle triangle corner has a finite neighbor. Charge half to each
finite neighbor of a single-ideal triangle and one to the finite neighbor
of each corner of a two-ideal triangle. The parent triangle proof bounds
the received weight per tagged finite endpoint by 2,1,2 for simple,
double and outside contacts. The source can pay at most four pairs per
link vertex, since the cyclic mark separation is at most four. For the
direct-mark row use one pair per link vertex and at most two marked nodes
at each tagged finite edge end. The direct triangle degree includes both
corner incidences on a two-ideal triangle.

For each restricted paid/unpaid mode, charge each corner of a triangle or
quadrilateral in this mode once to any finite neighbor. Its other mark
specifies a unique two-face on that edge. Thus the total at a finite
edge/path is at most twice the corresponding unordered pair-weight degree.
On the source side every such corner occurs only once across these faces.
For all these rows split the charges between connected and disconnected
finite endpoints. Use the ideal spectator allowance on the first part and
the complete finite endpoint census, excluding rank-n components, on the
second. Raw ideal factor counts are multiplied by scale_I/n to get
integrated V per occurrence. The inherited finite endpoint forms already
include scale_F/n^3. The fixed-57 rows require no new variables.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache

from . import conic, cycle_finite_endpoints as ends, data
from . import product_cycle_quadrilaterals as quad, shared_mixed_edges, supporting_counts
from .moments import Program


N = ends.N
RANKS = tuple(r for r in ends.RANKS if r < N-1)
SOURCES = (*quad.SOURCES, "research/global_formulation/product_cycle_quadrilaterals.py",
           "research/global_formulation/product_cycle_triangles.py",
           "research/global_formulation/supporting_counts.py")


@cache
def _deletions(kind, rank, affine):
    """All native-labeled component multisets, keeping the number of deletions."""
    graph = supporting_counts.labelled_graph(kind, rank, affine)
    hist = Counter()
    for deleted in range(len(graph)):
        remaining = set(range(len(graph))) - {deleted}
        components = []
        while remaining:
            first = remaining.pop()
            nodes, stack = {first}, [first]
            while stack:
                adjacent = remaining.intersection(graph[stack.pop()])
                nodes.update(adjacent)
                remaining.difference_update(adjacent)
                stack.extend(adjacent)
            components.append((supporting_counts.family(graph,nodes), len(nodes)))
        hist[tuple(sorted(components))] += 1
    return hist


@cache
def _complements():
    allowed = {r: set() for r in RANKS}
    for family in ("A", "B", "D"):
        for signature in _deletions(family,N,False):
            for i,(kind,r) in enumerate(signature):
                if kind == "A" and r in allowed:
                    allowed[r].add(signature[:i]+signature[i+1:])
    return allowed


def _companion_forms(parent):
    _, ideal, _, scale = shared_mixed_edges._populations(parent)
    result = {}
    for r, allowed in _complements().items():
        s = N-1-r
        multi = {signature for signature in allowed if len(signature) != 1}
        if multi != ({(("A",1),("A",1))} if s == 2 else set()):
            raise ValueError("Unexpected complement of a tagged path at a connected finite vertex")
        weights = {}
        for (kind,rank),slot in ideal.items():
            if rank == s:
                hist = _deletions(kind,rank,True)
                good = sum(hist[signature] for signature in allowed)
                if good:
                    weights[slot] = scale*F(good,N*(s+1))
        if multi:
            weights[ideal["A",1]] = scale/F(2*N)
        result[r] = weights
    return result


def _rows(parent):
    finite, _, _, _ = shared_mixed_edges._populations(parent)
    connected = {finite[k,N] for k in ("A","B","D")}
    comp = _companion_forms(parent)
    endpoints = ends.row_forms(parent)
    literal = data.literal_module()
    rows = {}
    for r in RANKS:
        prefix = f"long_cycle_{r}_"
        used = {key:{slot:c for slot,c in form.items() if slot not in connected}
                for key,form in endpoints[r].items()}
        tags = conic.plus(used["inside"],used["outside"])
        single = conic.form(**{prefix+"one_ideal_no_right":1, prefix+"one_ideal_one_right":1})
        two = conic.form(**{prefix+"two_ideal":2})
        direct = conic.form(**{prefix+"one_ideal_direct_mark":1})
        all_tri = conic.plus(single,two)
        tri_budget = conic.plus(conic.times(2,used["inside3"]),used["inside4"],
                                conic.times(2,used["outside"]))
        rows[prefix+"companion_triangles"] = conic.plus(
            conic.times(4,comp[r]), tri_budget, conic.times(-1,all_tri))
        rows[prefix+"companion_direct_triangles"] = conic.plus(
            comp[r], conic.times(2,tags), conic.times(-1,conic.plus(direct,two)))
        restricted_tri = conic.plus(single,conic.times(-1,direct))
        if r == 11:
            restricted_tri = conic.plus(restricted_tri,conic.form(**{prefix+"triangle_exceptional_two":-1}))
        weights = quad._corner_counts(r,literal)
        for mode in ("restricted_paid","restricted_unpaid"):
            degree = weights[mode]
            if not degree:
                continue
            demand = conic.form(**{prefix+"quad_"+mode:1})
            if mode == "restricted_paid":
                demand = conic.plus(demand,restricted_tri)
            rows[prefix+"companion_triangles_and_quads_"+mode] = conic.plus(
                conic.times(degree,comp[r]),conic.times(2*degree,tags),conic.times(-1,demand))
    return rows


def extend(parent):
    meta = parent["metadata"]
    if quad.BANK not in meta["moment_coordinates"] or "cycle_edge_companions" in meta:
        raise ValueError("Expected the registered quadrilateral modes without companion rows")
    rows = _rows(parent)
    names = set(parent["variables"])
    program = Program()
    for label,row in rows.items():
        if not row.keys() <= names:
            raise ValueError(f"Missing population in {label}")
        program.ge(label,row)
    details = dict(dimension=N, cycle_ranks=list(RANKS), added_coordinates=0,
                   added_scalar_rows=len(program.blocks), connected_finite_types=["A57","B57","D57"],
                   exceptional_multiple_complement="A54 + A1 + A1",
                   shared_edge_data="complete native component multiset after deleting the tagged path",
                   proof="research/global_formulation/cycle_edge_companions.py")
    return conic.model(parent["variables"], [*parent["blocks"],*program.blocks], parent["equations"],
                       dict(meta,cycle_edge_companions=details)), details


def local_checks():
    allowed = _complements()
    for r, signatures in allowed.items():
        s = N-1-r
        expected = {(("A",s),)}
        if s >= 2:
            expected.add((("B",s),))
        if s >= 4:
            expected.add((("D",s),))
        if s == 2:
            expected.add((("A",1),("A",1)))
        if signatures != expected:
            raise ValueError("Connected A/B/D finite deletion disagrees with its path/fork formula")
    parent = shared_mixed_edges._fixture()
    finite,ideal,_,_ = shared_mixed_edges._populations(parent)
    supply = _companion_forms(parent)
    for r in RANKS:
        s = N-1-r
        if supply[r][ideal["A",s]] != 1:
            raise ValueError("Every deletion of the complementary affine cycle must qualify")
        for k,leaves in (("B",3),("C",2),("D",4)):
            if s >= 5 and supply[r].get(ideal[k,s],0) != F(leaves,s+1):
                raise ValueError("The complementary affine tree must use precisely its leaves")
    if (supply[54][ideal["A",1]] != F(1,2) or supply[54][ideal["C",2]] != 1
            or supply[54][ideal["G",2]] != F(2,3)):
        raise ValueError("The two-small-spectator or labeled rank-two exception changed")
    rows = _rows(parent)
    for k in ("A","B","D"):
        if any(finite[k,N] in row for row in rows.values()):
            raise ValueError("A connected endpoint leaked into the disconnected supply")
    row = rows["long_cycle_17_companion_triangles"]
    if row[finite["A",56]] != F(4,N) or row[ideal["D",39]] != F(4*4,40):
        raise ValueError("The explicit endpoint and product-link controls changed units")
    for r in (17,18,19,20):
        src = f"long_cycle_{r}_one_ideal_no_right"
        if rows[f"long_cycle_{r}_companion_triangles"][src] != -1:
            raise ValueError("The separated no-companion triangle must carry its full charge")
    return dict(connected_finite_node_deletions=3*N, all_cycle_ranks=len(RANKS),
                full_native_companion_spectra_checked=True, exceptional_rank_two_cases_checked=True,
                finite_and_ideal_scaling_checked=True, generated_rows=len(rows))
