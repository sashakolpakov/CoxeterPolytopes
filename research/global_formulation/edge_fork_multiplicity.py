"""Count D-type components in the same edge diagram at its two endpoints.

For d>=4 let L(E) count the connected components of the entire spherical
edge diagram E which have type D and rank at least d. A deletion of one
node in a connected spherical diagram yields at most one such component,
since the original diagram has at most one fork. All other components
of a finite vertex are left intact by this deletion. At a cusp each
edge direction deletes one node in EACH affine factor; the L's add.

Fix k>=2. For a finite endpoint of an edge with L>=k the participating
components belong to >=k distinct original finite hosts of total rank
at most n. Write B=floor(n/k)+1. It follows that the sum, over the
participating hosts of rank r, of max(0,B-r) is at least k*B-n>0.
Give each such host weight min(1,max(0,B-r)/(k*B-n)); their sum is at
least one. For a fixed host C count the n-r deletions outside C if C
itself qualifies, and the exact number of deletions in C that leave
a qualifying D. This bounds the number of these edge ends at a finite
vertex. In particular E-types are charged only for their actual deletions.

At an ideal end of an edge with L<k let l_i be the number of D carriers
in the deletion of its rank-r_i factor. Since sum r_i=R=n-1, for any
positive b with (k-1)b<R the sum of max(0,r_i-b*l_i) is at least
R-(k-1)b. Give factor i that deficit divided by R-(k-1)b, capped at one.
These weights pay one even after capping. Summing over all V link
vertices, each node deletion of the rank-r factor occurs V/(r+1) times.
This allows zero, one, or multiple D components per affine deletion.

Charge each mixed edge to its finite end if L>=k and to its ideal end
otherwise. Every one-ideal or two-ideal triangle has exactly two mixed
edges, and an edge belongs to exactly R two-faces (the edge link is
a simplex). Thus 2(T1+T2)/R is at most the two endpoint supplies
combined. The finite raw type count requires scale_F/n^3; the raw ideal
factor occurrence requires scale_I/n before averaging over its deletions.
All types, ranks, spectator products and unknown endpoint pairings are
allowed. The registered rows use d=4..8 and every possible k>=2 through
floor(R/d); the proof holds for any n. A small fixed set of b supports
at each k avoids generating a separate LP for each threshold.
"""
from fractions import Fraction as F
from functools import cache

from . import conic, shared_mixed_edges, supporting_counts, surviving_rank_population
from .moments import Program


N = shared_mixed_edges.N
R = N-1
BANK = "edge_fork_multiplicity"
THRESHOLDS = tuple(range(4,9))
SOURCES = (*surviving_rank_population.SOURCES, "research/global_formulation/surviving_rank_population.py",
           "research/global_formulation/shared_mixed_edges.py","research/global_formulation/supporting_counts.py")


@cache
def _signatures(kind,r,affine):
    graph = supporting_counts.labelled_graph(kind,r,affine)
    rows = []
    for deleted in range(len(graph)):
        remaining = set(range(len(graph)))-{deleted}
        components = []
        while remaining:
            first = remaining.pop()
            stack,nodes = [first],{first}
            while stack:
                following = remaining.intersection(graph[stack.pop()])
                remaining.difference_update(following)
                nodes.update(following)
                stack.extend(following)
            components.append((supporting_counts.family(graph,nodes),len(nodes)))
        rows.append(tuple(sorted(components)))
    return tuple(rows)


@cache
def _counts(kind,r,affine,d):
    return tuple(sum(k=="D" and s>=d for k,s in sig) for sig in _signatures(kind,r,affine))


def _finite_coefficient(kind,r,d,k):
    B = N//k+1
    if r>=B or r<d:
        return F(0)
    multiplicities = _counts(kind,r,False,d)
    if max(multiplicities)>1:
        raise ValueError("One original spherical component supplies two surviving forks")
    qualifying = (N-r)*int(kind=="D") + sum(multiplicities)
    return qualifying*min(F(1),F(B-r,k*B-N))


@cache
def _ideal_coefficient(kind,r,d,k,b):
    denom = R-(k-1)*b
    if b<1 or denom<=0:
        raise ValueError("Nonpositive cusp deficit denominator")
    # Cap in integer units before summing; only the final division is needed.
    numerator = sum(min(denom,max(0,r-b*j)) for j in _counts(kind,r,True,d))
    return F(numerator,(r+1)*denom)


def _supports(k):
    low,high = R//k,(R-1)//(k-1)
    return sorted({low,(low+high)//2,high})


def _form(parent,d,k,b):
    finite,ideal,sf,si = shared_mixed_edges._populations(parent)
    row = {"triangles_with_1_ideals":F(-2,R), "triangles_with_2_ideals":F(-2,R)}
    for (kind,r),slot in finite.items():
        weight = _finite_coefficient(kind,r,d,k)
        if weight:
            row[slot] = sf*weight/N**3
    for (kind,r),slot in ideal.items():
        weight = _ideal_coefficient(kind,r,d,k,b)
        if weight:
            row[slot] = si*weight/N
    return row


def extend(parent):
    meta = parent["metadata"]
    if surviving_rank_population.BANK not in meta or BANK in meta:
        raise ValueError("Expected the two-ended mixed triangle populations and a fresh fork family")
    program = Program()
    variables = set(parent["variables"])
    for d in THRESHOLDS:
        for k in range(2,R//d+1):
            for b in _supports(k):
                row = _form(parent,d,k,b)
                if not row.keys()<=variables:
                    raise ValueError("An undeclared population occurs in a mixed edge count")
                program.ge(f"edge_fork_multiplicity_d{d}_k{k}_b{b}",row)
    details = dict(dimension=N, fork_rank_thresholds=list(THRESHOLDS), cutoff_formula="2 <= k <= floor((n-1)/d)",
        ideal_deficit_supports={k:_supports(k) for k in range(2,R//min(THRESHOLDS)+1)},
        added_variables=0, added_scalar_rows=len(program.blocks),
        proof="research/global_formulation/edge_fork_multiplicity.py")
    return conic.model(parent["variables"],[*parent["blocks"],*program.blocks],parent["equations"],
                       dict(meta,**{BANK:details})),details


def local_checks():
    for r in (12,16):
        m = r+1
        for j,sig in enumerate(_signatures("D",r,True)):
            if j>=m-4:             # a fork leaf
                expect = [r]
            elif j in (0,r-4):     # one of the two fork centers
                expect = [r-2]
            else:                  # the two arms partition the remaining r nodes
                expect = [s for s in (j+2,r-2-j) if s>=4]
            if sorted(s for k,s in sig if k=="D")!=sorted(expect):
                raise ValueError("Native affine D deletion disagrees with the two-fork rank formula")
        if min(max(s for k,s in sig if k=="D") for sig in _signatures("D",r,True))!=r//2:
            raise ValueError("The guaranteed D carrier rank in an affine fork corridor is wrong")
    # Same spherical edge at two formal endpoints: delete the isolated A1
    # at the finite endpoint, or one leaf of every affine factor at the cusp.
    ideal_forest = (("D",12),("D",12),("D",16),("D",16))
    finite_forest = (*ideal_forest,("A",1))
    sig = sorted(t for kind,r in ideal_forest for t in _signatures(kind,r,True)[-1])
    if sig!=sorted(finite_forest[:-1]) or len([r for k,r in sig if k=="D" and r>=6])!=4:
        raise ValueError("The four-carrier control lacks a common native edge diagram")
    d,k,b = 6,4,18
    if any(_ideal_coefficient(t,r,d,k,b) for t,r in ideal_forest):
        raise ValueError("A guaranteed four-carrier cusp was charged on its ideal side")
    if sum(_finite_coefficient(t,r,d,k) for t,r in finite_forest)<1:
        raise ValueError("The admissible mixed edge has insufficient finite-end capacity")
    for t,r in (("A",1),("A",4),("A",17),("D",5),("D",16),("D",57),("E",6)):
        if _finite_coefficient(t,r,d,k)!=0:
            raise ValueError("A finite type without a suitable small D deletion was charged")
    # Each A1 factor in an all-A1 cusp contributes one half in this support.
    # A56 has no fork and its deficit is capped at one, including at every deletion.
    if (_ideal_coefficient("A",1,d,k,b),_ideal_coefficient("A",56,d,k,b))!=(F(1,2),F(1)):
        raise ValueError("Rank-deficit averaging or its cap changed units")
    fixture = shared_mixed_edges._fixture()
    row = _form(fixture,d,k,b)
    finite,ideal,sf,si = shared_mixed_edges._populations(fixture)
    if (row[finite["D",12]]!=sf*_finite_coefficient("D",12,d,k)/N**3
            or row[ideal["A",1]]!=si/(2*N) or row["triangles_with_2_ideals"]!=F(-2,R)):
        raise ValueError("The formal finite, link-vertex and triangle counts lost their common scale")
    supports = [(d,k,b) for d in THRESHOLDS for k in range(2,R//d+1) for b in _supports(k)]
    if (6,4,18) not in supports:
        raise ValueError("The separating native multiplicity support is missing")
    return dict(native_affine_fork_node_deletions_checked=13+17, matched_four_carrier_edge=True,
        deficient_cusp_and_rank_cap_checked=True, finite_and_ideal_scales_checked=True,
        all_candidate_threshold_supports=len(supports))
