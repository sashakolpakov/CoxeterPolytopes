"""Pay each triangle in its actual common supporting-white-rank bin.

The complete closed-triangle and private-rank endpoint theorems assign
total weight >=1 to every actual triangle: ideal and finite right corners
pay a unit and finite same-component pairs use their private-rank weight.
In a connected rank-n component the native weights are the leaf-pair,
fork-ball and terminal-bond weights of finite_triangle_completions. These
are consequences of simultaneous deletion of the three sidewalls from
one diagram. The same corner weights are valid separately in every bin,
since the supporting white diagram is shared by all three endpoints.

In dimension 57 a component of rank >28 is unique. If both marks are in
it, their exact bin (including the pooled low bin) is obtained by deleting
them inside it. Every spectator has rank <=28. Every other pair pays one
in the combined right-or-private budget: either its marks lie in distinct
components, or the same component has rank <=28 and all its nodes are
within n-r of a leaf, or that family pays for every pair. Subtracting the
missing private weight of the doubly marked giant pairs from the complete
finite corner count therefore gives the exact right-or-private census.

For a second bound reserve the parent's actual triangle right corners
jointly over any selected bins. On the acute side, doubly marked giant
pairs still use their exact private weight. A same-component pair in a
spectator leaves the giant untouched, so goes to the single bin r. At a
top/second state (T,s), with total spectator rank d, sum binom(size,2)
is maximized by floor(d/s) parts of size s and the remainder. Transferring
one node from the smaller of two nonfull parts to the larger increases
their sum of binomials; the extremizing partition is admissible. At a
small-only state the same bound plus binom(rank(T),2) goes to the low bin.
The resulting acute upper bounds and one right margin apply to any subset
of bins, independent of the point used to select a subset.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, finite_triangle_completions as connected, finite_triangle_private_rank as private
from . import finite_triangle_pruned as pruned, shared_mixed_edges as mixed
from . import shared_white_face_histogram as hist, supporting_counts
from . import surviving_rank_population as top, triangle_ratio_pricing as ranking, white_rank_payment as white
from .moments import Program


BANK = "closed_triangle_white_bins"
N, LOW, BINS = hist.N, hist.LOW, hist.BINS
SOURCES = tuple(sorted(set((*hist.SOURCES,*private.SOURCES,
    "research/global_formulation/closed_triangle_white_bins.py"))))


@cache
def _pairs(t):
    kind,r = t
    if not LOW < r <= N or kind not in ("A","B","D"):
        raise ValueError("Expected a complete high-rank spherical host")
    graph = supporting_counts.labelled_graph(kind,r)
    weights = (connected._weights(graph) if r == N else
               {pair:F(1) for pair in pruned._paid_pairs(graph,N-r)})
    available = {h:F(0) for h in BINS}
    missing = dict(available)
    for pair in combinations(range(r),2):
        h = max(LOW,white._maxpart(graph,pair))
        weight = weights.get(pair,F(0))
        available[h] += weight
        missing[h] += 1-weight
    if sum(available.values()) != private._cost(kind,r):
        raise ValueError("Bin totals changed the original private-rank charge")
    return available,missing


def _spectator_upper(d,s):
    if not s:
        if d:
            raise ValueError("Positive residual rank without its mandatory second component")
        return 0
    q,b = divmod(d,s)
    return q*comb(s,2)+comb(b,2)


def _bin_role(h,suffix):
    return f"{hist.BANK}_{h}_{suffix}"


def _forms(parent):
    finite,_,sf,_ = mixed._populations(parent)
    if hist.BANK not in parent["metadata"] or private.BANK not in parent["metadata"]:
        raise ValueError("Attach the common white-rank histogram and private-rank proof parent")
    unit = sf/N**3
    unconditional,acute = {},{}
    for h in BINS:
        # Finite corners in all faces of this bin, plus the ideal corners
        # on triangles in this bin, minus once the triangle population.
        row = {_bin_role(h,name):F(c) for name,c in zip(hist.FACE,(2,4,5,1),strict=True)}
        row[_bin_role(h,"quad_ideal_corner")] = F(-1)
        row[_bin_role(h,"residual_ideal_corner")] = F(-1)
        conditional = {_bin_role(h,"triangles"):F(-1),_bin_role(h,"triangle_ideal_corner"):F(1)}
        for t,v in finite.items():
            if t[1] > LOW:
                paid,miss = _pairs(t)
                if miss[h]:
                    row[v] = -unit*miss[h]
                if paid[h]:
                    conditional[v] = unit*paid[h]
        unconditional[h],acute[h] = row,conditional
    for kind,r,s in top._states(finite):
        count = _spectator_upper(N-r,s)
        if r <= LOW:
            count += comb(r,2)
        if count:
            h = max(LOW,r)
            if h not in acute:
                raise ValueError("An impossible uncut giant rank received a pair of outside marks")
            acute[h][ranking._state_name(kind,r,s)] = unit*count
    return unconditional,acute


def extend(parent,point=None):
    if BANK in parent["metadata"]:
        raise ValueError("Repeated joint triangle-white-rank rows")
    full,acute = _forms(parent)
    p = Program()
    for h,row in full.items():
        p.ge(f"{BANK}_all_corners_{h}",row)
    subsets = [(h,) for h in BINS]+[BINS]
    if point is not None:
        # Every subset gives a valid row, even when the parent point is
        # already cut by another family being appended in the same stage.
        selected = tuple(h for h in BINS if sum(c*F(point.get(v,0)) for v,c in acute[h].items()) < 0)
        if selected and selected not in subsets:
            subsets.append(selected)
    for bins in subsets:
        name = BANK+"_right_"+"_".join(map(str,bins))
        p.ge(name,conic.plus({"triangle_right_corner":F(1)},*(acute[h] for h in bins)))
    details = dict(n=N,bins=BINS,joint_right_subsets=subsets,added_variables=0,
                   added_scalar_rows=len(p.blocks),support_includes_every_finite_host=True)
    if point is not None:
        details["original_41_slack"] = sum(c*F(point.get(v,0)) for v,c in full[41].items())
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:details})),details


def local_checks():
    for kind in ("A","B","D"):
        for r in range(LOW+1,N+1):
            paid,miss = _pairs((kind,r))
            if sum(paid.values())+sum(miss.values())!=comb(r,2):
                raise ValueError("Native pair conservation failed")
    for kind in ("A","B","D"):
        if _pairs((kind,N))[0][41]:
            raise ValueError("A rank-57 connected triangle charge appeared in bin 41")
    # The second-rank bound is sharp for a packed and an all-singleton
    # remainder. In state (40,17) the one intact spectator is forced.
    if (_spectator_upper(17,17),_spectator_upper(28,13),_spectator_upper(28,1)) != (136,157,0):
        raise ValueError("Private-rank spectator packing changed")
    return dict(complete_giant_hosts=3*(N-LOW),grouped_private_census=True,
                connected_41_charge_zero=True,spectator_integer_extremum=True)
