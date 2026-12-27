"""Match every mixed triangle to finite corner and ideal factor supplies.

For a triangle with j ideals, 3-j is its number of finite corners. If j=0,
charge three units by the private-rank compact triangle proof: a right
triangle can pay three at its right corner, and an acute compact triangle
pays three times its ordinary private-rank pair weights. For j=1 charge
one unit from each finite corner along its edge towards the ideal. For j=2
each edge at the finite corner is mixed: charge half along each. There
is nothing to charge at j=3. A right finite corner on a mixed triangle
can instead supply one itself. Each actual right corner supplies at most
three and the known right single-ideal long-cycle triangles save two each.

At an acute finite corner both marks are in the same spherical component
C of rank r. Deleting mark y gives an edge whose diagram has at most
n-r+deg_C(y) connected components: the outside forest has rank n-r and
deleting a tree node leaves its degree many components. If this number
is at most k, the ideal endpoint has at most k affine factors. Indeed,
forming the edge in a product-of-simplices link removes one node from
each factor, leaving at least one positive-rank spherical component per
factor. Thus some factor at that cusp has rank at least h=ceil((n-1)/k).

For each good mixed edge send its prescribed charge to any such large
factor. At a cusp tagged with affine rank d, every link edge varies in a
unique factor. The total corners varying outside the tag is V*(n-1-d)/2,
where V is the number of link vertices. Each ideal corner receives at
most two units. If the tag is a long A cycle and varies at the corner,
nonright one-ideal triangles receive at most two per triangle; a right
one-ideal triangle receives at most one since its right finite corner
has already supplied itself. A two-ideal
triangle receives at most one in total. Its two ideal cycle ranks agree
by the parent's triangle completion theorem. For all other tags count
the pairs passing both common-wall triangle tests at the varying factor.
Each such pair occurs at V/(d+1) corners. Multiple qualifying factors
can only increase these upper bounds.

When the deletion bound exceeds k, a finite marked pair may pay up to one
for its mixed triangle. Since a given corner is on just one actual face,
use the maximum of that potential and its compact payment. These global
linear inequalities preserve the full spherical and affine families.
There is no selected vertex-forest or cusp-partition list. For a common
value of h only the largest k is needed: the source capacities coincide,
and fewer finite marked pairs require a fallback. All counts below are
in the parent's normalization by the number of two-faces.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, cycle_finite_endpoints as ends, finite_triangle_completions as connected
from . import finite_triangle_private_rank as private, finite_triangle_pruned as pruned
from . import product_cycle_triangles, shared_mixed_edges, supporting_counts, triangle_schur_capacity
from .moments import Program


N = 57
R = N-1
BANK = "mixed_triangle_companion_capacity"
SOURCES = (*private.SOURCES, *triangle_schur_capacity.SOURCES,
           "research/global_formulation/triangle_schur_capacity.py",
           "research/global_formulation/mixed_triangle_companions.py")


def thresholds():
    best = {}
    for k in range(1,R+1):
        best[(R+k-1)//k] = k
    return sorted(best.values())


@cache
def _finite_profiles(kind, rank):
    """Number of pairs by compact weight and maximum edge-component bound."""
    from collections import Counter
    if kind not in ("A","B","D"):
        # Every marked pair in an exceptional component already contributes
        # three to the compact capacity, exceeding its mixed charge.
        return {(3,0):comb(rank,2)}
    graph = supporting_counts.labelled_graph(kind,rank)
    if rank == N:
        weights = connected._weights(graph)
    else:
        weights = dict.fromkeys(pruned._paid_pairs(graph,N-rank),1)
    counts = Counter()
    for i,j in combinations(range(rank),2):
        upper = N-rank+max(len(graph[i]),len(graph[j]))
        counts[3*weights.get((i,j),0),upper] += 1
    return counts


def _finite_cost(kind,rank,k):
    return sum(count*max(compact,int(edge_bound>k))
               for (compact,edge_bound),count in _finite_profiles(kind,rank).items())


def _row(parent,k,eligible):
    finite, ideal, sf, si = shared_mixed_edges._populations(parent)
    h = (R+k-1)//k
    row = conic.form(triangles=-3, triangle_ideal_corner=1, triangle_right_corner=3)
    for r in ends.RANKS:
        row[f"long_cycle_{r}_one_ideal_one_right"] = -2
    for (kind,r),slot in finite.items():
        cost = _finite_cost(kind,r,k)
        if cost:
            row[slot] = sf*cost/N**3
    for (kind,r),slot in ideal.items():
        if r < h:
            continue
        # A raw ideal type occurrence times si/N integrates its V.
        weight = F(R-r)
        if kind == "A" and r in ends.RANKS:
            prefix = f"long_cycle_{r}_"
            row[prefix+"one_ideal_no_right"] = 2
            row[prefix+"one_ideal_one_right"] += 1
            row[prefix+"two_ideal"] = 1
        else:
            weight += 2*sum(eligible[kind,r])/(r+1)
        if weight:
            row[slot] = si*weight/N
    return {name:c for name,c in row.items() if c}


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"]) != (N,N) or BANK in meta:
        raise ValueError("Expected dimension 57 and a fresh mixed-triangle family")
    if private.BANK not in meta or product_cycle_triangles.BANK not in meta["moment_coordinates"]:
        raise ValueError("Missing the compact triangle capacity or closed-cycle triangle counts")
    eligible = triangle_schur_capacity.coefficients()
    program = Program()
    for k in thresholds():
        row = _row(parent,k,eligible)
        if not row.keys() <= set(parent["variables"]):
            raise ValueError("Missing a mixed triangle occupation or full type coordinate")
        program.ge(f"{BANK}_{k}",row)
    details = dict(n=N, edge_component_thresholds=thresholds(),
        ideal_factor_rank_minima=[(R+k-1)//k for k in thresholds()],
        added_variables=0, added_scalar_rows=len(program.blocks))
    return conic.model(parent["variables"],[*parent["blocks"],*program.blocks],parent["equations"],
                       dict(meta, **{BANK:details})), details


def local_checks():
    # Direct independent controls at connected endpoints. A/B paths have
    # deletion valence at most two. Only deleting the fork of D can attain
    # three; its noncompact uncovered marked pairs must then involve it.
    for k in thresholds():
        for kind in ("A","B","D"):
            graph = supporting_counts.labelled_graph(kind,N)
            marks = connected._weights(graph)
            exceptional = {i for i,neighbors in enumerate(graph) if len(neighbors)>k}
            untreated = sum((i in exceptional or j in exceptional) and (i,j) not in marks
                            for i,j in combinations(range(N),2))
            if _finite_cost(kind,N,k) != 3*private._cost(kind,N)+untreated:
                raise ValueError("Connected endpoint capacities lost a marked deletion")
    if (_finite_cost("A",N,2),_finite_cost("B",N,2),_finite_cost("D",N,3)) != (1,10,32):
        raise ValueError("Connected rank-57 compact costs have incorrect overlap")
    if any(_finite_cost(kind,r,k) < 3*private._cost(kind,r)
           for kind,r in shared_mixed_edges._types(False) for k in thresholds()):
        raise ValueError("The compact contribution was lost")
    # Link counts at every eligible factor: the number of incident corners
    # is V*R/2, split into V*d/2 varying and V*(R-d)/2 spectator. The sum
    # of two per single and one per twin agrees with finite-corner count.
    for ranks in ((56,),(53,3),(28,28),(19,19,18),(16,16,16,8),(1,)*56):
        V = 1
        for r in ranks:
            V *= r+1
        for r in ranks:
            varying = V//(r+1)*comb(r+1,2)
            spectator = sum(V//(s+1)*comb(s+1,2) for s in ranks) - varying
            if 2*int(spectator) != V*(R-r):
                raise ValueError("The tagged spectator incidence has an incorrect multiplicity")
        for k in thresholds():
            if len(ranks)<=k and max(ranks)<(R+k-1)//k:
                raise ValueError("The affine companion rank threshold fails on a valid product")
    fixture = shared_mixed_edges._fixture()
    finite,ideal,sf,si = shared_mixed_edges._populations(fixture)
    row = _row(fixture,2,triangle_schur_capacity.coefficients())
    for key,count in ((("A",N),1),(("B",N),10)):
        if row[finite[key]] != sf*count/N**3:
            raise ValueError("The finite corner pool changed scale")
    if (row[ideal["A",53]] != si*3/N or row.get(ideal["A",56],0)
            or row.get(ideal["D",16],0) or row[ideal["D",56]]<=0):
        raise ValueError("The ideal link-vertex scaling or eligibility changed")
    if (row["long_cycle_53_one_ideal_no_right"] != 2 or row["long_cycle_53_two_ideal"] != 1
            or row["long_cycle_53_one_ideal_one_right"] != -1 or row["triangle_right_corner"] != 3):
        raise ValueError("The mixed/compact triangle multiplicities changed")
    return dict(n=N, edge_thresholds=thresholds(), connected_A_B_D_deletions_checked=True,
                finite_and_ideal_scales_checked=True, product_link_multiplicities_checked=True,
                overlapping_triangular_charges_checked=True)
