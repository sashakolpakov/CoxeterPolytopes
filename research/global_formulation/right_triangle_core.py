"""Finite right corners and the surviving rank of every mixed edge.

Let a,b mark a finite right vertex of a triangle, in distinct components
C,D of its spherical diagram. Let x be the opposite sidewall. The star
on the supporting whites and three sidewalls is indefinite by projection
to the triangle. Each marked deletion is PSD: at an ideal vertex its
normals belong to the orthogonal space of a null ray. Thus each wall pair
has an ordinary Coxeter cosine (parallel pairs allowed). A minimal
indefinite principal subdiagram L is connected, contains all three marks,
and all its proper principal subdiagrams are PSD. Chein, Recherche des
graphes des matrices de Coxeter hyperboliques, 1969, p. 4, states the
exact diagram criterion: connected, neither finite nor affine, and each
vertex deletion a union of finite/affine diagrams. The corresponding
simplex has finite volume and order at most ten, the latter bound
attributed to Vinberg. The classification applies to L without assuming
the two-face or the entire star gives a Coxeter simplex.
https://www.numdam.org/item/M2AN_1969__3_3_3_0/

A simple path in L from a to b passes through x, since C,D are distinct
components in the deletion of x. It uses contacts p in C and q in D.
Its length is at most nine, so dist_C(a,p)+dist_D(b,q)<=7. C+x survives
upon deleting b. With norm-two roots, PSD implies u^t G_C^-1 u<=2 for
the contact magnitudes u. Inverse entries are nonnegative and u_p>=1,
so (G_C^-1)_pp<=2. In an all-finite triangle the inequality is strict.
Likewise for q. Multiple contacts at an ideal neighbor are allowed.

At a rank-r component with 2r>n the marked node must thus be within
distance seven of an eligible contact node. Allow any of its n-r partners.
All cross-component pairs not meeting a large component may pay. Their
total is exactly the total cross pairs minus sum_large r(n-r): at most
one large component occurs. The sum of r(n-r)/2 over all components is
the total cross pairs. This gives separate linear upper bounds on all
right triangle corners (weak test) and the right corners on compact
triangles (strict test).

For a mark y in rank-r component C, let e be the largest rank remaining
in C-y and c=n-r+deg_C(y). Its actual mixed edge has at most c connected
components and a spherical component of rank e if e>0. Each component
comes from a deletion in one cusp factor, and every factor contributes
at least one component. Hence some factor of the cusp at this edge has
rank at least max(e,ceil((n-1)/c)). Use this test for every acute finite
corner in the mixed triangle proof. If either marked deletion can miss
the threshold, its finite mixed capacity is at most one. Take the maximum
with its compact charge since a corner belongs to only one face. Right
finite corners contribute at most one on mixed triangles, three on compact
triangles. Thus both the parent right allowance and all right corners plus
twice the strict compact-right bound are valid. All finite forests, cusp
products and possible ranks are covered.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations

from . import conic, cycle_finite_endpoints as ends, finite_triangle_completions as connected
from . import finite_triangle_pruned as pruned, mixed_triangle_companions as mixed
from . import shared_mixed_edges, supporting_counts, triangle_schur_capacity
from .moments import Program


N = 57
R = N-1
BANK = "right_triangle_core_and_mixed_rank"
SOURCES = (*mixed.SOURCES, "research/global_formulation/right_triangle_core.py",
           "manuscripts/finite_volume57_consolidated.tex")


@cache
def _near(kind,rank,strict):
    graph = supporting_counts.labelled_graph(kind,rank)
    if kind == "A":
        diagonal = [F(i*(rank+1-i),rank+1) for i in range(1,rank+1)]
    elif kind == "B":
        diagonal = [*range(1,rank),F(rank,2)]
    elif kind == "D":
        diagonal = [*range(1,rank-1),F(rank,4),F(rank,4)]
    else:
        raise ValueError("Unexpected large finite component")
    eligible = {i for i,d in enumerate(diagonal) if d<2 or (not strict and d==2)}
    reached = set(eligible)
    for _ in range(7):
        reached.update({j for i in reached for j in graph[i]})
    return len(reached)


def _right_cost(kind,rank,strict):
    cross = F(rank*(N-rank),2)
    if 2*rank <= N:
        return cross
    return cross - (N-rank)*(rank-_near(kind,rank,strict))


@cache
def _acute_profiles(kind,rank):
    if kind not in ("A","B","D"):
        return mixed._finite_profiles(kind,rank)
    graph = supporting_counts.labelled_graph(kind,rank)
    deleted = shared_mixed_edges._deletions(graph)
    if rank == N:
        weights = connected._weights(graph)
    else:
        weights = dict.fromkeys(pruned._paid_pairs(graph,N-rank),1)
    forced = []
    for i,adj in enumerate(graph):
        max_components = N-rank+len(adj)
        if max_components <= 0:
            raise ValueError("A rank-56 edge has a positive number of components")
        forced.append(max(deleted[i][0], (R+max_components-1)//max_components))
    profiles = Counter()
    for i,j in combinations(range(rank),2):
        profiles[3*weights.get((i,j),0),min(forced[i],forced[j])] += 1
    return profiles


def _acute_cost(kind,rank,h):
    return sum(count*max(compact,int(lower<h)) for (compact,lower),count
               in _acute_profiles(kind,rank).items())


def _forms(parent,eligible):
    finite,ideal,sf,si = shared_mixed_edges._populations(parent)
    unit = sf/N**3
    strong,weak = {},{}
    for (kind,rank),slot in finite.items():
        for strict,form in ((True,strong),(False,weak)):
            cost = _right_cost(kind,rank,strict)
            if cost:
                form[slot] = unit*cost
    forms = {"right_triangle_all_core_capacity":conic.plus(weak,conic.form(triangle_right_corner=-1))}
    for h in range(2,R+1):
        row = conic.form(triangles=-3,triangle_ideal_corner=1)
        for (kind,rank),slot in finite.items():
            cost = _acute_cost(kind,rank,h)
            if cost:
                row[slot] = unit*cost
        for (kind,rank),slot in ideal.items():
            if rank < h:
                continue
            weight = F(R-rank)
            if kind == "A" and rank in ends.RANKS:
                prefix = f"long_cycle_{rank}_"
                row[prefix+"one_ideal_no_right"] = 2
                row[prefix+"one_ideal_one_right"] = 1
                row[prefix+"two_ideal"] = 1
            else:
                weight += 2*sum(eligible[kind,rank])/(rank+1)
            if weight:
                row[slot] = si*weight/N
        parent_right = conic.form(triangle_right_corner=3)
        for rank in ends.RANKS:
            parent_right[f"long_cycle_{rank}_one_ideal_one_right"] = -2
        forms[f"mixed_triangle_surviving_rank_{h}"] = conic.plus(row,parent_right)
        forms[f"mixed_triangle_compact_right_rank_{h}"] = conic.plus(
            row,conic.form(triangle_right_corner=1),conic.times(2,strong))
    return forms


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"]) != (N,N) or mixed.BANK not in meta or BANK in meta:
        raise ValueError("Expected the fixed-57 mixed triangle family without right-core bounds")
    p = Program()
    forms = _forms(parent,triangle_schur_capacity.coefficients())
    for name,row in forms.items():
        if not row.keys() <= set(parent["variables"]):
            raise ValueError("Unregistered triangle capacity coordinate")
        p.ge(name,row)
    details = dict(n=N, minimum_factor_ranks=[2,R], order_bound=10, path_distance_budget=7,
                   source="M. Chein (1969), Introduction, p. 4",
                   added_variables=0, added_scalar_rows=len(p.blocks))
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(meta,**{BANK:details})), details


def local_checks():
    for rank in range(29,N+1):
        if (_near("A",rank,True),_near("B",rank,True),_near("D",rank,True)) != (18,8,8):
            raise ValueError("Incorrect strict contact neighborhoods")
        if (_near("A",rank,False),_near("B",rank,False),_near("D",rank,False)) != (18,9,9):
            raise ValueError("Incorrect weak contact neighborhoods")
    fixtures = [
        ([("D",39),("A",18)],8*18,9*18),
        ([("D",40),("A",17)],8*17,9*17),
        ([("A",57)],0,0),
        ([("D",29),("A",14),("A",14)],8*28+14**2,9*28+14**2),
        ([("A",19)]*3,3*19**2,3*19**2)]
    for forest,strict,weak in fixtures:
        if (sum(_right_cost(k,r,True) for k,r in forest),
                sum(_right_cost(k,r,False) for k,r in forest)) != (strict,weak):
            raise ValueError("Cross-component pair accounting failed on a finite forest")
    for kind,rank,h in (("A",57,28),("D",40,19),("D",39,19)):
        if _acute_cost(kind,rank,h) != 3*mixed.private._cost(kind,rank):
            raise ValueError("A large surviving component failed its triangle control")
    fixture = shared_mixed_edges._fixture()
    finite,_,sf,_ = shared_mixed_edges._populations(fixture)
    forms = _forms(fixture,triangle_schur_capacity.coefficients())
    weak = forms["right_triangle_all_core_capacity"]
    if (weak["triangle_right_corner"] != -1 or
            weak[finite["D",39]]+weak[finite["A",18]] != 9*18*sf/N**3):
        raise ValueError("The finite vertex units in the right-core bound changed")
    return dict(classification_reference="Chein (1969), p. 4",
                ranks_checked=[29,57], connected_contact_neighborhoods_checked=True,
                cross_component_forest_controls=len(fixtures), surviving_deletion_rank_controls=3,
                right_corner_units_checked=True)
