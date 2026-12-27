"""Shared Gram obstruction on a one-cusp quadrilateral with three right angles.

Take square-two outward normals a,b,c,d in cyclic order, with a,b at the cusp.
Project off all supporting walls with spherical Gram B. A projected zero
forces both the native contact and its Schur correction to vanish: the former
is nonpositive and the latter nonnegative. On every connected component B^-1
is entrywise positive (inverse of an irreducible positive definite M-matrix).
Suppose a and b touch exactly the same components of B. Rightness at bc,da
then gives zero Schur correction also for ac,bd. Both opposite products are
therefore native. Both are nonzero, since the opposite lines have a common
perpendicular along the intervening finite side (d for a,c; c for b,d).
Every nonzero native Coxeter contact has magnitude at least one.

Write alpha,beta for the projected squares of a,b and u,v for the magnitudes
of the normalized opposite products. The unit diagonal projected Gram has
adjacent entries -1,0,0,0. Rank at most three gives
(u^2-1)(v^2-1)=1. Opposite projected squares are at most two, hence
u^2>=1/(2 alpha) and v^2>=1/(2 beta). For alpha+beta<=1/2 both lower
bounds exceed one. Their product after subtracting one from each is >=1,
strictly when alpha+beta<1/2. Thus strict inequality excludes this quad.
At equality both opposite squares must be two. Positive definiteness of the
full B then forces c,d to be orthogonal to ALL whites, including spectators.
Also c is orthogonal to b and d to a. Each finite endpoint next to the
cusp must therefore delete an isolated A1 to give their common mixed edge.

At a cusp all spectator whites are orthogonal to the two marks. In its
varying factor every cyclic pair meets the same white components. The two
Schur diagonals equal 1/k+1/(m-k) by path elimination. For an affine tree
two leaves also have common support; any nonleaf mark has a branch touched
by it alone. Compute the squares by one- and two-deletion determinants.
Every other pair is allowed. A mixed edge sees each other node of each
simplex factor once, and every one-cusp quad flag is counted twice at its
cusp. Bound bad-pair counts below in each actual native cusp deletion role.
On a non-Lambert one-cusp quad charge its two flags to a missing right
angle. Other polygon statuses use their ideal-neighbor degree bounds. At
equality the Lambert flags must use physical A1-deletion mixed edges: bound
their reuse by maximizing the number of boundary partners in one node per
factor subject to the total cusp rank. All factors and all polygons occur.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import prod

from . import conic, data, edge_fork_multiplicity as forks, mixed_edge_forest_transport as transport
from . import polygon_vertex_status as status, product_cycle_quadrilaterals as cycle
from . import quad_local_cover as local, quad_shared_wall_cuts as flags
from . import shared_mixed_edges as mixed, supporting_counts, triangle_affine_mark_ratios as minors
from .moments import Program


BANK = "lambert_quad_capacity"
N = transport.N
SOURCES = tuple(sorted(set((*flags.SOURCES,*minors.SOURCES,
    "research/global_formulation/lambert_quad_capacity.py",
    "research/global_formulation/triangle_affine_mark_ratios.py"))))


def _subforest_det(graph,removed):
    nodes = [i for i in range(len(graph)) if i not in removed]
    index = {i:k for k,i in enumerate(nodes)}
    return minors._forest_det([{index[j]:label for j,label in graph[i].items() if j in index} for i in nodes])


def _cycle_sum(m,k):
    return F(2*m,k*(m-k))


@cache
def _restricted_pairs(kind,r):
    """Every pair outside this strict-or-equality census is admitted."""
    m = r+1
    if kind=="A":
        return tuple((a,b,_cycle_sum(m,b-a)==F(1,2)) for a,b in combinations(range(m),2)
                     if _cycle_sum(m,b-a)<=F(1,2))
    graph = supporting_counts.labelled_graph(kind,r,True)
    leaves = [i for i,row in enumerate(graph) if len(row)==1]
    cofactors = {i:_subforest_det(graph,{i}) for i in leaves}
    result = []
    for a,b in combinations(leaves,2):
        diagonal_sum = (cofactors[a]+cofactors[b])/_subforest_det(graph,{a,b})
        if diagonal_sum<=F(1,2):
            result.append((a,b,diagonal_sum==F(1,2)))
    return tuple(result)


@cache
def _literal():
    return data.literal_module()


def _color(kind,r,a,b):
    m = r+1
    distance = min(b-a,m-b+a) if kind=="A" else flags.coarse._distances(data.graph(kind,r,True),a)[b]
    if kind=="A" and m>=14:
        paid = distance<=5
    elif m<=17:
        paid = (a,b) in local._small_paid(kind,m)
    else:
        paid = bool(_literal().affine_weight(kind,m,a,b))
    return "regular" if paid else "coarse_only" if m<=17 or distance<=9 else "unpaid"


@cache
def _edge_capacities():
    colors = (*flags.COLORS,"all")
    source = {(color,weak):{} for color in colors for weak in (False,True)}
    maxima = {color:[0]*N for color in colors}
    for key in mixed._types(True):
        kind,r = key
        pairs = _restricted_pairs(kind,r)
        if not pairs:
            continue
        counts = {color:[[0,0] for _ in range(r+1)] for color in colors}
        for a,b,bound in pairs:
            for color in (_color(kind,r,a,b),"all"):
                counts[color][a][bound] += 1
                counts[color][b][bound] += 1
        groups = defaultdict(list)
        for a,sig in enumerate(forks._signatures(kind,r,True)):
            groups[tuple(sorted(transport._type(t) for t in sig))].append(a)
        roles = transport._profiles(key,True)
        if {s:len(marks) for s,marks in groups.items()}!=dict(roles):
            raise ValueError("Lambert cusp marks do not match native transport populations")
        for color,table in counts.items():
            maxima[color][r] = max(maxima[color][r],max(bound for _,bound in table))
            for i,(sig,_) in enumerate(roles):
                for weak in (False,True):
                    coeff = min(table[a][0]+weak*table[a][1] for a in groups[sig])
                    if coeff:
                        source[color,weak][transport._name(True,key,i)] = F(coeff)
    limits = {}
    for color,gains in maxima.items():
        cap = [0]
        for r in range(1,N):
            cap.append(max(cap[r-s]+gains[s] for s in range(1,r+1)))
        limits[color] = cap[-1]
    return source,limits


def _cycle_rows(p,parent,deficit):
    """Each strictly excluded cycle separation belongs to a parent restricted mode."""
    _,ideal,_,scale = mixed._populations(parent)
    for mode in ("restricted_unpaid","restricted_paid","both"):
        whole,partial = {},{}
        for r in cycle.ends.RANKS:
            m = r+1
            # At every order exhibiting a strict cut (m>=17), the original
            # literal and local ideal indicators both pay k<=5.
            if m<17:
                continue
            for paid in (False,True):
                label = "restricted_paid" if paid else "restricted_unpaid"
                if mode not in ("both",label):
                    continue
                distances = [min(b,m-b) for b in range(1,m)
                             if min(b,m-b)>=2 and (min(b,m-b)<=5)==paid]
                good = sum(_cycle_sum(m,k)>=F(1,2) for k in distances)
                if good==len(distances):
                    continue
                slot = f"long_cycle_{r}_quad_{label}"
                if good==0:
                    whole[slot] = F(1)
                else:
                    partial[slot] = F(1)
                    pop = ideal["A",r]
                    partial[pop] = partial.get(pop,F(0))-F(good,2)*scale/N
        # A two-ideal quad can absorb only its actual selected color mass.
        # In one-ideal quads each strict pair needs a missing finite right.
        capacity = {}
        for m in (2,4):
            total = {status._class_name("quad",2,m):F(2)}
            reg = {status._role_name("quad",2,m,"ideal"):F(1)}
            if mode=="restricted_paid":
                selected = reg
            elif mode=="restricted_unpaid":
                selected = conic.plus(total,conic.times(-1,reg))
            else:
                selected = total
            capacity = conic.plus(capacity,selected)
        for key,required in (("all_bad_modes",whole),("split_modes",conic.plus(whole,partial))):
            if required:
                p.ge(f"{BANK}_cycle_{mode}_{key}",conic.plus(deficit,capacity,conic.times(-1,required)))


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"])!=(N,N) or BANK in meta:
        raise ValueError("Expected fresh fixed-dimension Lambert constraints")
    if any(b not in meta["moment_coordinates"] for b in (cycle.BANK,status.BANK,transport.BANK)):
        raise ValueError("Lambert cuts require native cusp edge roles and parent quadrilateral counts")
    slots = set(parent["variables"])
    p = Program()
    q = {status._class_name("quad",1,2):F(1)}
    deficit = conic.plus(conic.times(3,q),{status._role_name("quad",1,2,"right"):F(-1)})
    source,limits = _edge_capacities()
    finite_isolated = transport._name(False,("A",1),0)
    for color in (*flags.COLORS,"all"):
        if color=="all":
            other = [conic.plus({transport.MASS:F(N-1)},conic.times(-2,q))]
        else:
            one = flags._class_mass("quad",1,2,color)
            _,face_hi = flags._face_bounds(slots,color)
            other = [conic.plus(row,conic.times(-2,one)) for row in face_hi]
        for weak in (False,True):
            if not source[color,weak]:
                continue
            rare = {finite_isolated:F(limits[color])} if weak and limits[color] else {}
            for i,outside in enumerate(other):
                p.ge(f"{BANK}_{color}_{'boundary' if weak else 'strict'}_{i}",conic.plus(
                    outside,conic.times(2,deficit),rare,conic.times(-1,source[color,weak])))
    _cycle_rows(p,parent,deficit)
    details = dict(dimension=N,added_variables=0,added_scalar_rows=len(p.blocks),
                   boundary_flags_per_isolated_mixed_edge=limits,uniform_lift=__doc__)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       {**meta,BANK:details}),details


def local_checks():
    # Determinant of an equality-case square-two native-contact
    # projected Gram. For opposite D16 leaves the two cusp squares are
    # 1/4, both opposite normals retain square two and both contacts are -1.
    gram = [[F(1,4),F(-1,4),-1,0],[F(-1,4),F(1,4),0,-1],[-1,0,2,0],[0,-1,0,2]]
    def determinant(matrix):
        return sum((-1)**sum(s[i]>s[j] for i,j in combinations(range(4),2))
                   *prod(matrix[i][s[i]] for i in range(4)) for s in permutations(range(4)))
    if determinant(gram)!=0:
        raise ValueError("Boundary Gram matrix must have rank at most three")
    gram[2][2] = F(3,2)
    if determinant(gram)==0:
        raise ValueError("A positive norm correction on the opposite wall must break boundary rank")
    for m in (12,16,17,18,19,25,26):
        graph = supporting_counts.labelled_graph("A",m-1,True)
        numerator = 2*_subforest_det(graph,{0})
        for k in range(1,m):
            if numerator/_subforest_det(graph,{0,k})!=_cycle_sum(m,k):
                raise ValueError("Cycle Schur diagonals disagree with harmonic interpolation")
    for m,k in ((16,8),(18,6),(25,5)):
        if _cycle_sum(m,k)!=F(1,2) or (0,k,True) not in _restricted_pairs("A",m-1):
            raise ValueError("A boundary case was excluded strictly")
    for r in (15,16,17,30):
        pair = (r-3,r-1)
        hits = [(a,b,bound) for a,b,bound in _restricted_pairs("D",r) if (a,b)==pair]
        if hits != ([] if r<16 else [(*pair,r==16)]):
            raise ValueError("The opposite D-leaf Lambert threshold should occur at rank 16")
    src,limits = _edge_capacities()
    role = transport._name(True,("D",16),len(transport._profiles(("D",16),True))-1)
    if src["coarse_only",True].get(role)!=2 or role in src["coarse_only",False] or limits["coarse_only"]<6:
        raise ValueError("D16 boundary needs both opposite leaves and allows repeated factors")
    return dict(cycle_cofactors_checked=True,strict_and_boundary_distinguished=True,
                opposite_D_leaf_threshold=16,all_native_affine_profiles_checked=True,
                maximum_boundary_flags_per_isolated_mixed_edge=limits)
