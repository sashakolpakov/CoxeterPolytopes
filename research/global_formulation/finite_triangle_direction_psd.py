"""Rational PSD cuts from triangle adjacency of finite edge endpoints in n=57.

At a finite vertex v, mask the edge directions whose opposite endpoint is
ideal. On the remaining directions set M_ii=1 and M_ij=1 for triangular
two-faces. Two triangles meeting along an edge whose far endpoint is finite
lie in a tetrahedral three-face (tetrahedral_triangle_closure). Thus triangle
adjacency on these directions is an equivalence relation. Its matrix is a
direct sum of all-ones blocks and zero masked rows/columns. In particular
z^T M z is the sum, over the classes, of (sum of z in the class)^2.

Choose one rational vector per occurrence of each complete spherical host
type, extended by zero outside that host. Hosts of rank <=28 use zero. Any
larger host is unique at its vertex. Its doubly marked native pair has white
bin max(28, largest component after the two deletions). Every other spectator
has rank <=28. The construction needs no consistency of native label choices
between different vertices.

For opposite-sign pairs in bins A, write b=2|z_i z_j|. Their contribution is
at most -b + b[nontriangle] + b([i mixed]+[j mixed]). Other negative pairs
cost at most zero. Positive pairs in bins B use the triangle budget with
coefficient 2z_i z_j; all other positive pairs cost at most that constant.
The diagonal contributes sum z_i^2 minus z_i^2 for each mixed direction.
Bound its net mixed rebate by the largest nonnegative load in its recorded
physical deletion profile. Each actual finite corner is one unordered pair.
Its bin budget is charged at most the maximum pair weight in that bin over
all host types; this is why the model selects one vector per type per row.
All corner, component and mixed-edge terms are in the parent's per-f_2 units.
"""
from fractions import Fraction as F
from itertools import combinations, product

from . import conic, mixed_edge_forest_transport as transport, shared_mixed_edges as mixed
from . import tetrahedral_triangle_closure as tetra
from .moments import Program

BANK = "finite_triangle_direction_psd"
N,LOW,BINS = tetra.N,tetra.LOW,tetra.BINS
SOURCES = tuple(sorted(set((*tetra.SOURCES,"research/global_formulation/finite_triangle_direction_psd.py"))))
FIXED = (frozenset(range(35,40)),frozenset((46,47)))


def _charge(bins,roles,z,arms,bases):
    if len(z)!=len(roles) or len(bins)!=len(z):
        raise ValueError("Incorrect native dimension for PSD direction vector")
    diagonal = sum(c*c for c in z)
    constant, loads = diagonal,[-c*c for c in z]
    capacity = ({},{})
    marked = [i for i,c in enumerate(z) if c]
    for i,j in combinations(marked,2):
        coeff = 2*z[i]*z[j]
        h = bins[i][j]
        if coeff>0:
            if h in bases:
                capacity[0][h] = max(capacity[0].get(h,0),coeff)
            else:
                constant += coeff
        elif h in arms:
            constant += coeff
            capacity[1][h] = max(capacity[1].get(h,0),-coeff)
            loads[i] -= coeff
            loads[j] -= coeff
    mixed_load = {}
    for role,load in zip(roles,loads,strict=True):
        if load>0:
            mixed_load[role] = max(mixed_load.get(role,0),load)
    return constant,capacity,mixed_load


def _fixed_vector(r):
    # At r=57 these are exactly 8,9,10 and 46,47,48. The same positional
    # rule is defined on the complete giant family (r>=29).
    z = [0]*r
    left = r//6-1
    for i in range(left,left+3):
        z[i],z[r-1-i] = 1,-1
    return tuple(z)


def _vectors(bins,arms,bases):
    r = len(bins)
    # Deterministic bounded pricing of signed directions. At every step
    # the incremental cost is the change in the native constant term.
    # Every returned nonzero vector is an exact integer PSD multiplier.
    yield _fixed_vector(r)
    starts = sorted({0,r//6,r//3,r//2,2*r//3,r-1})
    for root in starts:
        z = [0]*r
        pos,neg = [1]*r,[1]*r
        delta,index,sign = 1,root,1
        total,best = 0,0
        candidate = None
        for size in range(1,r+1):
            z[index] = sign
            total += delta
            if size>=4 and total<best:
                best,candidate = total,tuple(z)
            next_step = None
            for v in range(r):
                if z[v]:
                    continue
                h = bins[index][v]
                same = 0 if h in bases else 2
                opposite = -2 if h in arms else 0
                pos[v] += same if sign==1 else opposite
                neg[v] += opposite if sign==1 else same
                step = (pos[v],v,1) if pos[v]<neg[v] else (neg[v],v,-1)
                if next_step is None or step<next_step:
                    next_step = step
            if next_step is None:
                break
            delta,index,sign = next_step
        if candidate is not None:
            yield candidate


def _effects(t,arms,bases,unit,slot,point,priced):
    bins,roles = tetra._table(t)
    r = t[1]
    population = F(point.get(slot,0)) if point is not None and priced else None
    candidates = _vectors(bins,arms,bases) if priced else (_fixed_vector(r),)
    best = None
    for z in dict.fromkeys(candidates):
        if sum(v!=0 for v in z)<4:
            raise ValueError("A higher-order PSD multiplier has fewer than four marks")
        constant,capacity,mixed_load = _charge(bins,roles,z,arms,bases)
        if constant>=0:
            continue
        score = constant
        if population is not None:
            score = unit*population*constant+sum(
                weight*F(point.get(transport._name(False,t,j),0)) for j,weight in mixed_load.items())
            if score>=0:
                continue
        key = (score,constant,z)
        if best is None or key<best[0]:
            best = key,(z,constant,capacity,mixed_load)
    return None if best is None else best[1]


def _row(finite,unit,arms,bases,point,priced):
    if not arms or not bases or arms&bases or not (arms|bases)<=set(BINS):
        raise ValueError("Use disjoint triangle/nontriangle pair bin sets")
    row,cap,chosen = {},({},{}),[]
    for t,slot in sorted(finite.items()):
        if t[1]<=LOW:
            continue
        template = _effects(t,arms,bases,unit,slot,point,priced)
        if template is None:
            continue
        z,constant,capacity,mixed_load = template
        row[slot] = unit*constant
        for destination,source in zip(cap,capacity,strict=True):
            for h,weight in source.items():
                destination[h] = max(destination.get(h,0),weight)
        for j,weight in mixed_load.items():
            row[transport._name(False,t,j)] = F(weight)
        chosen.append((t,[(i,c) for i,c in enumerate(z) if c]))
    for side,multipliers in enumerate(cap):
        for h,weight in sorted(multipliers.items()):
            row = conic.plus(row,conic.times(weight,tetra._budgets(h)[side]))
    return row,chosen


def extend(parent,point=None):
    if BANK in parent["metadata"] or tetra.hist.BANK not in parent["metadata"]:
        raise ValueError("Requires common supporting-white bins and a fresh PSD direction family")
    finite,_,sf,_ = mixed._populations(parent)
    unit = sf/N**3
    p,details,seen = Program(),[],set()
    choices = [(FIXED,False)]
    if point is not None:
        choices.extend((pair,True) for pair in dict.fromkeys([FIXED,*tetra._schemas(point)]))
    for i,((arms,bases),priced) in enumerate(choices):
        row,chosen = _row(finite,unit,arms,bases,point,priced)
        if not row:
            if i==0:
                raise ValueError("The complete-family six-mark reference row vanished")
            continue
        key = tuple(sorted(row.items()))
        if key in seen:
            continue
        slack = sum((c*F(point.get(v,0)) for v,c in row.items()),F(0)) if point is not None else None
        if i==0 or slack<0:
            p.ge(f"{BANK}_{i}",row)
            seen.add(key)
            details.append(dict(reference=i==0,arms=sorted(arms),bases=sorted(bases),native_vectors=chosen,
                                source_slack=slack,source_separated=slack is not None and slack<0))
    info = dict(n=N,rows=details,added_scalar_rows=len(p.blocks),added_variables=0,
                higher_psd_test="finite-endpoint equivalence relation",reference_fixture_status="local K3,3 only",
                price_point_supplied=point is not None,
                source_separated=any(v["source_separated"] for v in details))
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:info})),info


def local_checks():
    bins,roles = tetra._table(("A",N))
    z = _fixed_vector(N)
    ids = [i for i,c in enumerate(z) if c]
    signs = [z[i] for i in ids]
    arms,bases = FIXED
    for i,j in combinations(ids,2):
        expected = bases if z[i]==z[j] else arms
        if bins[i][j] not in expected:
            raise ValueError("The native A57 six-mark white-bin fixture changed")
    small = [[bins[i][j] for j in ids] for i in ids]
    constant,cap,rebates = _charge(small,list(range(6)),signs,arms,bases)
    if constant!=-12 or rebates!={i:5 for i in range(6)}:
        raise ValueError("The opposite-sign and lost-diagonal charges changed")
    def half(i,j):
        return F(int(signs[i]!=signs[j]),2)
    for i,j,k in combinations(range(6),3):
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            if half(a,b)+half(a,c)-half(b,c)>1:
                raise ValueError("The half-integral K3,3 fixture failed a triangle transitivity inequality")
    stress = sum(v*v for v in signs)+2*sum(
        signs[i]*signs[j]*half(i,j) for i,j in combinations(range(6),2))
    envelope = constant+sum(
        cap[1][small[i][j]]*(1-half(i,j)) if signs[i]!=signs[j] else cap[0][small[i][j]]*half(i,j)
        for i,j in combinations(range(6),2))
    if stress!=-3 or envelope!=stress:
        raise ValueError("The six-mark PSD direction lost its explicit fractional separation")
    # Three finite clique labels and a mixed label. For pairs touching a
    # mixed endpoint choose the original triangle indicator that minimizes
    # its projected rebate separately. This includes the all-mixed case.
    for labels in product(range(4),repeat=6):
        diag = sum(signs[i]**2 for i in range(6) if labels[i])
        energy,upper = diag,constant+sum(rebates[i] for i in range(6) if not labels[i])
        for i,j in combinations(range(6),2):
            both = labels[i]!=0 and labels[j]!=0
            same = labels[i]==labels[j]
            weight = signs[i]*signs[j]
            if both and same:
                energy += 2*weight
            triangle = same if both else (weight<0)
            if weight<0:
                upper += cap[1][small[i][j]]*int(not triangle)
            else:
                upper += cap[0][small[i][j]]*int(triangle)
        factored = sum(sum(signs[i] for i in range(6) if labels[i]==c)**2 for c in (1,2,3))
        if energy!=factored or upper<energy:
            raise ValueError("Mixed-edge or corner rebates lost a native clique assignment")
    return dict(native_A57_marked_nodes=ids,local_half_bipartite_psd_value=stress,
                fraction_passes_all_transitivity_triples=True,masked_three_clique_colorings=4**6,
                local_witness_is_full_parent_point=False)
