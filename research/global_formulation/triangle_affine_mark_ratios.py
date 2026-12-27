"""Discrete length ratios at the unique finite corner of a two-ideal triangle.

Let M be the inverse of the finite corner's norm-two spherical Gram matrix,
let a,b be its marks and x the opposite sidewall. Project the three normals
off the supporting whites. The squared lengths q_a,q_b are the diagonals
of the inverse principal 2x2 block (M_{a,b})^{-1}, so q_b/q_a=M_aa/M_bb.
At the ideal (a,x) corner, let k be the positive kernel vector of the
unique varying affine factor in the product-of-simplices vertex link.
All its walls except a,x are supporting whites. Its represented null
vector is orthogonal to every support normal, including the spectators.
After projection it is k_a*a'+k_x*x'. Angular tangency gives
k_a*sqrt(q_a)=k_x*sqrt(q_x). The other ideal vertex similarly gives
l_b*sqrt(q_b)=l_x*sqrt(q_x). Hence M_aa/M_bb=(k_a*l_x/(k_x*l_b))^2.
This holds for nonright finite angles and nonsimple cusps.

The squared ratios within an affine kernel are ratios of single-deletion
determinants, by the corank-one adjugate identity. Each deletion is a
spherical forest. Tree pivots use squared bond magnitudes 1,2,3 and exact
rationals; for the rank-one parallel pair each singleton determinant is 2.
A cycle A has constant kernel and an affine D has entries in {1,2} up
to scale, so two varying A/D factors force M_aa/M_bb in
{1/16,1/4,1,4,16}. Compute the exact ratio sets also for A/B/C/D and for
all affine factors through rank n-1. If an ideal corner varies outside the
chosen family, bound those exceptional triangles by all its triangle-
eligible marked ideal pairs, or by the right-triangle eligibility test for
the right-only row. Each pair occurs V/(d+1) times in an affine rank-d
factor of a link with V vertices. A face needs only one exception.

Inside a known spherical component count every compatible unordered pair.
For two distinct known components count the compatible cross pairs. With
one tagged occurrence fixed, maximize its sum over all other known types
using unbounded integer rank packing of the remaining n-r units. Unused
rank may always be filled with A1 for an upper bound. Half the resulting
sum over known occurrences bounds all known-known cross pairs: a repeated
component occurrence is distinct and each pair has two orientations.
When either component is H or I, count all such incidences at an uncertain
occurrence. A second bound allows every cross pair, counted exactly once
from sum r(n-r)/2 over all components. The smaller of the two bounds
follows from their separate rows. No finite or affine forests are listed.

Each two-ideal triangle consumes a distinct finite corner. On a right
two-ideal triangle its marks are in distinct spherical components. There
are at least R-T0-T1+S such triangles, where R counts right triangle
corners, Tj triangles with j ideals and S the parent's known nonright
single-ideal long-cycle triangles; a triangle has at most one right corner.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, cycle_finite_endpoints as ends, data, shared_mixed_edges
from . import supporting_counts, surviving_rank_population as top, triangle_schur_capacity
from .moments import Program


N=57
BANK="triangle_affine_mark_ratios"
SOURCES=(*top.SOURCES, "research/global_formulation/triangle_affine_mark_ratios.py",
         "research/global_formulation/triangle_right_schur.py")
SCOPES={"AD":frozenset("AD"),"classical":frozenset("ABCD"),"all":frozenset("ABCDEFG")}
SQUARE={3:1,4:2,6:3}
UNCERTAIN={"H","I"}


def _forest_det(graph,deleted=None):
    seen=set()
    if deleted is not None:
        seen.add(deleted)
    product=F(1)
    def pivot(i,parent):
        nonlocal product
        seen.add(i)
        value=F(2)
        for j,label in graph[i].items():
            if j==parent or j==deleted:
                continue
            if j in seen:
                raise ValueError("A spherical deletion unexpectedly contains a cycle")
            value-=F(SQUARE[label])/pivot(j,i)
        if value<=0:
            raise ValueError("A spherical forest pivot is nonpositive")
        product*=value
        return value
    for i in range(len(graph)):
        if i not in seen:
            pivot(i,None)
    return product


@cache
def _diagonal(kind,r):
    graph=supporting_counts.labelled_graph(kind,r)
    base=_forest_det(graph)
    return tuple(_forest_det(graph,i)/base for i in range(r))


@cache
def _kernel_squares(kind,r):
    graph=supporting_counts.labelled_graph(kind,r,affine=True)
    minors=[_forest_det(graph,i) for i in range(r+1)]
    minimum=min(minors)
    return frozenset(d/minimum for d in minors)


@cache
def _gates():
    ideal=shared_mixed_edges._types(True)
    result={}
    for key,kinds in SCOPES.items():
        local=set()
        for kind,r in ideal:
            if kind in kinds:
                labels=_kernel_squares(kind,r)
                local.update(a/b for a in labels for b in labels)
        result[key]=frozenset(a/b for a in local for b in local)
    return result


@cache
def _pair_costs(key):
    gate=_gates()[key]
    types=[t for t in shared_mixed_edges._types(False) if t[0] not in UNCERTAIN]
    histogram={t:Counter(_diagonal(*t)) for t in types}
    @cache
    def endpoint(value,t):
        return sum(count for b,count in histogram[t].items() if value/b in gate)
    def cross(t,u):
        return sum(count*endpoint(a,u) for a,count in histogram[t].items())
    internal={}
    partner={}
    for t in types:
        _,r=t
        internal[t]=(cross(t,t)-r)//2
        best={s:0 for s in range(1,N-r+1)}
        for u in types:
            s=u[1]
            if s<=N-r:
                best[s]=max(best[s],cross(t,u))
        value=[0]
        for residual in range(1,N-r+1):
            value.append(max(value[residual-s]+w for s,w in best.items() if s<=residual))
        partner[t]=value[-1]
    return internal,partner


@cache
def _exception_counts(kind,r):
    graph=data.graph(kind,r,affine=True)
    contacts=triangle_schur_capacity.contacts(kind,r)
    deletions=shared_mixed_edges._deletions(graph)
    total=right=0
    for i,j in combinations(range(r+1),2):
        usable=contacts[i]&contacts[j]
        if usable:
            total+=1
            forbidden=deletions[i][1][j]&deletions[j][1][i]
            right+=int(bool(usable & ~forbidden))
    return total,right


def _forms(parent):
    finite,ideal,sf,si=shared_mixed_edges._populations(parent)
    forms={}
    for scope,kinds in SCOPES.items():
        same,partners=_pair_costs(scope)
        source=({}, {})
        for (kind,r),slot in ideal.items():
            if kind not in kinds:
                for allowance,count in zip(source,_exception_counts(kind,r),strict=True):
                    if count:
                        allowance[slot]=si*count/(N*(r+1))
        for tight in (False,True):
            all_face=conic.plus(source[0],{"triangles_with_2_ideals":F(-1)})
            right=conic.plus(source[1],conic.form(triangle_right_corner=-1,
                         triangles_with_0_ideals=1,triangles_with_1_ideals=1))
            for r in ends.RANKS:
                right[f"long_cycle_{r}_one_ideal_no_right"]=F(-1)
            for t,slot in finite.items():
                kind,r=t
                if tight:
                    cross=(r*(N-r) if kind in UNCERTAIN else F(partners[t],2))
                else:
                    cross=F(r*(N-r),2)
                inside=comb(r,2) if kind in UNCERTAIN else same[t]
                if cross:
                    right[slot]=sf*cross/N**3
                if cross+inside:
                    all_face[slot]=sf*(cross+inside)/N**3
            mode="packed" if tight else "all_cross"
            forms[f"two_ideal_ratio_{scope}_{mode}"]=all_face
            forms[f"right_two_ideal_ratio_{scope}_{mode}"]=right
    return forms


def extend(parent):
    meta=parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"])!=(N,N) or top.BANK not in meta or BANK in meta:
        raise ValueError("Expected the fixed-57 two-largest-ranks family")
    p=Program()
    for name,row in _forms(parent).items():
        if not row.keys()<=set(parent["variables"]):
            raise ValueError("Missing triangle count or population coordinate")
        p.ge(name,row)
    details=dict(n=N,affine_ratio_sets={k:sorted(v) for k,v in _gates().items()},
                 finite_unknown_families=sorted(UNCERTAIN),added_variables=0,added_scalar_rows=len(p.blocks))
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(meta,**{BANK:details})),details


def local_checks():
    for kind,r in shared_mixed_edges._types(False):
        if kind in UNCERTAIN:
            continue
        graph=supporting_counts.labelled_graph(kind,r)
        expected_det={"A":r+1,"B":2,"D":4,"F":1,"E":9-r}[kind]
        if _forest_det(graph)!=expected_det:
            raise ValueError("Finite norm-two determinant disagrees with its classical value")
        values=_diagonal(kind,r)
        if kind=="A":
            expected=[F(i*(r+1-i),r+1) for i in range(1,r+1)]
        elif kind=="B":
            expected=[*range(1,r),F(r,2)]
        elif kind=="D":
            expected=[*range(1,r-1),F(r,4),F(r,4)]
        else:
            continue
        if list(values)!=expected:
            raise ValueError("A finite diagonal disagrees with the independent inverse")
    gates=_gates()
    if gates["AD"]!={F(4)**j for j in range(-2,3)}:
        raise ValueError("Unexpected A/D affine two-corner label ratios")
    if gates["classical"]!={F(2)**j for j in range(-4,5)}:
        raise ValueError("Unexpected classical affine two-corner label ratios")
    if not gates["AD"]<=gates["classical"]<=gates["all"]:
        raise ValueError("Affine diagram scopes are not nested")
    for key,expected in ((("A",1),{1}),(("E",8),{1,4,9,16,25,36}),
                         (("F",4),{1,2,4,8,9}),(("G",2),{1,3,4})):
        if _kernel_squares(*key)!=expected:
            raise ValueError("A classified affine kernel lost its squared norm-two labels")
    if _diagonal("A",57)[0]/_diagonal("A",57)[1] in gates["all"]:
        raise ValueError("A pair with prime 19 in its diagonal quotient passed the universal gate")
    fixtures=([("D",17),("D",17),("A",17),("A",6)],[("A",55),("I",2)],
              [("D",17),("A",17),("D",17),("H",4),("I",2)],[("A",1)]*57)
    for scope,gate in gates.items():
        same,partners=_pair_costs(scope)
        for forest in fixtures:
            if sum(r for _,r in forest)!=N:
                raise ValueError("Wrong finite marked-forest fixture rank")
            for i,t in enumerate(forest):
                if t[0] in UNCERTAIN:
                    continue
                diag=_diagonal(*t)
                actual=sum(a/b in gate for j,u in enumerate(forest) if i!=j and u[0] not in UNCERTAIN
                           for a in diag for b in _diagonal(*u))
                if actual>partners[t] or same[t]!=sum(a/b in gate for a,b in combinations(diag,2)):
                    raise ValueError("Marked-pair packing lost a known finite component or orientation")
    stub=shared_mixed_edges._fixture()
    finite,ideal,sf,si=shared_mixed_edges._populations(stub)
    rows=_forms(stub)
    for scope in SCOPES:
        same,partners=_pair_costs(scope)
        total=rows[f"two_ideal_ratio_{scope}_packed"]
        right=rows[f"right_two_ideal_ratio_{scope}_packed"]
        if (total[finite["A",57]]!=sf*same["A",57]/N**3 or finite["A",57] in right
                or right[finite["H",3]]!=sf*3*(N-3)/N**3
                or right[finite["D",17]]!=sf*partners["D",17]/(2*N**3)
                or total["triangles_with_2_ideals"]!=-1 or right["triangle_right_corner"]!=-1):
            raise ValueError("Finite ratio supply or two-ideal demand scaling changed")
        for kind,r in (("A",56),("E",8),("F",4)):
            slot=ideal[kind,r]
            capacities=(0,0) if kind in SCOPES[scope] else _exception_counts(kind,r)
            if (total.get(slot,0),right.get(slot,0))!=tuple(si*c/(N*(r+1)) for c in capacities):
                raise ValueError("An exceptional cusp corner has incorrect product-link normalization")
    return dict(affine_ratio_set_sizes={k:len(v) for k,v in gates.items()},
                finite_types=len(finite),finite_forest_controls=len(fixtures),
                inverse_cofactor_and_affine_kernel_controls=True,
                numerator_prime_19_rejected_by_universal_gate=True,source_and_endpoint_units_checked=True)
