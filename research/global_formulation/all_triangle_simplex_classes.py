"""One partition of all four triangle populations into maximal simplex faces.

Decorate each end of an edge in a triangle by the simplex factor in
which the triangle varies at that end. A finite end needs no decoration.
At a cusp the compact link is a product of simplices, and the two edge
directions of the triangle span an edge in a unique factor line. All
triangles at an edge with fixed decorations span a simplex by the
two saturated endpoints and Balinski argument in triangle_edge_simplexes.

This class is intrinsic to the triangle. At every ideal vertex of the
class simplex, its link face is a simplex of dimension >=1 in a product:
all its edge directions belong to one factor line. For another edge CD
of the class, all its vertices thus belong to the simplex on CD with
the induced decorations. If that simplex had an additional vertex Z,
ABZ would be one of its triangles on the original edge AB with the same
decorations (the old triangle already determines each factor). Thus Z
already belonged to the class. Distinct classes can use different
decorations on the same physical edge; they cannot share any triangle.

A class with m finite and s ideal vertices, K=m+s, contributes exactly
binom(m,3-j)*binom(s,j) triangles of status j. Its finite edges use one
physical slot each. Each mixed edge uses one particular cusp factor.
Each ideal--ideal edge uses one pair of factors at its endpoints. A
released wall identifies a connected component of the common edge
diagram contained in both factors. Hence the occupied bins on an II
edge inject into its common spherical components: distinct pairs of
factor labels use disjoint sets of components. At each ideal vertex all
K-1 adjacent directions belong to one factor, of rank at least K-2.

In a minimal indefinite supporting-and-side core all K marked walls
occur. At each finite mark its deletion is spherical. If a deletion
is singular, an irreducible affine component and one adjacent node
already form an indefinite diagram (positive null vector). Minimality
therefore makes that component the entire deletion, and it is an
entire affine factor at the ideal vertex. The other K-1 marks are in
this factor and are the walls bounding the simplex's link face, so it
is its varying factor. This charges binom(K-1,2) actual triangle
corners of the exact affine type, m mixed factor slots and s-1 ideal
edge endpoint slots. At an ideal--ideal edge the last charge is bounded
per factor by the number of spherical components of its deletion.
No corner or decorated edge bin is reused. At a cusp an affine factor
of rank r contributes V*r/2 intrinsic corner slots over all its lines.

The 26 complete high-order diagrams determine which combinations of
singular deletions are compulsory on the same class. At orders <=5
we retain the valid rank and incidence conditions and use zero compulsory
tags. The resulting outer cone includes all classes at every ambient
dimension. The present original-coordinate lift is instantiated at 57.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
import json
from math import comb
from pathlib import Path
from warnings import catch_warnings, filterwarnings

from . import compact_simplex_core_flags as compact, conic
from . import mixed_edge_forest_transport as transport, shared_mixed_edges as mixed
from . import simplex_prism_incidence as simplex, triangle_edge_simplexes as edge


BANK = "all_triangle_simplex_classes"
SOURCES = tuple(sorted({*compact.SOURCES,*simplex.SOURCES,*edge.SOURCES,
    "research/global_formulation/all_triangle_simplex_classes.py"}))
N = mixed.N
FF = ("ff",)
TRI = tuple(f"triangles_with_{j}_ideals" for j in range(4))


@cache
def _classes():
    compact._marking_records()  # Validates the pinned census.
    catalog = json.loads((Path(__file__).resolve().parents[2]/compact.CENSUS).read_bytes())["diagrams"]
    records = {(m,k-m,()) for k in range(3,6) for m in range(k+1)}
    for rec in catalog:
        free,tags = 0,[]
        for deletion in rec["deletions"]:
            if all(part["kind"]=="finite" for part in deletion):
                free += 1
                continue
            if len(deletion)!=1 or deletion[0]["kind"]!="affine":
                raise ValueError("A singular minimal-core deletion must be connected affine")
            part = deletion[0]
            rank = part["rank"]
            if rank!=rec["order"]-2:
                raise ValueError("Incorrect cusp rank on a singular core deletion")
            family = part["name"].removeprefix("affine_")
            if family!=family[0]+str(rank):
                raise ValueError("Unknown classified varying affine type")
            tags.append((family[0],rank))
        for k in range(3,rec["order"]+1):
            forced = max(0,k-free)
            # A class with more singular marked deletions covers a
            # compulsory subset too. Retain every possible type split.
            choices = {tuple(sorted(group)) for group in combinations(tags,forced)}
            for m in range(min(k,free)+1):
                records.update((m,k-m,choice) for choice in choices)
    return tuple(sorted(records))


def _column(state):
    m,s,tags = state
    k = m+s
    tri = tuple(comb(m,3-j)*comb(s,j) for j in range(4))
    costs = {FF:comb(m,2)}
    for h in range(1,k-1):
        for family,value in (("fi",m*s),("ii",comb(s,2)),("angles",s*comb(k-1,2))):
            costs[family,h] = value
    for tag,count in Counter(tags).items():
        for family,value in (("fi",m),("ii",s-1),("angles",comb(k-1,2))):
            costs[family,*tag] = count*value
    return tri,{key:v for key,v in costs.items() if v}


@cache
def _columns():
    return tuple(_column(state) for state in _classes())


def _resources(parent):
    _,ideal,_,scale = mixed._populations(parent)
    resources = {FF:simplex._ff_edges(parent)}
    tagged = set(tag for _,_,tags in _classes() for tag in tags)
    by_threshold = defaultdict(list)
    for key,slot in ideal.items():
        rank = key[1]
        fi,ii = {},{}
        full = 0
        for i,(deleted,mult) in enumerate(transport._profiles(key,True)):
            name = transport._name(True,key,i)
            fi[name] = F(1)
            ii[name] = F(-len(deleted))
            full += mult*len(deleted)
        ii[slot] = scale*F(full,N*(rank+1))
        corners = {slot:scale*F(rank,2*N)}
        for family,form in (("fi",fi),("ii",ii),("angles",corners)):
            if key in tagged:
                resources[family,*key] = form
            for h in range(1,min(rank,8)+1):
                by_threshold[family,h].append(form)
    for (family,h),forms in by_threshold.items():
        total = conic.plus(*forms)
        # Both endpoints satisfy the rank threshold, while an individual
        # type may be charged at just one endpoint.
        resources[family,h] = conic.times(F(1,2),total) if family=="ii" else total
    if not {key for _,costs in _columns() for key in costs}<=resources.keys():
        raise ValueError("A forced class charge lacks its full-family native capacity")
    return resources


def _checked_prices(keys,weights,potentials):
    weights = {key:F(weight) for key,weight in zip(keys,weights,strict=True) if weight}
    potentials = tuple(map(F,potentials))
    if any(w<0 for w in weights.values()) or len(potentials)!=4:
        raise ValueError("Invalid exact triangle-class price signs or dimensions")
    def deficit(tri,cost):
        return sum(a*b for a,b in zip(tri,potentials,strict=True))-sum(
            v*weights.get(key,0) for key,v in cost.items())
    repair = max(max(F(0),deficit(tri,cost))/comb(m+s,2)
                 for (m,s,_),(tri,cost) in zip(_classes(),_columns(),strict=True))
    if repair:
        for key in (FF,("fi",1),("ii",1)):
            weights[key] = weights.get(key,0)+repair
    if any(deficit(tri,cost)>0 for tri,cost in _columns()):
        raise ValueError("A colored maximal simplex violates the rounded dual row")
    return weights,potentials


def _proposal(keys,values,targets):
    import numpy as np
    from scipy.optimize import linprog
    matrix = np.array([[-cost.get(key,0) for key in keys]+list(tri) for tri,cost in _columns()],
                      dtype=float)
    objective = [float(values[key]) for key in keys]+[-float(t) for t in targets]
    with catch_warnings():
        filterwarnings("ignore",message="Unrecognized options detected.*",category=Warning)
        proposal = linprog(objective,A_ub=matrix,b_ub=np.zeros(len(matrix)),
                           bounds=[(0,1)]*len(keys)+[(-10,10)]*4,method="highs-ds",options={"threads":1})
    if not proposal.success:
        raise ValueError("All-triangle class pricing failed: "+proposal.message)
    rational = [F(float(z)).limit_denominator(10**6) for z in proposal.x]
    return _checked_prices(keys,rational[:-4],rational[-4:])


def row_candidates(parent,point):
    resources = _resources(parent)
    values = {key:conic.value(form,point) for key,form in resources.items()}
    targets = [point[name] for name in TRI]
    out,seen = [],set()
    for mode,keys in (("edge_bins",[FF,("fi",1),("ii",1)]),
                      ("rank",[key for key in resources if len(key)<=2]),
                      ("affine_tags",list(resources))):
        weights,potentials = _proposal(keys,values,targets)
        form = conic.plus(*(conic.times(w,resources[key]) for key,w in weights.items()),
                          dict(zip(TRI,(-p for p in potentials),strict=True)))
        slack = conic.value(form,point)
        if slack!=sum(values[key]*w for key,w in weights.items())-sum(
                a*b for a,b in zip(potentials,targets,strict=True)):
            raise ValueError("Original-coordinate class cost disagrees with the certificate")
        key = tuple(sorted(form.items()))
        if key not in seen and slack<0:
            seen.add(key)
            out.append((BANK+"_"+mode,form,dict(triangle_potentials=potentials,
                integrated_pools=[[list(key),w] for key,w in sorted(weights.items(),key=lambda item:(len(item[0]),item[0]))],
                joint_class_columns=len(_columns()),source_slack=slack)))
    return out


def local_checks():
    records = _classes()
    if (any(m+s>10 or m>9 or len(tags)>s for m,s,tags in records)
            or (9,1,()) in records or not any(m==0 and s==10 for m,s,_ in records)):
        raise ValueError("Compulsory cusp or maximal triangle class scope failed")
    for (m,s,tags),(tri,costs) in zip(records,_columns(),strict=True):
        k=m+s
        finite = set(range(m))
        direct = Counter(3-len(finite.intersection(face)) for face in combinations(range(k),3))
        if tuple(direct[j] for j in range(4))!=tri:
            raise ValueError("Triangle type counted incorrectly in a mixed simplex")
        if sum(costs.get(x,0) for x in (FF,("fi",1),("ii",1)))!=comb(k,2):
            raise ValueError("Decorated edge slots do not partition a simplex's edges")
        if sum(j*tri[j] for j in range(4))!=costs.get(("angles",1),0):
            raise ValueError("Ideal triangle corners lost on varying-factor lines")
        if any(not k-2<=r<=8 for _,r in tags):
            raise ValueError("Wrong rank of a compulsory varying factor")
    for j in range(4):
        _checked_prices([FF,("fi",1),("ii",1)],[0,0,0],[int(i==j) for i in range(4)])
    return dict(complete_class_columns=len(records),type_tagged_columns=sum(bool(x[2]) for x in records),
                endpoint_cardinalities=len({(m,s) for m,s,_ in records}),
                colored_triangle_recounts=True,decorated_edge_slots_checked=True,
                exact_repairs_all_four_triangle_colors=True)
