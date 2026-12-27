"""A joint edge/three-face necessary system for compact triangles and quadrilaterals.

At a physical finite--finite edge e, let t,q count compact triangles and
quadrilaterals on e. The edge link is a simplex, so each distinct pair
of its two-faces determines a unique three-face. There are n-1 two-faces
at e; t<=7 by the compact simplex bound. The edge occupations sum to E_FF
with first moments 3T0 and 4Q0. We retain the entire integer (t,q) grid.

Two compact triangles sharing e determine a compact tetrahedron (both
endpoints are trivalent); conversely each such tetrahedron has six edge
flags. Write H, P, C for compact tetrahedra, triangular prisms and cubes.
Then sum choose(t,2)=6H. A compact triangle can have at most one compact
quadrilateral neighbor in a nonprism. Indeed with two such neighbors name
the triangle ABC and squares ABB'D and ACC'D. The squares meet exactly
along AD so B' and C' are distinct. A,B,C,D are saturated (degree three)
in this three-face. Removing B',C' would disconnect these from additional
vertices, contradicting Balinski. The six finite vertices make a prism,
with B'C' an edge. Thus sum t*q <= (n-2)T0+4P, with the prism adding
four to its two triangle incidences. Likewise the three-neighbor cube
criterion in three_face_cube_flags gives sum choose(q,2)<=(n-2)Q0+6C.

The three classes are disjoint and consume respectively (4,0), (2,3)
and (0,6) compact triangle/quadrilateral incidences. Every other
three-face has at least two facets outside those two marked populations:
if it has a marked triangle, two of that triangle's neighbors must be
unmarked; otherwise three marked neighbors on a marked square force a
cube. A face with no marked facets has at least four unmarked ones.

The three lateral facets of a compact triangular prism are pairwise
incident with no common point even at infinity. The spherical support
and these three marks are Prokhorov type 2 (1987, pp. 409-411,
Proposition 4(b) and the triangular prism in Proposition 5). The sum of
his three distance weights is >=2, so at least two lateral edges have
distance <=7 between their marked walls. Both endpoints contribute,
hence 4P is bounded by the native compact triangle supply. A finite
triangle corner with native marks at distance d<=7 has n-1-d ways to
release another node while preserving their path. Each flag is used by
one three-face. Such a pair receives the full finite local-cover unit.
The analogous 6C cube supply is imported from three_face_cube_flags.

Auxiliary LP prices act only on these valid inequalities and the two
edge moments. The original-coordinate row replaces both geometric
supplies with exact upper bounds and checks every integer grid point.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb
from warnings import catch_warnings, filterwarnings

from . import coarse_face_capacity as coarse, conic, data
from . import simplex_prism_incidence as simplex, three_face_cube_flags as cube
from . import triangle_edge_simplexes as edge


BANK = "three_face_joint_flags"
SOURCES = tuple(sorted({*simplex.SOURCES,*cube.SOURCES,*edge.SOURCES,
    "research/global_formulation/three_face_joint_flags.py","notes/lp/global_sources.md"}))
N,R = edge.N,edge.R
LABELS = ("triangle_square_neighbors","square_square_neighbors","disjoint_three_faces",
          "quadrilateral_incidences","triangle_incidences","two_unmarked_facets",
          "prism_short_edges","cube_acute_edges")
# Coefficients of C,P in the inequalities documented above.
CUBE = (0,6,-1,-6,0,2,0,-6)
PRISM = (4,0,-1,-3,-2,2,-4,0)
T0 = {"triangles_with_0_ideals":F(1)}
Q0 = cube._q()


@cache
def _grid():
    return tuple((t,q) for t in range(8) for q in range(R-t+1))


def _edge_raw(t,q):
    h = F(comb(t,2),6)
    return (-t*q,-comb(q,2),-h,0,-4*h,2*h,0,0)


@cache
def _short_supply_counts(kind,rank):
    graph = data.graph(kind,rank)
    counts = Counter()
    for a in range(rank):
        for b,d in coarse._distances(graph,a).items():
            if a<b and d<=7:
                counts[N-1-d] += 1
    return counts


def _prism_supply(parent,point):
    """Upper supports of native short-spoke flags on compact triangles."""
    finite,_,scale,_ = edge.mixed._populations(parent)
    unit = scale/N**3
    slots = {key:_short_supply_counts(*key) for key in finite}
    # All marks at d<=7 receive one unit of finite coverage. Taking
    # the entire compact-triangle finite-coverage margin is an upper
    # bound on the selected number of such native marks.
    paid = {"polygon_status_triangle_0_0_finite":F(1)}
    pool = Counter()
    for key,slot in finite.items():
        weight = point[slot]*unit
        if weight:
            for cost,multiplicity in slots[key].items():
                pool[cost] += weight*multiplicity
    mass = conic.value(paid,point)
    threshold = min({0,*range(N-8,N-1)},key=lambda b:(
        b*mass+sum((cost-b)*v for cost,v in pool.items() if cost>b),b))
    form = {slot:unit*excess for key,slot in finite.items()
            if (excess:=sum((v-threshold)*w for v,w in slots[key].items() if v>threshold))}
    return conic.plus(form,conic.times(threshold,paid)),threshold


def _resources(parent,point):
    tri = conic.times(N-2,T0)
    quad = conic.times(N-2,Q0)
    f3 = {"count_f3":F(1)}
    other = conic.plus({"count_f2":F(N-2)},conic.times(-1,tri),conic.times(-1,quad))
    short,threshold = _prism_supply(parent,point)
    return (tri,quad,f3,quad,tri,conic.plus(other,conic.times(-2,f3)),
            short,cube.cube_supply(parent,point)),threshold


def _dot(a,b):
    return sum(u*v for u,v in zip(a,b,strict=True))


def _proposal(values,moments,allowed):
    from scipy.optimize import linprog
    # Prices (eight nonnegative inequality weights; offset, t, q free).
    rows = [[*CUBE,0,0,0],[*PRISM,0,0,0],[*[1]*8,0,0,0]]
    rhs = [0,0,1]
    for t,q in _grid():
        rows.append([*_edge_raw(t,q),-1,-t,-q])
        rhs.append(0)
    bounds = [(0,1) if i in allowed else (0,0) for i in range(8)]
    with catch_warnings():
        filterwarnings("ignore",message="Unrecognized options detected.*",category=Warning)
        result = linprog([*map(float,values),*map(float,moments)],A_ub=rows,b_ub=rhs,
                         bounds=bounds+[(-10000,10000),(-200,200),(-200,200)],
                         method="highs-ds",options={"threads":1})
    if not result.success:
        raise ValueError("Joint (t,q) pricing failed: "+result.message)
    return [F(float(z)).limit_denominator(10**6) for z in result.x]


def _checked_terms(candidate):
    if len(candidate)!=11:
        raise ValueError("Incomplete joint flag price vector")
    weights = list(map(F,candidate[:8]))
    if min(weights)<0:
        raise ValueError("Negative multiplier of a geometric counting inequality")
    # Exact repairs preserve validity and leave the edge-grid cost fixed.
    weights[6] += max(F(0),F(_dot(PRISM,weights),4))
    weights[7] += max(F(0),F(_dot(CUBE,weights),6))
    p,qprice = map(F,candidate[-2:])
    intercept = max(_dot(weights,_edge_raw(t,q))-p*t-qprice*q for t,q in _grid())
    if _dot(CUBE,weights)>0 or _dot(PRISM,weights)>0:
        raise ValueError("Uneliminated nonnegative three-face count")
    return weights,(intercept,p,qprice)


def _replay(resources,ff,candidate):
    weights,(intercept,tp,qp) = _checked_terms(candidate)
    return conic.plus(*(conic.times(w,r) for w,r in zip(weights,resources,strict=True)),
                      conic.times(intercept,ff),conic.times(3*tp,T0),conic.times(4*qp,Q0))


def row_candidates(parent,point):
    resources,threshold = _resources(parent,point)
    ff = simplex._ff_edges(parent)
    values = [conic.value(row,point) for row in resources]
    moments = [conic.value(row,point) for row in (ff,conic.times(3,T0),conic.times(4,Q0))]
    out,seen = [],set()
    for name,allowed in (("combinatorial",set(range(6))),("all",set(range(8)))):
        candidate = _proposal(values,moments,allowed)
        weights,affine = _checked_terms(candidate)
        form = _replay(resources,ff,candidate)
        slack = conic.value(form,point)
        if slack!=_dot(weights,values)+_dot(affine,moments):
            raise ValueError("Joint three-face row does not replay in original incidence units")
        key = tuple(sorted(form.items()))
        if key not in seen and slack<0:
            out.append((BANK+"_"+name,form,dict(inequality_weights=dict(zip(LABELS,weights,strict=True)),
                        edge_affine=affine,prism_threshold=threshold,source_slack=slack,
                        checked_edge_states=len(_grid()))))
            seen.add(key)
    return out


def local_checks():
    # Extract every edge flag on actual simplex, prism, cube and pyramid
    # boundaries, including all possible finite/ideal vertex markings.
    shapes = {
        "tetrahedron":((0,1,2),(0,1,3),(0,2,3),(1,2,3)),
        "prism":((0,1,2),(3,4,5),(0,1,4,3),(1,2,5,4),(2,0,3,5)),
        "cube":((0,1,2,3),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)),
        "pyramid":((0,1,2,3),(0,1,4),(1,2,4),(2,3,4),(3,0,4))}
    checked = 0
    for name,boundary in shapes.items():
        verts = set().union(*map(set,boundary))
        for count in range(len(verts)+1):
            for allowed in combinations(sorted(verts),count):
                finite = set(allowed)
                # In an actual three-face a finite vertex has degree three.
                if any(sum(v in face for face in boundary)!=3 for v in finite):
                    continue
                mark = [len(f) if set(f)<=finite else 0 for f in boundary]
                edges = {}
                for code,face in zip(mark,boundary,strict=True):
                    for a,b in zip(face,(*face[1:],face[0]),strict=True):
                        if a in finite and b in finite:
                            edges.setdefault(tuple(sorted((a,b))),[]).append(code)
                counts = Counter(tuple(sorted(pair)) for pair in edges.values())
                h,p,c = (int(name==s and finite==verts) for s in ("tetrahedron","prism","cube"))
                tr,qu = mark.count(3),mark.count(4)
                if (counts[3,3]!=6*h or counts[3,4]>tr+4*p or counts[4,4]>qu+6*c
                        or 2*(1-h-p-c)>len(boundary)-tr-qu
                        or 4*h+2*p>tr or 6*c+3*p>qu):
                    raise ValueError("Failed a vertex-colored three-face lift")
                checked += 1
    for i in range(8):
        probe = [int(j==i) for j in range(8)]+[0,F(-1,3),F(2,7)]
        weights,(a,b,c) = _checked_terms(probe)
        if any(a+b*t+c*q<_dot(weights,_edge_raw(t,q)) for t,q in _grid()):
            raise ValueError("Failed native grid support or exact multiplier correction")
    return dict(finite_edge_states=len(_grid()),colored_boundaries=checked,
                exact_projection_with_both_geometric_supplies=True,
                projected_distance_threshold=7)
