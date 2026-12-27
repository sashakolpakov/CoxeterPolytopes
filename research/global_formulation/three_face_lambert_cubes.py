"""Joint finite-corner and dihedral budgets for compact cubical three-faces.

Use Q for all-finite quadrilaterals, C for compact cubical three-faces,
and R_Q for the right corners on Q. Each marked face has at least one
acute corner and belongs to n-2 three-faces. Thus the total number of
acute plane corners beyond one per face on all cubes is at most
S=(n-2)(3Q-R_Q). This bound charges each individual face with its actual
excess. It applies even when other kinds of three-faces share it.

At a finite trihedral vertex the spherical cosine rule gives 0,1,3,3
acute plane corners if k=0,1,2,3 dihedrals are acute, respectively:
a plane corner is acute precisely if its opposite dihedral is acute
or both other incident dihedrals are acute. Let N_k count the respective
vertices in one cube. Each coordinate class has an acute dihedral by
the compact prismatic four-circuit test, hence at least three cube edges
are acute. For a six-Lambert cube (one acute corner on every facet)
there are exactly three, and N_2=0, by summing the rule at all vertices.
The three edges form a matching (N0,N1,N3)=(2,6,0) or a star (4,3,1).
At both endpoints of a matching edge the opposite plane angle equals its
dihedral angle. The directionwise equality here needs no Coxeter labels
on the projected three-face.

A choice of three marked nodes in the spherical native forest at a
finite vertex determines exactly one three-face through that vertex.
N0 requires all marks to be in distinct components, and N1 requires
exactly two in a common component. For component ranks r summing to n
the count of unordered distinct-component triples is
 e3=(n^3-3n*sum r^2+2*sum r^3)/6.
At a k=1 cube vertex its unique acute plane corner is on a marked face.
If that pair lies in a native tree of rank r, there are n-r choices
for the third mark in another component. Each such cube vertex uses
one of these slots. For each of the regular, coarse-extra, and unpaid
finite acute cells, price an upper bound on the weighted marked-corner
population by h times its mass plus the census of (n-r-h)_+ across
all available native pairs in that cell. This allows every finite type.

At k=3 all three marks are in a common tree and each pair remains
connected when the third mark is deleted, by the projected Gram test.
Their three unique paths therefore have an unmarked branching median.
The marks occupy the three distinct arms of a trivalent node of a
spherical Coxeter diagram. In D_r this gives exactly r-3 triples
(both short leaves and one point on the stem); E6,E7,E8 give 4,6,8.
No other irreducible spherical type branches. The resulting capacity F
counts triples, with every native triple representing only one three-face.

Let B0,B1,F be these three capacities. Nonnegative weights on (N0,N1,
N3,plane-acute-minus-6) give uniform linear inequalities after taking
the minimum score over every subset of the twelve cube edges meeting all
three direction classes. The finite table allows all plane angles and
all omitted wall labels consistent with these necessary incidence rules.
Prices can be proposed numerically; coefficient construction and pattern
minimization are exact. For six-Lambert cubes one can also charge at most
S non-Lambert cubes and apply the two exact endpoint profiles to the rest.
All statements concern the fixed dimension-57 outer LP and permit ideal
vertices anywhere outside each compact cube.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod

from . import coarse_face_capacity as coarse, conic, data, polygon_vertex_status as status
from . import shared_mixed_edges as mixed, three_face_cube_flags as cubes


N = mixed.N
BANK = "three_face_lambert_cubes"
SOURCE = "research/global_formulation/three_face_lambert_cubes.py"
SOURCES = tuple(sorted({*cubes.SOURCES, SOURCE, "research/global_formulation/quad_local_cover.py"}))


def _fork_triples(kind, rank):
    if kind == "D":
        return rank-3
    if kind == "E":
        return 2*(rank-4)
    return 0


@cache
def _native(t):
    kind, r = t
    graph = data.graph(kind,r)
    counts = [0,0,0]
    for a in range(r):
        for b,d in coarse._distances(graph,a).items():
            if a >= b:
                continue
            regular = r <= 17 or d <= 8 or (d == 9 and min(len(graph[a]),len(graph[b]))==1)
            cell = 0 if regular else (1 if d==9 else 2)
            counts[cell] += 1
    return tuple(counts)


def _cells():
    acute = conic.plus(conic.times(4,cubes._q()),
                       {status._role_name("quad",0,0,"right"): F(-1)})
    regular = {status._role_name("quad",0,0,"finite"): F(1)}
    loss = {status._role_name("quad",0,0,"coarse_extra_finite"): F(1)}
    return regular,loss,conic.plus(acute,conic.times(-1,regular),conic.times(-1,loss))


def _surplus():
    return conic.times(N-2,conic.plus(conic.times(3,cubes._q()),
                       {status._role_name("quad",0,0,"right"): F(-1)}))


def _outside(parent, point, finite, unit):
    bound = {}
    prices = []
    for cell,mass in enumerate(_cells()):
        histogram = {}
        for t,slot in finite.items():
            count = _native(t)[cell]
            if count and point[slot]:
                cost = N-t[1]
                histogram[cost] = histogram.get(cost,F(0))+unit*point[slot]*count
        m = conic.value(mass,point)
        h = min({0,N-2,*histogram},key=lambda h: (
            h*m+sum((k-h)*c for k,c in histogram.items() if k>h),h))
        rebates = {slot:unit*_native(t)[cell]*(N-t[1]-h) for t,slot in finite.items()
                   if _native(t)[cell] and N-t[1]>h}
        bound = conic.plus(bound,conic.times(h,mass),rebates)
        prices.append(h)
    return bound,prices


def _capacities(parent, point):
    finite,_,scale,_ = mixed._populations(parent)
    unit = scale/N**3
    all_right,branch = {},{}
    for (kind,r),slot in finite.items():
        value = F(r*(N-r)*(N-2*r),6)
        if value:
            all_right[slot] = unit*value
        count = _fork_triples(kind,r)
        if count:
            branch[slot] = unit*count
    outside,prices = _outside(parent,point,finite,unit)
    return (all_right,outside,branch,_surplus()),prices


@cache
def _patterns():
    vertices = tuple(product((0,1),repeat=3))
    classes = []
    for axis in range(3):
        pairs = []
        for i,v in enumerate(vertices):
            if not v[axis]:
                other = list(v)
                other[axis] = 1
                pairs.append((i,vertices.index(tuple(other))))
        classes.append([tuple(edge for k,edge in enumerate(pairs) if mask & (1<<k))
                        for mask in range(1,16)])
    patterns = set()
    for first,second,third in product(*classes):
        degrees = [0]*8
        for a,b in (*first,*second,*third):
            degrees[a] += 1
            degrees[b] += 1
        n0,n1,n2,n3 = (degrees.count(i) for i in range(4))
        surplus = n1+3*n2+3*n3-6
        patterns.add((n0,n1,n3,surplus))
    return tuple(sorted(patterns))


def _combined(capacities, demand, weights, lambert):
    if len(weights)!=4 or min(weights)<0:
        raise ValueError("A compact cube resource has a negative price")
    signatures = [s for s in _patterns() if not lambert or not s[3]]
    minimum = min(sum(a*b for a,b in zip(s,weights,strict=True)) for s in signatures)
    if minimum<=0:
        raise ValueError("A positive cube demand multiplier is required")
    # Every non-six-Lambert cube uses at least one unit of the surplus.
    observed = conic.plus(demand,conic.times(-1,capacities[3])) if lambert else demand
    return conic.plus(*(conic.times(w,cap) for cap,w in zip(capacities,weights,strict=True)),
                      conic.times(-minimum,observed)),minimum


def row_candidates(parent, point):
    """Exact rows in original coordinates, all-cube and six-Lambert projections."""
    import numpy as np
    from scipy.optimize import linprog
    from warnings import catch_warnings, filterwarnings
    capacities,prices = _capacities(parent,point)
    demand = conic.times(F(1,12),cubes.cube_demand(point=point))
    result = []
    def record(tag,weights,lambert):
        row,minimum = _combined(capacities,demand,weights,lambert)
        result.append((BANK+"_"+tag,row,dict(finite_rank_prices=prices,weights=list(weights),
                       minimum=minimum,six_lambert=lambert,source_slack=conic.value(row,point))))
    for tag,weights in (("outside_fork",(0,1,3,2)),("right",(1,0,0,1))):
        record(tag,weights,False)
    for tag,weights in (("right",(1,0,0,0)),("outside_fork",(0,1,3,0)),
                        ("right_outside",(3,2,0,0))):
        record("six_lambert_"+tag,weights,True)
    for lambert in (False, True):
        patterns = [s for s in _patterns() if not lambert or not s[3]]
        costs = [float(conic.value(form,point)) for form in capacities]
        with catch_warnings():
            filterwarnings("ignore",message="Unrecognized options detected.*",category=Warning)
            solution = linprog(costs,A_ub=-np.array(patterns,dtype=float),b_ub=-np.ones(len(patterns)),
                               bounds=[(0,1)]*4,method="highs-ds",options={"threads":1})
        if not solution.success:
            raise ValueError("Local cube resource pricing failed: "+solution.message)
        weights = tuple(max(F(0),F(float(w)).limit_denominator(4096)) for w in solution.x)
        if min(sum(a*b for a,b in zip(s,weights,strict=True)) for s in patterns)>0:
            record("six_lambert_joint" if lambert else "joint",weights,lambert)
    return result


def local_checks():
    profiles = _patterns()
    if {p for p in profiles if p[3]==0}!={(2,6,0,0),(4,3,1,0)}:
        raise ValueError("The six-Lambert cube endpoint profiles are incomplete")
    if min(p[3] for p in profiles)<0:
        raise ValueError("A cube circuit has lost its required acute corner")
    for ranks in ((57,), (17,17,23), (1,1,1,54), (9,19,29), (3,5,8,17,24)):
        n = sum(ranks)
        triple = sum(prod(t) for t in combinations(ranks,3))
        if 6*triple!=sum(r*(n-r)*(n-2*r) for r in ranks):
            raise ValueError("Repeated components produced an incorrect right trihedron count")
    for t in (("A",8),("B",7),("D",8),("E",6),("E",7),("E",8),("F",4),("H",4)):
        graph = data.graph(*t)
        deletions = mixed._deletions(graph)
        observed = sum(all(deletions[i][1][j] & (1<<k) for i,j,k in ((a,b,c),(b,c,a),(c,a,b)))
                       for a,b,c in combinations(range(t[1]),3))
        if observed!=_fork_triples(*t):
            raise ValueError("The spherical Steiner branch count differs from literal deletions")
        if sum(_native(t))!=t[1]*(t[1]-1)//2:
            raise ValueError("The three native corner cells lost a pair")
    for weights,expected in (((0,1,3,2),6),((1,0,0,1),2)):
        if min(sum(a*b for a,b in zip(p,weights,strict=True)) for p in profiles)!=expected:
            raise ValueError("Endpoint/surplus cube count projection failed")
    return dict(admitted_edge_patterns=15**3,distinct_signatures=len(profiles),six_lambert_signatures=2,
                repeated_rank_fixtures=5,steiner_census_fixtures=8)
