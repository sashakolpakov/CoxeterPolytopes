"""Triangle obligations on the entire native path of a compact Lambert quad.

At its sole acute corner a compact Lambert quadrilateral has two marks i,j
in one spherical tree. For every internal path node z the spoke has right
dihedral at all four base corners in the three-face obtained by releasing z.
The prism/pyramid lemma in three_face_spoke_flags gives a triangular face
with marks (i,z) or (j,z) at this very vertex. Assign z to one such endpoint.
Any two directions assigned to i are also a triangle: their triangles
share the edge along i with two finite endpoints, so tetrahedral closure
applies. The same holds for j. Thus the path nodes split into two triangle
cliques containing opposite endpoints.

If the path has g=d-1 internal nodes and m of their far endpoints are ideal,
each of those m is the apex of an ideal square pyramid and supplies BOTH
arm triangles. The other g-m give compact triangle arms. The finite-finite
edge cap in triangle_edge_simplexes is eight for all triangles and seven
for compact triangles. Consequently g+m<=16 and g-m<=14, so d<=16.

Take all native paths with distances in a chosen interval within [2,16].
Each Lambert pair (i,j) in this interval demands g triangular arms, or in
the clique test demands C(a+1,2)+C(b+1,2) triangles where a+b=g and
|a-b|<=1. A prospective triangle pair u,v can supply each containing
marked path at most once. The arms test counts extensions on either end
of u,v, the clique test counts all two-sided extensions except the path
u,v itself (the opposite marks are in different classes). This is an
upper bound uniform over all actual occupations of the other pairs.

Use the maximal demand H on every pair at distance >16 since no such pair
can be Lambert. A compact quad with a>=2 acute corners supplies at most
2(a-1) non-Lambert acute corners. Thus their number over all quadrilaterals
is at most A+A0-2Q0, where A is the finite acute quad count, A0 the acute
corner count on compact quads and Q0 their number. Charge each at most H.
It follows that sum_Q demand - sum_triangle supply <= H(A+A0-2Q0).

The integrated demand-minus-supply is minorized by shared native cell
prices. A physical pair can be on one quad, one triangle, or a different
face. If its demand and supply are D and B, prices q and t consume at most
max(0,q-D,t+B) on that pair. Fractional splits use the very same finite
weight shares as the parent's original marginals. The lift works for all
forest types and arbitrary dihedral labels, with n=57 in the implementation.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import coarse_face_capacity as coarse, conic, data, finite_angle_spectrum as spectrum
from . import marked_wall_face_payments as marked, polygon_vertex_status as status
from . import three_face_spoke_flags as spoke, triangle_edge_simplexes as edge


BANK = "three_face_lambert_path"
SOURCES = tuple(sorted({*spoke.SOURCES, *edge.SOURCES,
                       "research/global_formulation/three_face_lambert_path.py",
                       "research/global_formulation/tetrahedral_triangle_closure.py"}))
CELLS = ("direct", "ordinary", "coarse_only", "loss", "uncovered")
MAX_D = 16


def _demand(d, mode):
    if mode == "arms":
        return d-1
    a, b = (d-1)//2, d//2
    return comb(a+1, 2)+comb(b+1, 2)


@cache
def _paths(shape):
    """Cumulative number of native containing paths by length at each pair."""
    graph = [set(row) for row in shape]
    dist = [coarse._distances(graph, i) for i in range(len(graph))]
    out = []
    for u, v in combinations(range(len(graph)), 2):
        s = dist[u][v]
        left, right = Counter(), Counter()
        if s < MAX_D:
            for i in range(len(graph)):
                a, b = dist[u][i], dist[v][i]
                if a+s == b:
                    left[a] += 1
                if b+s == a:
                    right[b] += 1
        arms, clique = [0], [0]
        for d in range(1, MAX_D+1):
            rem = d-s
            arm = left[rem]+right[rem] if rem > 0 else 0
            both = sum(left[a]*right[rem-a] for a in range(1,rem)) if rem > 1 else 0
            arms.append(arms[-1]+arm)
            clique.append(clique[-1]+arm+both)
        out.append((u,v,s,tuple(arms),tuple(clique)))
    return out


@cache
def _types(t):
    graph = data.graph(*t)
    runs = _paths(tuple(tuple(sorted(adj)) for adj in graph))
    out = []
    literal = spoke._literal()
    for u, v, d, arms, clique in runs:
        w = literal.finite_same_weight(t, u, v)
        k = int(t[1] <= 17 or d <= 9)
        loss = int(t[1] > 17 and d == 9 and min(len(graph[u]),len(graph[v])) > 1)
        shares = (int(d==1), w-int(d==1), k-w-loss, loss, 1-k)
        if min(shares)<0 or sum(shares)!=1:
            raise ValueError("Native obligations do not reproduce finite weight shares")
        out.append((d,arms,clique,[(c, m) for c,m in zip(CELLS,shares) if m]))
    return out


def _registered_margins(parent, group):
    w, extra, uncovered = spectrum._group_scales(group)
    direct = {group+"_finite_direct": F(1)}
    loss = marked._margins(set(parent["variables"]))[group+"_loss_finite"]
    return dict(direct=direct, ordinary=conic.plus(w,conic.times(-1,direct)),
                coarse_only=conic.plus(extra,conic.times(-1,loss)), loss=loss, uncovered=uncovered)


def _exception():
    return conic.form(quadrilaterals=4, quad_right_corner=-1, quad_ideal_corner=-1,
                      quad_0_ideal_0_mixed_sides=2, polygon_status_quad_0_0_right=-1)


def _hist(t, mode, lo, hi):
    height = 1 if mode == "cap" else _demand(hi,mode)
    bins = Counter()
    for d, arms, clique, shares in _types(t):
        if mode == "cap":
            reward, load = int(d>MAX_D), 0
        else:
            cost = arms if mode == "arms" else clique
            reward = height if d>MAX_D else _demand(d,mode) if lo<=d<=hi else 0
            load = cost[hi]-cost[lo-1]
        for cell,m in shares:
            bins[cell,reward,load] += m
    return bins, height


def _observed(parent, point, finite, unit, schema):
    shares = defaultdict(Counter)
    for t, slot in finite.items():
        if not point[slot]:
            continue
        bins, _ = _hist(t,*schema)
        for (cell,d,b),count in bins.items():
            shares[cell][d,b] += unit*point[slot]*count
    margins = [_registered_margins(parent,g) for g in ("quad","triangle")]
    prices = {}
    value = F(0)
    for c in CELLS:
        qm, tm = (conic.value(m[c],point) for m in margins)
        pairs = shares[c]
        q = t = F(0)
        for _ in range(3):
            costs = Counter()
            for (d,b),count in pairs.items():
                costs[d+max(0,t+b)] += count
            q = spoke._threshold(costs,qm)
            costs = Counter()
            for (d,b),count in pairs.items():
                costs[-b+max(0,q-d)] += count
            t = spoke._threshold(costs,tm)
        prices[c] = (q,t)
        value += q*qm+t*tm-sum(count*max(0,q-d,t+b) for (d,b),count in pairs.items())
    h = 1 if schema[0]=="cap" else _demand(schema[2],schema[0])
    slack = h*conic.value(_exception(),point)-value
    return slack, prices, h


def row(parent, schema, prices):
    mode,lo,hi = schema
    if mode not in ("cap","arms","clique") or not 2<=lo<=hi<=MAX_D or set(prices)!=set(CELLS):
        raise ValueError("Invalid Lambert interval or native-cell prices")
    finite,_,scale,_ = spoke.mixed._populations(parent)
    unit=scale/spoke.N**3
    cap={}
    for t, slot in finite.items():
        bins,h = _hist(t,*schema)
        cost=sum(m*max(0,F(prices[c][0])-d,F(prices[c][1])+b) for (c,d,b),m in bins.items())
        if cost:
            cap[slot] = unit*cost
    terms=[conic.times(h,_exception()),cap]
    for j,group in enumerate(("quad","triangle")):
        margins=_registered_margins(parent,group)
        terms.extend(conic.times(-F(prices[c][j]),margins[c]) for c in CELLS)
    return conic.plus(*terms)


def row_candidates(parent, point):
    """Price families, return the best independently reconstructed row per method."""
    finite,_,scale,_=spoke.mixed._populations(parent)
    intervals=((2,2),(2,4),(2,7),(2,9),(3,6),(4,9),(5,12),(7,16),(2,16))
    out=[]
    for mode in ("cap","arms","clique"):
        candidates=[]
        for lo,hi in ((2,16),) if mode=="cap" else intervals:
            schema=(mode,lo,hi)
            slack, prices, h=_observed(parent,point,finite,scale/spoke.N**3,schema)
            candidates.append((slack/h,schema,prices,slack))
        _,schema,prices,slack=min(candidates,key=lambda candidate:candidate[0])
        form=row(parent,schema,prices)
        if conic.value(form,point)!=slack:
            raise ValueError("Native Lambert projection lost its original-unit evaluation")
        out.append((BANK+"_"+mode,form,dict(schema=schema,prices=prices,source_slack=slack)))
    return out


def local_checks():
    if max(g for g in range(58) for m in range(g+1) if g-m<=14 and g+m<=16)!=15:
        raise ValueError("Compact and total simplex-edge caps give the wrong path limit")
    for kind,rank in (("A",7),("D",7),("E",6)):
        graph=data.graph(kind,rank)
        distances=[coarse._distances(graph,i) for i in range(rank)]
        runs=_paths(tuple(tuple(sorted(adj)) for adj in graph))
        for u,v,s,arm,clique in runs:
            for d in range(2,rank):
                arms=both=0
                for i,j in combinations(range(rank),2):
                    if distances[i][j]!=d or (i,j)==(u,v):
                        continue
                    if any(distances[i][a]+s+distances[b][j]==d for a,b in ((u,v),(v,u))):
                        both+=1
                        arms+=int(i in (u,v) or j in (u,v))
                if (arm[d]-arm[d-1],clique[d]-clique[d-1])!=(arms,both):
                    raise ValueError("A triangle pair has the wrong native reuse multiplicity")
    return dict(maximum_internal_nodes=15, checked_complete_tree_types=3,
                proof_uses_finite_far_endpoints_only_on_base=True)
