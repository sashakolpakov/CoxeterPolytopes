"""Triangle capacities of whole physical edges in a finite-volume Coxeter chamber.

Fix one simplex factor at each cusp endpoint (at a finite endpoint use
all directions). Select m incident triangles varying only those factors.
The edge link is a simplex. Releasing the m corresponding containing walls
gives an (m+1)-face F. Each endpoint is simple in F: at a cusp the induced
link varies only in one factor, hence is an m-simplex. The m distinct third
vertices and the other endpoint exhaust all neighbors of each endpoint.
Removing the m third vertices would disconnect those two vertices from
anything else. Balinski's theorem on the bounded Klein closure proves F
is a simplex. The case m=0 just gives the original edge.

Its m+2 side facets lift to distinct original walls. Together with the
supporting whites they have indefinite Gram: projecting off the spherical
white block gives the full-spanning facet normals of a hyperbolic simplex
(the facet hyperplanes of a nondegenerate projective simplex have no common
projective point). Deleting any sidewall leaves a subdiagram at its opposite
vertex, hence PSD. A minimal indefinite core thus contains all m+2 marks.
Its order is at most ten by the Vinberg/Chein classification. Thus m<=8.
When every vertex is finite, m=8 would give a ten-node Lanner diagram,
whereas the compact classification ends at five. The same proof allows
any subset of triangles, for instance only the all-finite ones.

At a mixed edge, sum min(r,8) over all cusp factors. At an ideal--ideal
edge each intrinsic connected component of its spherical diagram lies in
one factor at both ends. Its s nodes can therefore supply at most min(s,8)
triangles. Both endpoints compute this same bound. A further cap selects
all factors of rank >=a at either end, with at most t such factors on each
side. Their intersecting groups form a p by q array with each entry <=8.
Every remaining triangle uses a direction outside the selection on one or
both ends. Use 8pq<=4t(p+q), and sum R-sum_selected(r-4t) over both ends.
Native units count every cusp edge end. Subtract the actual mixed ends
before charging ideal--ideal triangles. All counts are per two-face.
"""
from fractions import Fraction as F

from . import conic, mixed_edge_forest_transport as transport, shared_mixed_edges as mixed

N, R = transport.N, transport.R
SOURCES = tuple(sorted({*transport.SOURCES, "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/triangle_edge_simplexes.py",
    "results/fresh_high_rank_quasilanner_census_20261017.md",
    "data/references/fresh_finite_edge_cusp_tradeoff_20261017_chein.pdf"}))
T = tuple(f"triangles_with_{j}_ideals" for j in range(4))


def row_forms(parent):
    finite, ideal, sf, si = mixed._populations(parent)
    finite_ends = {slot: sf*r/N**3 for (_,r),slot in finite.items()}
    ff_ends = conic.plus(finite_ends, {transport.MASS:F(-1)})
    ii_ends = conic.plus({"count_f1":F(2), transport.MASS:F(-1)},conic.times(-1,finite_ends))
    out = {"finite_compact":conic.plus(conic.times(F(7,2),ff_ends),{T[0]:F(-3)}),
           "finite_all":conic.plus(conic.times(4,ff_ends),{T[0]:F(-3),T[1]:F(-1)})}
    profiles = {key:transport._profiles(key,True) for key in ideal}
    def capacities(cost):
        all_ends, mixed_ends = {},{}
        for key,slot in ideal.items():
            for j,(forest,multiplicity) in enumerate(profiles[key]):
                c = cost(key[1],forest)
                if c:
                    name = transport._name(True,key,j)
                    mixed_ends[name] = F(c)
                    all_ends[slot] = all_ends.get(slot,F(0))+si*c*multiplicity/(N*(key[1]+1))
        return all_ends,mixed_ends

    _,mixed_capacity = capacities(lambda r,forest:min(8,r))
    out["mixed_by_factor"] = conic.plus(mixed_capacity,{T[1]:F(-2),T[2]:F(-2)})
    capacity,used = capacities(lambda r,forest:sum(min(8,s) for _,s in forest))
    out["ideal_by_common_component"] = conic.plus(capacity,conic.times(-1,used),{T[2]:F(-2),T[3]:F(-6)})
    for t in range(1,4):
        lower = max(4*t+1, R//(t+1)+1)
        for a in sorted({lower, max(lower, R//(t+1)+5)}):
            savings,used = capacities(lambda r,forest:(r-4*t) if r>=a else 0)
            out[f"ideal_rectangle_{t}_{a}"] = conic.plus(conic.times(R,ii_ends),
                conic.times(-1,savings),used,{T[2]:F(-1),T[3]:F(-3)})
    return out


def local_checks():
    from itertools import product
    for word in product((0,1),repeat=4):
        triangles = [0]*4
        for v in range(4):
            triangles[sum(word)-word[v]] += 1
        edges = [sum(word[i]+word[j]==h for i in range(4) for j in range(i+1,4)) for h in range(3)]
        t0,t1,t2,t3 = triangles
        if [3*t0+t1,2*t1+2*t2,t2+3*t3] != [2*x for x in edges]:
            raise ValueError("The simplex edge multiplicities disagree")
    for t in range(1,4):
        for p,q in product(range(t+1),repeat=2):
            if 8*p*q>4*t*(p+q):
                raise ValueError("Endpoint rectangle domination failed")
    return dict(tetrahedral_endpoint_colorings=16,maximum_triangles_per_factor_pair=8,
                maximum_all_finite_triangles_on_finite_edge=7,
                mixed_and_ideal_endpoints_counted=True)
