"""Projected triangle adjacency through the common three-face of three edge directions.

Take three incident edge directions i,j,k at a finite (simple) vertex A.
The common n-3 facets other than the three omitted native nodes contain
a unique three-face G: at A the face lattice is that of the simple cone,
and intersection with those facets is a face of the whole polytope.
It contains the two-faces ij,ik,jk. Suppose ij and ik are triangles and
the far endpoint B of edge i is finite. Their third vertices C,D are
distinct: otherwise the same three vertices would span the same two-face.
At A and B the three-face is trivalent, and AB, AC, AD, BC, BD are its
edges. If G had a fifth vertex, removing C and D would disconnect the
component {A,B} from that vertex. The graph of a convex 3-polytope is
3-connected (Balinski; also the polyhedral 3-connectivity theorem).
Use the closed projective Klein realization of the finite-volume chamber:
the compactified three-face is a Euclidean convex 3-polytope, including
any of its ideal vertices. Thus G is a tetrahedron and jk is triangular.
Nothing requires C or D, or any other potential vertex, to be finite.

For any disjoint sets A,B of supporting-white bins, find edge-disjoint
triples of pairs inside each spherical native component T: the two
arms ij,ik must belong to A and the base jk to B. Each triple needs a
nontriangle arm, a triangle base, or a finite--ideal edge in its center
direction. The first two resources are finite corner counts in the
indicated bins. The pair-disjoint packing charges each actual corner at
most once. In a mixed deletion profile use the maximum number of chosen
triples having one native node of that profile as center. This bounds
reuse regardless of the identification of T at a physical vertex.
All lift counts are divided by f_2.

Only the unique component with rank>28 can contain three nodes giving
different bins. In a smaller component, either an untouched giant fixes
the same high bin at all three pairs, or no giant exists and all bins
are low. Therefore all spherical types and arbitrary spectator forests
are covered for this complete within-component family. The support pair
used in pricing can be chosen at a relaxation point; the inequality
is unconditional and uses original parent coordinates.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations

from . import conic, mixed_edge_forest_transport as transport, shared_mixed_edges as mixed
from . import shared_white_face_histogram as hist, supporting_counts, white_rank_payment as white
from .moments import Program


BANK = "tetrahedral_triangle_closure"
N,LOW,BINS = hist.N,hist.LOW,hist.BINS
SOURCES = tuple(sorted(set((*hist.SOURCES,*transport.SOURCES,
    "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/tetrahedral_triangle_closure.py"))))


@cache
def _table(t):
    graph = supporting_counts.labelled_graph(*t)
    r = len(graph)
    bins = [[-1]*r for _ in graph]
    for i,j in combinations(range(r),2):
        h = max(LOW,white._maxpart(graph,(i,j)))
        bins[i][j] = bins[j][i] = h
    profiles = transport._profiles(t,False)
    lookup = {sig:i for i,(sig,_) in enumerate(profiles)}
    roles = []
    for i in range(r):
        unseen = set(range(r))-{i}
        parts = []
        while unseen:
            v = unseen.pop()
            todo,nodes = [v],{v}
            while todo:
                for w in graph[todo.pop()]:
                    if w in unseen:
                        unseen.remove(w)
                        todo.append(w)
                        nodes.add(w)
            parts.append(transport._type((supporting_counts.family(graph,nodes),len(nodes))))
        roles.append(lookup[tuple(sorted(parts))])
    if Counter(roles)!=Counter({i:m for i,(_,m) in enumerate(profiles)}):
        raise ValueError("Native center multiplicities disagree with the original mixed-edge roles")
    return bins,roles


def _pack(t,arms,bases):
    bins,roles = _table(t)
    r = len(roles)
    used = set()
    count,loads = 0,Counter()
    for i in range(r):
        others = [j for j in range(r) if bins[i][j] in arms]
        center = 0
        for j,k in combinations(others,2):
            if bins[j][k] not in bases:
                continue
            keys = (tuple(sorted((i,j))),tuple(sorted((i,k))),(j,k))
            if used.isdisjoint(keys):
                used.update(keys)
                center += 1
        count += center
        loads[roles[i]] = max(loads[roles[i]],center)
    if len(used)!=3*count:
        raise ValueError("Tetrahedral closure packing reused a native corner")
    return count,loads


def _budgets(h):
    def v(s):
        return f"{hist.BANK}_{h}_{s}"
    tri = {v("triangles"):F(3),v("triangle_ideal_corner"):F(-1)}
    other = {v("quadrilaterals"):F(4),v("large_faces"):F(5),v("extra_sides"):F(1),
             v("quad_ideal_corner"):F(-1),v("residual_ideal_corner"):F(-1)}
    return tri,other


def _row(finite,unit,arms,bases):
    if not arms or not bases or arms & bases or not (arms | bases) <= set(BINS):
        raise ValueError("A closure cut needs disjoint nonempty supporting bins")
    row = conic.plus(*(_budgets(h)[1] for h in sorted(arms)),
                     *(_budgets(h)[0] for h in sorted(bases)))
    demand = 0
    for t,slot in finite.items():
        if t[1] <= LOW:
            continue
        count,loads = _pack(t,arms,bases)
        if count:
            row[slot] = -unit*count
            demand += count
        for role,load in loads.items():
            if load:
                row[transport._name(False,t,role)] = F(load)
    return row,demand


def _schemas(point):
    # The fixed triple of bins gives a reference row even when generating
    # a model without a pricing point. It applies to every native host.
    pairs = [(frozenset((47,48)),frozenset((39,)))]
    if point is not None:
        q = {h:tuple(sum(c*F(point.get(v,0)) for v,c in side.items()) for side in _budgets(h))
             for h in BINS}
        for fraction in (F(0),F(1,16),F(1,8),F(1,4)):
            a = frozenset(h for h,(tri,no) in q.items() if tri>0 and no<=fraction*(tri+no))
            b = frozenset(h for h,(tri,no) in q.items() if tri<=fraction*(tri+no) and h not in a)
            if a and b and (a,b) not in pairs:
                pairs.append((a,b))
    return pairs


def extend(parent,point=None):
    if BANK in parent["metadata"] or hist.BANK not in parent["metadata"]:
        raise ValueError("Requires the shared face bins and a fresh tetrahedral closure")
    finite,_,sf,_ = mixed._populations(parent)
    p,choices = Program(),[]
    for i,(a,b) in enumerate(_schemas(point)):
        row,demand = _row(finite,sf/N**3,a,b)
        slack = sum(c*F(point.get(v,0)) for v,c in row.items()) if point is not None else None
        if i==0 or (demand and slack<0):
            p.ge(f"{BANK}_{i}",row)
            choices.append(dict(arm_bins=sorted(a),base_bins=sorted(b),
                                native_triples_across_types=demand,original_unit_slack=slack))
    details = dict(ambient_dimension=N,choices=choices,added_variables=0,added_scalar_rows=len(p.blocks),
                   normalized_original_mixed_roles=True,common_three_face=True)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:details})),details


def local_checks():
    bins,_ = _table(("D",57))
    if (bins[0][8],bins[0][48],bins[8][48])!=(48,47,39):
        raise ValueError("The explicit long-stem three-face incidence changed")
    count,_ = _pack(("D",57),frozenset((47,48)),frozenset((39,)))
    if count<1:
        raise ValueError("The complete native packing lost every marked three-face")
    # A second regression verifies the logical toll for all binary face
    # statuses, including the non-simplicial-cusp exception.
    from itertools import product
    for x,y,z,ideal in product(range(2),repeat=4):
        if not ideal and x and y and not z:
            continue
        if 2-x-y+z+ideal<1:
            raise ValueError("A permitted tetrahedral pattern exceeds its indicator toll")
    return dict(explicit_D57_stem_pair_bins=[48,47,39],native_D57_disjoint_triples=count,
                finite_and_ideal_endpoint_statuses=True)
