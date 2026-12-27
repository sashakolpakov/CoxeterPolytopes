"""Count the same ideal-corner flags from a mixed edge and around a polygon.

A vertex of the cusp link is a choice of a node a in every affine
simplex factor T. Each link edge from this vertex changes exactly one a
to a different node b in T and determines one incident polygon. Thus an
actual finite-to-ideal edge sees exactly rank(T) flags in each factor,
of colors given by the native pair a,b. We use the three disjoint colors
regular ideal payment, coarse-only payment, and neither. The retained
mixed-edge roles pool deleted nodes only with the same full surviving
diagram. Bound each color count by its minimum and maximum within this
pool, with unit one per occurrence at the ideal end of a physical edge.
No count of spectator completions belongs in that unit.

Viewed from a polygon, the same ideal corner contributes once per
finite neighbor. On a triangle with one or two ideal vertices, the
degrees of the ideal corners toward finite vertices are respectively
2 and 1. On a quadrilateral with one ideal, two adjacent ideals, two
opposite ideals, or three ideals, they are (2), (1,1), (2,2), and
(1,0,1). Pure polygons contribute zero. On a three-ideal quadrilateral
the color flags lie between max(0,C-Q) and min(C,2Q), where C is its
total color mass and Q its face count. On longer polygons, write I for
the ideal corner mass, C for the color mass and M for the mixed sides.
Each ideal corner has at most two finite neighbors, so the respective
bounds are max(0,M-2(I-C)) and min(M,2C). Expand these maxima and minima
linearly and sum over actual faces. These necessary conditions use
existing coordinates on all polygons and allow arbitrary cusp products.
The incidence argument works at any n with its corresponding native
tables. This model uses the audited local payment rules at n=57.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product

from . import coarse_face_capacity as coarse, conic, edge_fork_multiplicity as forks
from . import mixed_edge_forest_transport as transport, polygon_vertex_status as status
from . import quad_local_cover as local, shared_mixed_edges as mixed, supporting_counts
from .moments import Program


BANK = "ideal_mixed_neighbor_flags"
COLORS = ("regular", "coarse_only", "unpaid")
SOURCES = tuple(sorted(set((*status.SOURCES, *transport.SOURCES, *forks.SOURCES,
    "research/global_formulation/polygon_vertex_status.py",
    "research/global_formulation/quad_shared_wall_cuts.py",
    "research/global_formulation/edge_fork_multiplicity.py"))))


@cache
def _native_counts(kind, rank):
    """Three color degrees of each possible deleted node, in native order."""
    graph = supporting_counts.labelled_graph(kind,rank,True)
    order = rank+1
    distances = [coarse._distances(graph,a) for a in range(order)]
    if order<=17:
        small = local._small_paid(kind,order)
    else:
        # The literal long-affine rule uses trivalent vertices and
        # endpoints of every nonsimple bond, including C-type bonds.
        features = [i for i,row in enumerate(graph)
                    if len(row)>=3 or any(label!=3 for label in row.values())]
        near = [any(distances[i][j]<=5 for j in features) for i in range(order)]
    result = []
    for a,row in enumerate(distances):
        counts = [0,0,0]
        for b,distance in row.items():
            if a==b:
                continue
            if order<=17:
                paid = tuple(sorted((a,b))) in small
            else:
                paid = distance<=5 or (distance<=9 and (near[a] or near[b]))
            coarse_paid = order<=17 or distance<=9
            counts[0 if paid else 1 if coarse_paid else 2] += 1
        result.append(tuple(counts))
    return tuple(result)


def _edge_bounds():
    lower = [dict() for _ in COLORS]
    upper = [dict() for _ in COLORS]
    for key in mixed._types(True):
        grouped = defaultdict(list)
        for signature,counts in zip(forks._signatures(*key,True),_native_counts(*key),strict=True):
            grouped[tuple(sorted(transport._type(t) for t in signature))].append(counts)
        roles = transport._profiles(key,True)
        if {sig:len(values) for sig,values in grouped.items()}!=dict(roles):
            raise ValueError("Native affine nodes do not recover the mixed-edge coordinates")
        for index,(sig,_) in enumerate(roles):
            name = transport._name(True,key,index)
            for color,(lo,hi) in enumerate(zip(lower,upper,strict=True)):
                values = [counts[color] for counts in grouped[sig]]
                if min(values):
                    lo[name] = F(min(values))
                if max(values):
                    hi[name] = F(max(values))
    return lower,upper


def _colored_mass(total,regular,extra,color):
    if color=="regular":
        return regular
    if color=="coarse_only":
        return extra
    return conic.plus(total,conic.times(-1,regular),conic.times(-1,extra))


def _class_mass(group,ideals,changes,color):
    name = status._class_name(group,ideals,changes)
    total = {name:F(ideals)}
    regular,extra = [{status._role_name(group,ideals,changes,role):F(1)}
                     for role in ("ideal","coarse_extra_ideal")]
    return _colored_mass(total,regular,extra,color)


def _face_bounds(slots,color):
    fixed = conic.plus(*(conic.times(k,_class_mass(group,j,m,color)) for group,j,m,k in (
        ("triangle",1,2,2),("triangle",2,2,1),("quad",1,2,2),("quad",2,2,1),("quad",2,4,2))))
    q = {status._class_name("quad",3,2):F(1)}
    colored = _class_mass("quad",3,2,color)
    quad_lo = ({},conic.plus(colored,conic.times(-1,q)))
    quad_hi = (colored,conic.times(2,q))
    ideal = conic.form(residual_ideal_corner=1)
    roles = status._margins("residual",slots)
    residual = _colored_mass(ideal,roles["ideal"],roles["coarse_extra_ideal"],color)
    changes = {status.RESIDUAL:F(1)}
    residual_lo = ({},conic.plus(changes,conic.times(-2,ideal),conic.times(2,residual)))
    residual_hi = (changes,conic.times(2,residual))
    return ([conic.plus(fixed,qterm,rterm) for qterm,rterm in product(quad_lo,residual_lo)],
            [conic.plus(fixed,qterm,rterm) for qterm,rterm in product(quad_hi,residual_hi)])


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"])!=(transport.N,transport.N) or BANK in meta:
        raise ValueError("Expected a fresh fixed-dimension mixed ideal flag extension")
    if status.BANK not in meta["moment_coordinates"] or transport.BANK not in meta["moment_coordinates"]:
        raise ValueError("Polygon status and native mixed-edge roles are required")
    slots = set(parent["variables"])
    p = Program()
    edge_lo,edge_hi = _edge_bounds()
    for i,color in enumerate(COLORS):
        face_lo,face_hi = _face_bounds(slots,color)
        for k,lower in enumerate(face_lo):
            p.ge(f"{BANK}_{color}_edge_supply_{k}",conic.plus(edge_hi[i],conic.times(-1,lower)))
        for k,upper in enumerate(face_hi):
            p.ge(f"{BANK}_{color}_face_supply_{k}",conic.plus(upper,conic.times(-1,edge_lo[i])))
    details = dict(dimension=transport.N,colors=list(COLORS),added_variables=0,
                   added_scalar_rows=len(p.blocks),uniform_lift=__doc__)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       {**meta,BANK:details}),details


def local_checks():
    # Enumerate every status and binary marking of ideal corners for
    # triangles, quads, and the first two longer polygons; longer sizes
    # follow by degree <= 2. On a mixed side only its ideal end counts.
    cases = 0
    for sides in (3,4,5,6):
        for word in product(range(3),repeat=sides):  # finite, other ideal, chosen ideal
            j = sum(c!=0 for c in word)
            colored = word.count(2)
            m = sum(bool(c)!=bool(word[i-1]) for i,c in enumerate(word))
            flags = sum((word[i-1]==0)+(word[(i+1)%sides]==0)
                        for i,c in enumerate(word) if c==2)
            if sides>=5:
                lo,hi = max(0,m-2*(j-colored)),min(m,2*colored)
            elif sides==4 and j==3:
                lo,hi = max(0,colored-1),min(2,colored)
            else:
                lo = hi = (m//j)*colored if j else 0
            if not lo<=flags<=hi:
                raise ValueError("Ideal mixed-neighbor multiplicity failed on "+str(word))
            cases += 1
    # Cross-check every pair classification in aggregate against the
    # source's coarse and literal totals, including fine/coarse deltas
    # on the frozen short affine factors.
    from . import data
    literal = data.literal_module()
    deltas = local._ideal_differences()
    for key in mixed._types(True):
        kind,rank = key
        counts = _native_counts(*key)
        regular,extra,unpaid = map(sum,zip(*counts,strict=True))
        increase,decrease = deltas[key]
        if any(sum(row)!=rank for row in counts) or regular+extra!=2*coarse.paid_pairs(kind,rank,True):
            raise ValueError("Each simplex direction must have rank(T) incident faces with known colors")
        if rank+1<=17 and regular!=2*(literal.affine_sum(kind,rank+1)+increase-decrease):
            raise ValueError("Small affine regular colors disagree with the archived pair table")
        if rank+1>17 and regular!=2*literal.affine_sum(kind,rank+1):
            raise ValueError("Long affine regular colors disagree with the literal source")
    low,_ = _edge_bounds()
    if not all(low[1].get(transport._name(True,("D",16),i))==3 for i in (0,7)):
        raise ValueError("The opposite fork ends of D tilde 16 must supply three coarse-only flags per leaf or center")
    return dict(cyclic_markings_checked=cases,affine_types_checked=len(mixed._types(True)),
                all_native_affine_deletion_profiles_checked=True,three_colors_checked=True)
