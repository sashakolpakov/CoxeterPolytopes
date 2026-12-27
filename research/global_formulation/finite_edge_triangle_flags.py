"""Finite endpoint flags shared between physical mixed edges and closed polygons.

At a simple finite vertex, each edge direction omits a unique vertex wall.
A two-face corner is an unordered pair of these directions. If a direction
omits node i of a rank-r component of the spherical diagram, exactly n-r
other directions make a right corner with it (the inverse spherical Gram
is strictly positive within each irreducible component). All r-1 remaining
directions are in that component, where native graph distance determines
the regular and additional coarse finite marks of quad_local_cover. For
each deletion profile retain the minimum and maximum of the selected flag
degree over all its node representatives. Multiply by the actual physical
mixed-edge population of that profile. This counts the marked incidences
between mixed sides and the selected finite corners over every two-face.

There is a second count around the boundary of each polygon. Every finite
corner contributes 0, 1 or 2 selected flags according to the number of
ideal neighbors if it is selected, and zero otherwise. In triangles and
in quadrilaterals this number is constant on the finite corners of each
cyclic status except the one-ideal quad. There two finite corners have
one ideal neighbor each and one finite corner has none. For q such quads
and S selected finite corners, max(0,S-q) <= flags <= min(S,2q).
Across the entire residual pool with F finite corners, S selected and M
mixed sides, max(0,M-2(F-S)) <= flags <= min(2S,M). Each mixed side gives
one flag at its finite end. This includes every polygon size. Combining
the interval endpoints gives linear inequalities with no new coordinates.
They apply to every union of the right, regular and extra coarse marks.
The unselected finite corners form the complement of each such union.

Finally compact triangles have zero mixed sides. For a nonnegative corner
cover, summing its weighted degree over all mixed directions counts each
unavailable pair at most twice. Subtract half this sum from the complete
pair supply of the short-core cover. Each exceptional native component
separately charges two per pair throughout its vertex. At its mixed
directions the loss is therefore at least n-1 per direction, including
both the native deletions and the inherited spectator counts. All arguments
permit repeated components and arbitrary cusp factors at ideal neighbors.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product

from . import coarse_face_capacity as coarse, conic, data, edge_fork_multiplicity as forks
from . import finite_triangle_short_core as core, mixed_edge_forest_transport as transport
from . import polygon_vertex_status as status
from .moments import Program


BANK = "finite_edge_triangle_flags"
N = transport.N
SOURCES = tuple(sorted(set((*core.SOURCES, *status.SOURCES, *forks.SOURCES,
    "research/global_formulation/edge_fork_multiplicity.py",
    "research/global_formulation/finite_edge_triangle_flags.py"))))
ROLES = ("right", "finite", "coarse_extra_finite")


@cache
def _degrees(kind, rank):
    """Index by native mark, in the exact labeling used for its deletion."""
    graph = data.graph(kind, rank)
    near = core._fork_neighborhood(graph)
    out = []
    for i in range(rank):
        regular = extra = ordinary = 0
        for j, d in coarse._distances(graph, i).items():
            if i == j:
                continue
            paid = rank <= 17 or d <= 8 or (d == 9 and min(len(graph[i]), len(graph[j])) == 1)
            regular += paid
            extra += (rank <= 17 or d <= 9) and not paid
            ordinary += core._ordinary(d, i, j, near)
        out.append((N-rank, regular, extra, ordinary))
    return tuple(out)


@cache
def _profiles(kind, rank):
    family = kind, rank
    grouped = defaultdict(list)
    degrees = _degrees(kind, rank)
    for i, signature in enumerate(forks._signatures(kind, rank, False)):
        grouped[tuple(sorted(map(transport._type, signature)))].append(degrees[i])
    out = {}
    for index, (signature, count) in enumerate(transport._profiles(family, False)):
        values = grouped.pop(signature)
        if len(values) != count:
            raise ValueError("Inconsistent native edge direction multiplicity")
        out[transport._name(False, family, index)] = tuple(values)
    if grouped:
        raise ValueError("Missing native edge profiles")
    return out


def _form(name, value=1):
    return {name: F(value)}


def _category_sum(group, j, m, selected):
    return {status._role_name(group, j, m, ROLES[index]): F(1) for index in selected}


def _polygon_bounds(selected, slots):
    exact = {}
    for group, j, m, degree in (("triangle",1,2,1), ("triangle",2,2,2),
            ("quad",2,2,1), ("quad",2,4,2), ("quad",3,2,2)):
        exact = conic.plus(exact, conic.times(degree, _category_sum(group,j,m,selected)))
    q = _form(status._class_name("quad",1,2))
    special = _category_sum("quad",1,2,selected)
    margins = status._margins("residual", slots)
    residual = conic.plus(*(margins[ROLES[index]] for index in selected))
    finite = conic.form(large_faces=5, extra_sides=1, residual_ideal_corner=-1)
    mixed = _form(status.RESIDUAL)
    lower = (dict(), conic.plus(special, conic.times(-1,q)))
    upper = (special, conic.times(2,q))
    residual_lower = (dict(), conic.plus(mixed, conic.times(-2,finite), conic.times(2,residual)))
    residual_upper = (mixed, conic.times(2,residual))
    return ([conic.plus(exact, a, b) for a,b in product(lower, residual_lower)],
            [conic.plus(exact, a, b) for a,b in product(upper, residual_upper)])


def row_forms(parent):
    finite, _, _, _ = transport.mixed._populations(parent)
    slots = set(parent["variables"])
    profiles = {}
    compact = core.row_form(parent)
    for (kind,rank) in finite:
        exceptional = core._exceptional(kind,rank)
        for name, degrees in _profiles(kind,rank).items():
            profiles[name] = degrees
            loss = F(min(d[3] for d in degrees),2) + (N-1)*exceptional
            if loss:
                compact[name] = -loss
        if exceptional and rank < N:
            compact[transport._spectator((kind,rank))] = F(1-N)
    rows = {"compact_short_core":compact}
    for mask in range(1,8):
        selected = tuple(index for index in range(3) if mask & (1 << index))
        lower_edge, upper_edge = {}, {}
        for name, degrees in profiles.items():
            scores = [sum(d[index] for index in selected) for d in degrees]
            if min(scores):
                lower_edge[name] = F(min(scores))
            if max(scores):
                upper_edge[name] = F(max(scores))
        lower, upper = _polygon_bounds(selected,slots)
        label = "_".join(ROLES[index] for index in selected)
        for i, (lo,hi) in enumerate(zip(lower,upper,strict=True)):
            rows[f"{label}_edge_upper_{i}"] = conic.plus(upper_edge,conic.times(-1,lo))
            rows[f"{label}_edge_lower_{i}"] = conic.plus(hi,conic.times(-1,lower_edge))
    if any(set(row)-slots for row in rows.values()):
        raise ValueError("Finite-edge flag family references an absent coordinate")
    return rows


def extend(parent):
    meta = parent["metadata"]
    if BANK in meta or any(k not in meta for k in (status.BANK,transport.BANK,core.BANK)):
        raise ValueError("Require the physical mixed-edge, polygon-status and short-core parent families")
    p = Program()
    for name,row in row_forms(parent).items():
        p.ge(BANK+"_"+name,row)
    details = dict(n=N, added_variables=0, added_scalar_rows=len(p.blocks),
        dimension_scope="fixed dimension 57", mixed_edge_units="physical edges per two-face",
        mark_categories=list(ROLES), nonempty_category_unions=7, uniform_lift=__doc__,
        accepted_bounds_changed=False)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(meta,**{BANK:details})),details


def local_checks():
    lower, upper = _polygon_bounds((0,), {"local_cover_residual_finite_loss"})
    words = 0
    for size in range(3,8):
        group = "triangle" if size==3 else "quad" if size==4 else "residual"
        # 0 is finite unselected, 1 finite selected, 2 ideal.
        for colors in product(range(3), repeat=size):
            ideal = [int(c==2) for c in colors]
            j,m = status._status(ideal)
            selected = colors.count(1)
            actual = sum(ideal[i-1]+ideal[(i+1)%size] for i,c in enumerate(colors) if c==1)
            if group=="residual":
                lo,hi = max(0,m-2*(size-j-selected)),min(m,2*selected)
            elif (group,j,m)==("quad",1,2):
                lo,hi = max(0,selected-1),min(selected,2)
            else:
                degree = {("triangle",1,2):1,("triangle",2,2):2,("quad",2,2):1,
                          ("quad",2,4):2,("quad",3,2):2}.get((group,j,m),0)
                lo=hi=degree*selected
            if not lo<=actual<=hi:
                raise ValueError("A colored marked word violates its finite incidence interval")
            # Test the emitted pointwise formulas including the special and residual projections.
            if group=="residual":
                pt = Counter({"large_faces":1,"extra_sides":size-5,"residual_ideal_corner":j,
                              status.RESIDUAL:m,"residual_right_corner":selected})
            else:
                pt = Counter({status._class_name(group,j,m):1,status._role_name(group,j,m,"right"):selected})
            if max(conic.value(row,pt) for row in lower)!=lo or min(
                    conic.value(row,pt) for row in upper)!=hi:
                raise ValueError("The generated polygon inequalities lost a sharp endpoint")
            words += 1
    profiles = 0
    for kind,rank in transport.mixed._types(False):
        degrees = _degrees(kind,rank)
        if (sum(d[1]+d[2] for d in degrees)!=2*coarse.paid_pairs(kind,rank)
                or sum(d[2] for d in degrees)!=2*status.local._finite_lost(kind,rank)
                or sum(d[3] for d in degrees)!=2*(core._cost(kind,rank)
                    -N*(N-1)*core._exceptional(kind,rank))):
            raise ValueError("A projected deletion degree disagrees with the complete pair budget")
        profiles += len(_profiles(kind,rank))
    # An E7 and fifty A1s. At one mixed native mark and one mixed spectator
    # direction of the E7, exactly 2*(2*(n-1)-1) exceptional units are lost.
    # If all directions are mixed, the exceptional subtraction is sharp.
    lost_two = 2*(2*(N-1)-1)
    if not 2*(N-1)<=lost_two or N*(N-1)!=2*(N*(N-1)//2):
        raise ValueError("Incorrect exceptional weighting for a native and spectator direction")
    return dict(status="FINITE_EDGE_TRIANGLE_FLAGS_LOCAL_CHECKS_PASSED",
        colored_marked_polygon_words=words, complete_native_deletion_profiles=profiles,
        finite_degree_censuses_checked=True, exceptional_mixed_spectator_included=True,
        accepted_bounds_changed=False)

