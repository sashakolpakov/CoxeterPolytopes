"""All-ideal polygon tests for a long varying affine cycle and arbitrary spectators.

Write m=r+1>=10 and let d be the shorter separation of the marked nodes.
At an adjacent ideal vertex the same large A_r edge path forces its own
cycle completion. Each new sidewall has the missing node's contacts to
all face-supporting whites; this includes orthogonality to spectator
whites. On a chain of ideal vertices the order m and cyclic separation d
are preserved. The columns of consecutive sidewalls on the common white
diagram are periodic with period two. At a cycle cusp the two columns are
distinct: two different cycle nodes have different neighbor sets after
both nodes are removed. Hence an all-ideal polygon with such a corner
has EVEN length. The distinction holds also for adjacent marks.

Project off the positive-definite white Gram in norm-two coordinates.
All side normals of an all-ideal polygon in this family have squared
norm L=1/d+1/(m-d). Equal white columns for sidewalls i and i+2 and
nonpositive native products give normalized product h_(i,i+2)<=1-2/L.
Use the planar hyperbolic disk model with its ideal boundary circle.
For successive ideal vertices A,B,C,D and sides AB,CD, the outward unit
normals have inner product 1-2t with t=|AC||BD|/(|AB||CD|), where the
lengths are Euclidean chords. Indeed, the absolute cross ratio is
Möbius invariant. In the upper half-plane let a<b<c<d be the images.
Using the centers and radii of their two geodesic semicircles gives
h=[(b-a)^2+(d-c)^2-(c+d-b-a)^2]/[2(b-a)(d-c)], which is 1-2t.
Choose BC to be a shortest boundary chord of the polygon. Both strict
triangle inequalities then give |AC|<2|AB| and |BD|<2|CD|. Thus t<4
at that pair, while the projected Gram requires t>=1/L at every pair.
For L<=1/4 an all-ideal polygon is impossible, including at equality.
Triangles already obey the stronger cycle mark-distance bound.

In the fixed-57 lift, each residual face has k>=5 sides and uses k-5
of the common extra-side count. Count all residual faces with any finite
corner in one population. In a second, disjoint population count all-ideal
residual faces with at least one long varying cycle. Every corner of
every face in that second population has a long varying cycle, L>1/4,
and its face has even k>=6. Other residual faces have no long-cycle
corners. All finite residual corners are in the first population. This
accounts for each face, extra side and corner in its own population.

The retained quadrilateral model already allocates all cycle mass among
triangles, quadrilaterals and residual faces. Only the L<=1/4 part of an
existing paid/unpaid mode may require an extra split. The row multiplying
an entire factor uses the same integrated ideal count/n as the parent.
Every corner satisfying L<=1/4 lies outside triangles (d>=5); the part
left after allocating such quadrilateral corners is the residual part.
No classes of vertex forests are enumerated.
"""
from fractions import Fraction as F
from itertools import combinations

from . import conic, data, product_cycle_quadrilaterals as quad
from . import product_cycle_triangles as triangles, shared_mixed_edges
from .moments import Program

N = quad.N
BANK = "long_cycle_polygon_counts"
SOURCES = (*quad.SOURCES, "research/global_formulation/product_cycle_quadrilaterals.py",
           "research/global_formulation/product_cycle_polygon_signature.py")


def _guarded_census(rank, literal):
    """Degree per cusp factor, split in the parent's existing mode units."""
    m = rank + 1
    counts = dict.fromkeys(quad.MODES, F(0))
    for j in range(1, m):
        d = min(j, m-j)
        if 4*m > d*(m-d):
            continue
        if d < 5:
            raise ValueError("A signature-restricted corner cannot occur on a triangle")
        paid = F(literal.affine_weight("A", m, 0, j))
        counts["restricted_paid"] += paid/2
        counts["restricted_unpaid"] += (1-paid)/2
    return counts


def _face_rows(total_long, guarded, finite_faces, finite_extra, even_faces, even_extra):
    f, e = conic.form(large_faces=1), conic.form(extra_sides=1)
    finite = conic.form(large_faces=5, extra_sides=1, residual_ideal_corner=-1)
    finite_bearing_size = conic.plus(conic.times(5, finite_faces), finite_extra)
    even_size = conic.plus(conic.times(5, even_faces), even_extra)
    finite_bearing_long = triangles.difference(total_long, even_size)
    finite_bearing_ideal = triangles.difference(finite_bearing_size, finite)
    return {
        "residual_disjoint_faces": triangles.difference(f, conic.plus(finite_faces, even_faces)),
        "residual_disjoint_extra_sides": triangles.difference(e, conic.plus(finite_extra, even_extra)),
        "residual_finite_face_lift": triangles.difference(finite, finite_faces),
        "residual_even_face_lift": triangles.difference(even_extra, even_faces),
        "residual_guarded_only_on_finite_faces": triangles.difference(finite_bearing_long, guarded),
        "residual_finite_face_ideal_capacity": triangles.difference(finite_bearing_ideal, finite_bearing_long),
    }


def extend(parent):
    meta = parent["metadata"]
    if (meta.get("threshold"), meta.get("upper_dimension")) != (N,N) or quad.BANK not in meta["moment_coordinates"]:
        raise ValueError("The full dimension-57 quadrilateral split is required")
    if BANK in meta["moment_coordinates"]:
        raise ValueError("The polygon signature family is already present")
    _, ideal, _, scale = shared_mixed_edges._populations(parent)
    literal = data.literal_module()
    program, names = Program(), []
    labels = {b["name"]: b for b in parent["blocks"]}

    def variable(name):
        if name in parent["variables"]:
            raise ValueError("A polygon-split coordinate collides with the parent")
        names.append(name)
        expression = conic.form(**{name: 1})
        program.ge(name+"_nonnegative", expression)
        return expression

    total_long, guarded = {}, {}
    split_count = 0
    for rank in triangles.RANKS:
        prefix = f"long_cycle_{rank}_"
        factor = conic.form(**{ideal["A", rank]: scale/N})
        counts = quad._corner_counts(rank, literal)
        required = _guarded_census(rank, literal)
        for mode, total in counts.items():
            amount = required[mode]
            if not 0 <= amount <= total:
                raise ValueError("The signature census exceeds its parent mode")
            if not total:
                continue
            qname = prefix+"quad_"+mode
            q = conic.form(**{qname: 1})
            # Restore the exact extensive residual affine form; before the
            # parent's positive row scaling its quad coefficient was -1.
            stored = labels[prefix+"residual_"+mode+"_nonnegative"]["entries"][0][0]
            if F(stored.get(qname, 0)) >= 0:
                raise ValueError("The residual mode lacks its quadrilateral allocation")
            residual = conic.times(-F(1)/F(stored[qname]), stored)
            total_long = conic.plus(total_long, residual)
            if not amount:
                continue
            available = conic.times(amount, factor)
            if amount == total:
                guarded_residual = triangles.difference(available, q)
            else:
                guarded_quad = variable(prefix+"quad_signature_"+mode)
                split_count += 1
                program.ge(prefix+"signature_quad_capacity_"+mode,
                           triangles.difference(q, guarded_quad))
                guarded_residual = triangles.difference(available, guarded_quad)
                program.ge(prefix+"signature_residual_nonnegative_"+mode, guarded_residual)
            program.ge(prefix+"signature_residual_mode_capacity_"+mode,
                       triangles.difference(residual, guarded_residual))
            guarded = conic.plus(guarded, guarded_residual)

    face_vars = [variable("polygon_"+name) for name in
                 ("finite_faces", "finite_extra", "all_ideal_even_cycle_faces", "all_ideal_even_cycle_extra")]
    for label, row in _face_rows(total_long, guarded, *face_vars).items():
        program.ge(label, row)
    details = dict(added_variables=len(names), added_scalar_rows=len(program.blocks),
        complete_cycle_ranks=list(triangles.RANKS), partial_weighted_modes_split=split_count,
        general_arity=True, score_threshold="4*m <= d*(m-d)",
        exclusive_residual_populations=["faces containing a finite corner", "all-ideal even long-cycle faces"],
        all_parent_rows_retained=True, proof="research/global_formulation/product_cycle_polygon_signature.py")
    updated = dict(meta, moment_coordinates={**meta["moment_coordinates"], BANK:[[[v],v] for v in names]},
                   measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
                   product_cycle_polygon_signature=details)
    child = conic.model([*parent["variables"], *names], [*parent["blocks"], *program.blocks],
                        parent["equations"], updated)
    return child, details


def _circle_checks():
    def disk(t):
        return ((1-t*t)/(1+t*t), 2*t/(1+t*t))
    def squared(p, q):
        return (p[0]-q[0])**2 + (p[1]-q[1])**2
    cross_checks = 0
    for a,b,c,d in combinations(map(F, (-8,-4,-3,-1,0,1,2,5,9)), 4):
        t = (c-a)*(d-b)/((b-a)*(d-c))
        inner = ((b-a)**2+(d-c)**2-(c+d-b-a)**2)/(2*(b-a)*(d-c))
        A,B,C,D = map(disk, (a,b,c,d))
        if inner != 1-2*t or squared(A,C)*squared(B,D) != t*t*squared(A,B)*squared(C,D):
            raise ValueError("The outward-normal or disk-chord cross-ratio identity failed")
        cross_checks += 1
    examples = [(-3,-1,0,1), (-8,-2,0,1,4), (-13,-5,-1,0,2,3,11), (-7,-4,-3,-2,0,1,2,4)]
    for ex in examples:
        points = [disk(F(t)) for t in ex]
        k = len(points)
        i = min(range(k), key=lambda j:squared(points[j], points[(j+1)%k]))
        A,B,C,D = [points[(i+j)%k] for j in (-1,0,1,2)]
        if not squared(A,C)*squared(B,D) < 16*squared(A,B)*squared(C,D):
            raise ValueError("The shortest-chord strict upper bound failed")
    # The constant four is a limiting bound for consecutive vertices of
    # regular k-gons as k grows: t=4*cos(pi/k)^2, always strictly below 4.
    return cross_checks, len(examples)


def _fixture():
    stub = shared_mixed_edges._fixture()
    names = [*stub["variables"], "quadrilaterals", "large_faces", "extra_sides"]
    for side in ("quad","residual"):
        names.extend([side+"_ideal_direct", side+"_atom2"])
    for r in triangles.RANKS:
        names += [f"long_cycle_{r}_"+suffix for suffix in
                  ("one_ideal_no_right","one_ideal_one_right","one_ideal_direct_mark","two_ideal")]
    meta = dict(stub["metadata"])
    meta["moment_coordinates"] = {**meta["moment_coordinates"],triangles.BANK:[]}
    parent,_ = quad.extend(conic.model(names,[],(),meta))
    return parent


def local_checks():
    cross, shortest = _circle_checks()
    labels, equality = 0, []
    literal = data.literal_module()
    for r in triangles.RANKS:
        m = r+1
        totals, guarded = quad._corner_counts(r,literal), _guarded_census(r,literal)
        if any(not 0 <= guarded[k] <= totals[k] for k in quad.MODES):
            raise ValueError("The signature census does not fit the parent modes")
        if m >= 18 and guarded["restricted_unpaid"] != totals["restricted_unpaid"]:
            raise ValueError("A long unpaid mark escaped the all-ideal polygon obstruction")
        for j in range(1,m):
            d = min(j,m-j)
            if ({1,m-1}-{j}) == ({(j-1)%m,(j+1)%m}-{0}):
                raise ValueError("Two distinct restricted white-contact profiles coincide")
            L=F(1,d)+F(1,m-d)
            if (L<=F(1,4)) != (4*m<=d*(m-d)):
                raise ValueError("The exact cut threshold disagrees with cycle conductance")
            if j==d and L==F(1,4):
                equality.append((m,d))
            labels += 1
    if equality != [(16,8),(18,6),(25,5)]:
        raise ValueError("The inclusive threshold lost an exact equality case")

    parent=_fixture()
    child, details=extend(parent)
    if (child["blocks"][:len(parent["blocks"])] != parent["blocks"]
            or child["variables"][:len(parent["variables"])] != parent["variables"]
            or child["equations"] != parent["equations"]):
        raise ValueError("The polygon signature changed the parent")
    _, ideal, _, scale=shared_mixed_edges._populations(parent)
    if scale != N:
        raise ValueError("Unexpected raw ideal fixture units")
    cases=[(9,"finite5", True), (55,"finite5", True), (9,"ideal6",True),
           (55,"ideal6",False), (9,"ideal5",False)]
    for r, state, expected in cases:
        sums=quad._corner_counts(r,literal)
        length=sum(sums.values(),F(0))
        point=dict.fromkeys(child["variables"],F(0))
        point[ideal["A",r]]=1
        point["residual_ideal_corner"]=length
        point["residual_ideal_direct"]=sums["direct"]
        point["residual_atom2"]=length-sums["restricted_unpaid"]
        if state=="finite5":
            point["large_faces"]=point["polygon_finite_faces"]=length/4
        elif state=="ideal6":
            point["large_faces"]=point["extra_sides"]=length/6
            point["polygon_all_ideal_even_cycle_faces"]=point["polygon_all_ideal_even_cycle_extra"]=length/6
        else:
            point["large_faces"]=length/5
        if any(conic.value(b["entries"][0][0],point)<0 for b in parent["blocks"]):
            raise ValueError("An arithmetic polygon fixture lost its parent lift")
        accepted=all(conic.value(b["entries"][0][0],point)>=0 for b in child["blocks"])
        if accepted != expected:
            raise ValueError(f"Bad residual population units or polygon allowance for {r}/{state}")
    return dict(status="PRODUCT_CYCLE_POLYGON_SIGNATURE_LOCAL_CHECKS_PASSED",
        upper_halfplane_and_disk_cross_ratio_checks=cross, shortest_boundary_chord_fixtures=shortest,
        mark_and_profile_checks=labels, inclusive_one_quarter_cases=equality,
        five_residual_population_unit_checks=True, full_parent_retained=True,
        new_scalar_rows=details["added_scalar_rows"], new_variables=details["added_variables"],
        fixture_scope="face-count arithmetic and native Gram identities")
