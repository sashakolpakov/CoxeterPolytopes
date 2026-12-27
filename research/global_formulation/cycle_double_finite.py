"""Three ordinary payments and finite angles on long-cycle triangles.

Use norm-two roots. Let a,b mark the ideal cycle corner and x be the
opposite sidewall. On a single-ideal triangle without a right angle, x
has precisely one contact on each of the paths T-a,T-b: two would give
a cycle in a finite forest, and none makes the corresponding projected
angle right (the retained mark belongs to that isolated component).
Thus its cycle contacts are either {a,b} or a single node j distinct from
the marks. In the former case both finite marks are direct. In the latter,
the deleted-path inverse tests place j within two cyclic steps of both a
and b. For nonadjacent a,b on a cycle of order at least ten, j must lie
between them on their short arc. Therefore the finite marking x,b in
(T-a)+x and its counterpart x,a have diagram distances at most three.
Every such pair has unit ordinary weight and no contextual atom. The
ideal mark also pays one. These conclusions allow arbitrary spectators
and finite forests, including r=n-1.

Suppose both finite endpoints are connected and the cycle has a nonempty
complement. Each such vertex has diagram A_n,B_n or D_n. Besides touching
the long path, x joins the spectator diagram. An interior contact in the
long path would give a fork with two arms of length at least two: the
arm through x and at least one of the two path arms. No A,B,D diagram
admits such a fork. Thus each path contact is terminal. In case {a,b}
the marks are adjacent and both finite markings are direct. In case {j}
their separation is two, j is their common midpoint, and both finite
markings have distance two. Either case gives three ordinary payments.

Put s=n-1-r. The square projection cost from the spectator whites is at
least s/(s+1). Indeed a connected complement is A_s,B_s or D_s. For
norm-two A_s its inverse diagonal is i(s+1-i)/(s+1), i=1,...,s. For
B_s the inverse diagonal along the ordinary chain is i, and at the
double-bond end it is s/2. For D_s its chain diagonal is i and the
terminal fork diagonals are s/4. Every complement has a contact of x of
magnitude at least one and its inverse has nonnegative entries. The only
split complement has two A1 components, costing at least one together.
For separation one the cycle whites do not contact x, the projected
cycle norm squared is 1+1/r and the angle numerator has magnitude >=1.
For separation two the isolated white midpoint costs >=1/2, contributes
at least 1/2 to either angle numerator, and the cycle norm squared is
1/2+1/(r-1). Therefore each of these two actual finite squared cosines
has the lower bound given by _cosines. This eliminates all spectator
wall labels and also works for the two-singleton complement.

The actual lift splits single-ideal triangles by absence of a right
corner and nonadjacency of the cycle marks, then records the two
both-connected classes. For remaining singles choose one disconnected
finite neighbor. For a two-ideal triangle the finite marked component is
D_(r+1), hence its finite vertex is disconnected when r<n-1. Each
chosen finite endpoint/path and other tagged mark determine just one
triangle, so no flag is charged twice. A tagged disconnected endpoint
allows at most two direct marks and at most 4/2/4 total for a simple,
double or outside contact respectively, by the parent's Schur windows.
At a connected endpoint each of the two both-connected classes has at
most one mark per tag. Each counted triangle in those classes consumes
two such tags. At its ideal end each distance class uses at most one
pair per eligible link vertex, with the companion population from the
full shared edge. A triangle carries only one cycle rank: rank propagates
to the second ideal corner if present. Thus the global one-extra-payment
row, cosine budget and finite corner supplies count their incidences with
the stated multiplicities. All 26 parent feature potentials remain free.
"""
from fractions import Fraction as F

from . import conic, cycle_edge_companions as companions, cycle_finite_endpoints as ends
from . import data, product_cycle_triangles as triangles, shared_mixed_edges
from .moments import Program


N = ends.N
BANK = "cycle_double_finite"
SOURCES = (*companions.SOURCES, "research/global_formulation/cycle_edge_companions.py",
           "research/global_formulation/product_cycle_triangles.md",
           "research/global_formulation/projected_master.py")


def _cosines(r):
    s = N-1-r
    return F(r*(s+1),(r+1)*(s+2)), F((r-1)*(s+1),(r+1)*(s+3))


def extend(parent):
    meta = parent["metadata"]
    if triangles.BANK not in meta["moment_coordinates"] or BANK in meta["moment_coordinates"]:
        raise ValueError("Expected the cycle-triangle occupancies without the double-finite split")
    finite, _, _, _ = shared_mixed_edges._populations(parent)
    full = {finite[k,N] for k in ("A","B","D")}
    conditional = companions._companion_forms(parent)
    endpoint = ends.row_forms(parent)
    p, names = Program(), []
    extra, direct_finite, near_nondirect, angular = [], [], [], []
    t2 = F(1,N*N)
    def pool(name):
        names.append(name)
        value = conic.form(**{name:1})
        p.ge(name+"_nonnegative",value)
        return value
    for r in ends.RANKS:
        prefix = f"long_cycle_{r}_"
        def get(key):
            return conic.form(**{prefix+key:1})
        acute, right = get("one_ideal_no_right"), get("one_ideal_one_right")
        adjacent, twin = get("one_ideal_direct_mark"), get("two_ideal")
        far_acute = pool(prefix+"single_nonright_nondirect")
        direct_acute = triangles.difference(acute,far_acute)
        direct_right = triangles.difference(adjacent,direct_acute)
        p.ge(prefix+"direct_nonright_nonnegative",direct_acute)
        p.ge(prefix+"direct_right_nonnegative",direct_right)
        p.ge(prefix+"nondirect_right_nonnegative",triangles.difference(right,direct_right))
        extra.extend((far_acute,twin))
        near_nondirect.append(twin)
        angular.append(conic.times(F((r-1)**2,(r+1)**2)-t2,twin))
        if r == N-1:
            continue
        one = pool(prefix+"both_connected_direct")
        two = pool(prefix+"both_connected_midpoint")
        p.ge(prefix+"both_direct_actual_class",triangles.difference(direct_acute,one))
        p.ge(prefix+"both_midpoint_actual_class",triangles.difference(far_acute,two))
        inside3, inside4, outside = ({v:c for v,c in endpoint[r][key].items() if v not in full}
                                      for key in ("inside3","inside4","outside"))
        other_tags = conic.plus(inside3,inside4,outside)
        all_tags = conic.plus(endpoint[r]["inside"],endpoint[r]["outside"])
        full_tags = triangles.difference(all_tags,other_tags)
        for d,amount in ((1,one),(2,two)):
            p.ge(prefix+f"both_d{d}_complete_companion",triangles.difference(conditional[r],amount))
            p.ge(prefix+f"both_d{d}_connected_endpoints",
                 triangles.difference(full_tags,conic.times(2,amount)))
        twins = conic.times(2,twin)
        # The chosen side is a mixed edge with a unique original ideal end.
        p.ge(prefix+"disconnected_direct_marks",conic.plus(conic.times(2,other_tags),one,
             conic.times(-1,conic.plus(adjacent,twins))))
        p.ge(prefix+"disconnected_all_marks",conic.plus(conic.times(4,inside3),
             conic.times(2,inside4),conic.times(4,outside),one,two,
             conic.times(-1,conic.plus(acute,right,twins))))
        extra.append(one)
        direct_finite.append(conic.times(2,one))
        near_nondirect.append(conic.times(2,two))
        c1,c2 = _cosines(r)
        angular.extend((conic.times(2*(c1-F(1,4)),one),conic.times(2*(c2-t2),two)))
    p.ge("long_cycle_three_ordinary_payments",triangles.difference(
        conic.form(triangle_atom1=1,triangle_atom2=1,triangles=-2),conic.plus(*extra)))
    p.ge("long_cycle_double_finite_direct_supply",triangles.difference(
        conic.form(triangle_finite_direct=1),conic.plus(*direct_finite)))
    p.ge("long_cycle_finite_paid_nondirect_supply",triangles.difference(
        conic.form(triangle_atom1=1,triangle_finite_direct=-1),conic.plus(*near_nondirect)))
    angle_budget = conic.form(triangle_angle_square=1,triangle_ideal_corner=t2-1,
        triangles=-3*t2,triangle_right_corner=t2,triangle_finite_direct=t2-F(1,4))
    p.ge("long_cycle_double_finite_cosine_supply",triangles.difference(angle_budget,conic.plus(*angular)))
    details = dict(dimension=N, all_long_cycle_ranks=list(ends.RANKS),
                   all_spectator_products=True, new_counts=len(names), new_scalar_rows=len(p.blocks),
                   proof="research/global_formulation/cycle_double_finite.py")
    updated = dict(meta, moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
                   measure_mass_scales={**meta["measure_mass_scales"],BANK:1},cycle_double_finite=details)
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       parent["equations"],updated),details


def local_checks():
    literal = data.literal_module()
    cycles = payments = 0
    for r in ends.RANKS:
        m = r+1
        def dist(i,j):
            return min((i-j)%m,(j-i)%m)
        for b in range(1,m):
            for j in range(1,m):
                if j == b or dist(j,0)>2 or dist(j,b)>2 or dist(0,b)<2:
                    continue
                # Distances in T-0 (ordered 1,...,m-1) and T-b.
                if abs(j-b)>2 or abs((j-b)%m-(-b)%m)>2 or literal.affine_weight("A",m,0,b)!=1:
                    raise ValueError("An acute nondirect cycle corner missed the short-arc payment")
                cycles += 1
        if r < N-1:
            s = N-1-r
            for d,expected in enumerate(_cosines(r),start=1):
                i,j = s+1,s+1+d  # one-based nodes along the full A_n chain
                actual = F(i*(N+1-j), j*(N+1-i))
                if expected!=actual:
                    raise ValueError("Rank-dependent cosine disagrees with the full A_n inverse")
    for kind,r in shared_mixed_edges._types(False):
        if r<10 or kind not in ("A","B","D"):
            continue
        graph = data.graph(kind,r)
        for x in range(r):
            reached = {x}
            for _ in range(3):
                reached |= {j for i in reached for j in graph[i]}
            for j in reached-{x}:
                if literal.finite_same_weight((kind,r),x,j)!=1:
                    raise ValueError("A finite marking within distance three has nonunit ordinary weight")
                payments += 1
    if min(data.SAME_DISTANCE)<=3:
        raise ValueError("A contextual mark overlaps the paid short pairs")
    return dict(eligible_midpoint_profiles=cycles, short_spherical_marks_audited=payments,
                full_path_cosines_checked=2*len(companions.RANKS), ranks=len(ends.RANKS))
