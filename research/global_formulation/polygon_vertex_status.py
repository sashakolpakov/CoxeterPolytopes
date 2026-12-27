"""Color each actual polygon vertex finite or ideal; count its mixed sides.

Up to cyclic relabeling and reflection a triangle has one status for each
ideal count 0..3. A quadrilateral has six: zero, one, two adjacent, two
opposite, three, or four ideal vertices. Each mixed edge belongs to n-1
two-faces because its open-edge link is a spherical simplex of dimension
n-2. Equivalently the n-1 walls containing the edge give the n-1 choices
for omitting one to get a two-face. Thus the sum of the mixed sides over
ALL polygons equals (n-1) times the physical mixed-edge population.
Transport.MASS and all face counts already use counts per two-face.

In the remaining polygons, each mixed side uses one ideal and one finite
endpoint, and each corner is on two sides. A polygon of length 5+e has
at most 4+2e changes: for e=0 use cyclic evenness, and for e>=1 use all
5+e sides. This covers all longer faces, including arbitrary all-finite
and all-ideal ones. No polygon-size cutoff is imposed.

On each triangle and quadrilateral status count the actual regular finite
and ideal weights of the dimension-at-most-80 finite-eight/ideal-five
theorem, its finite half-coupons, right corners, and the extra unit mass
of each color under the coarse rule. Finite regular and coarse payments
are on nonright finite corners; half-coupons are on right finite corners.
The two coarse indicators pointwise dominate their regular indicators,
including the ideal regular table at low orders. Sum each class back to
the corresponding parent face-group margin. The local theorem requires
two regular units on each triangle and one unit including coupons on
each quadrilateral. Both regular indicators are binary in this rule.
With at most one finite vertex, coupons alone give at most one half, so
one regular unit is necessary on each such quadrilateral. All states
also obey the coarse unit bounds. These are lifts from actual corner
payments, independently of the 26 free manuscript potentials.

The parent's long-cycle quadrilateral lemma requires two or more finite
vertices whenever there is a corner in either restricted mode. Such an
ideal corner must be in the one- or two-ideal status classes, with one or
two available ideal slots respectively. Its paid and unpaid contributions
sum to its single incidence. All spectator cusp factors remain arbitrary.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from . import coarse_face_capacity as coarse, conic, mixed_edge_forest_transport as transport
from . import product_cycle_quadrilaterals as cycle, quad_local_cover as local
from .moments import Program


N=57
BANK="polygon_vertex_status"
RESIDUAL="residual_polygon_mixed_sides"
QUADS=((0,0),(1,2),(2,2),(2,4),(3,2),(4,0))
TRIS=((0,0),(1,2),(2,2),(3,0))
ROLES=("right","finite","ideal","coupon","coarse_extra_finite","coarse_extra_ideal")
SOURCES=(*local.SOURCES,*cycle.SOURCES,"research/global_formulation/polygon_vertex_status.py",
         "research/global_formulation/quad_local_cover.py",
         "research/global_formulation/product_cycle_quadrilaterals.py",
         "research/global_formulation/mixed_edge_forest_transport.py")


def _single(name,c=1):
    return {name:F(c)}


def _term(name,amount,slots):
    return _single(name,amount) if name in slots else {}


def _class_name(group,j,mixed):
    if group=="triangle":
        return f"triangles_with_{j}_ideals"
    return f"quad_{j}_ideal_{mixed}_mixed_sides"


def _role_name(group,j,mixed,role):
    return f"polygon_status_{group}_{j}_{mixed}_{role}"


def _margins(group,slots):
    coarse_finite=_single("coarse_paid_"+group+"_finite")
    coarse_ideal=_single("coarse_paid_"+group+"_ideal")
    finite=conic.plus(coarse_finite,_term("local_cover_"+group+"_finite_loss",-1,slots))
    ideal=conic.plus(_single(group+"_atom2"),_term("local_cover_"+group+"_ideal_increase",1,slots),
                     _term("local_cover_"+group+"_ideal_decrease",-1,slots))
    return dict(right=_single(group+"_right_corner"),finite=finite,ideal=ideal,
                coupon=_term("local_cover_"+group+"_coupon",1,slots),
                coarse_extra_finite=conic.plus(coarse_finite,conic.times(-1,finite)),
                coarse_extra_ideal=conic.plus(coarse_ideal,conic.times(-1,ideal)))


def _group(p,add,group,slots):
    sides,classes=(3,TRIS) if group=="triangle" else (4,QUADS)
    pools={role:[] for role in ROLES}
    faces,ideals,changes=[],[],[]
    for j,m in classes:
        prefix=_class_name(group,j,m)
        count=_single(prefix) if group=="triangle" else add(prefix)
        faces.append(count)
        ideals.append(conic.times(j,count))
        changes.append(conic.times(m,count))
        f=sides-j
        roles={}
        for role in ROLES:
            present=(j>0 if role in ("ideal","coarse_extra_ideal") else f>0)
            roles[role]=add(_role_name(group,j,m,role)) if present else {}
            pools[role].append(roles[role])
        right=roles["right"]
        regular=conic.plus(roles["finite"],roles["ideal"])
        if f:
            p.ge(prefix+"_right_capacity",conic.plus(conic.times(min(f,1 if sides==3 else 3),count),
                                                     conic.times(-1,right)))
            p.ge(prefix+"_finite_occupation",conic.plus(conic.times(f,count),conic.times(-1,right),
                    conic.times(-1,roles["finite"]),conic.times(-1,roles["coarse_extra_finite"])))
            p.ge(prefix+"_coupon_half_at_right",conic.plus(right,conic.times(-2,roles["coupon"])))
        if j:
            p.ge(prefix+"_ideal_occupation",conic.plus(conic.times(j,count),conic.times(-1,roles["ideal"]),
                                                      conic.times(-1,roles["coarse_extra_ideal"])))
        if sides==3:
            p.ge(prefix+"_regular_payment",conic.plus(regular,conic.times(-2,count)))
        else:
            p.ge(prefix+"_local_coupon_payment",conic.plus(regular,roles["coupon"],conic.times(-1,count)))
            if f<=1:
                p.ge(prefix+"_regular_unit_required",conic.plus(regular,conic.times(-1,count)))
            p.ge(prefix+"_coarse_unit_required",conic.plus(regular,roles["coarse_extra_finite"],
                                            roles["coarse_extra_ideal"],conic.times(-1,count)))
    if group=="quad":
        p.eq("polygon_status_all_quads",conic.plus(*faces,_single("quadrilaterals",-1)))
        p.eq("polygon_status_all_quad_ideals",conic.plus(*ideals,_single("quad_ideal_corner",-1)))
    for role,total in _margins(group,slots).items():
        p.eq(f"polygon_status_{group}_{role}_marginal",conic.plus(*pools[role],conic.times(-1,total)))
    return conic.plus(*changes)


def extend(parent):
    meta=parent["metadata"]
    registry=meta["moment_coordinates"]
    if ((meta["threshold"],meta["upper_dimension"])!=(N,N) or BANK in registry
            or local.BANK not in registry or transport.BANK not in registry or cycle.BANK not in registry):
        raise ValueError("Expected the dimension-57 local covers, long-cycle quads and physical mixed edges")
    slots=set(parent["variables"])
    p,names=Program(),[]
    def add(name):
        if name in slots:
            raise ValueError("Polygon status coordinate already exists")
        names.append(name)
        row=_single(name)
        p.ge(name+"_nonnegative",row)
        return row
    changes=[_group(p,add,g,slots) for g in ("triangle","quad")]
    residual=add(RESIDUAL)
    p.ge("residual_mixed_at_ideal",conic.plus(_single("residual_ideal_corner",2),conic.times(-1,residual)))
    p.ge("residual_mixed_at_finite",conic.plus(conic.form(large_faces=10,extra_sides=2,
                                       residual_ideal_corner=-2),conic.times(-1,residual)))
    p.ge("residual_mixed_pentagon_parity",conic.plus(conic.form(large_faces=4,extra_sides=2),
                                                    conic.times(-1,residual)))
    p.eq("all_polygon_mixed_edges",conic.plus(*changes,residual,_single(transport.MASS,-(N-1))))
    restricted=_single(_class_name("quad",1,2))
    for m in (2,4):
        restricted.update(_single(_class_name("quad",2,m),2))
    for r in cycle.ends.RANKS:
        for mode in ("restricted_paid","restricted_unpaid"):
            restricted[f"long_cycle_{r}_quad_{mode}"]=F(-1)
    p.ge("restricted_cycle_quads_use_mixed_status",restricted)
    details=dict(n=N,triangular_statuses=[list(c) for c in TRIS],quadrilateral_statuses=[list(c) for c in QUADS],
                 mixed_side_multiplicity=N-1,residual_scope="every polygon of size at least five",
                 added_variables=len(names),added_equalities=len(p.equations),added_scalar_rows=len(p.blocks))
    newmeta=dict(meta,moment_coordinates={**registry,BANK:[[[v],v] for v in names]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        polygon_vertex_status=details)
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],newmeta),details


def _status(colors):
    return sum(colors),sum(c!=colors[(i+1)%len(colors)] for i,c in enumerate(colors))


def local_checks():
    parent_slots={transport.MASS,"large_faces","extra_sides","residual_ideal_corner","quadrilaterals",
                  *(_class_name("triangle",j,m) for j,m in TRIS)}
    for group in ("triangle","quad"):
        parent_slots.update((group+"_right_corner",group+"_ideal_corner",group+"_atom2",
                            "coarse_paid_"+group+"_finite","coarse_paid_"+group+"_ideal"))
        parent_slots.update(f"local_cover_{group}_{role}" for role in
                            ("finite_loss","ideal_increase","ideal_decrease","coupon"))
    parent_slots.update(f"long_cycle_{r}_quad_{role}" for r in cycle.ends.RANKS
                        for role in ("restricted_paid","restricted_unpaid"))
    meta=dict(threshold=N,upper_dimension=N,moment_coordinates={b:[] for b in (local.BANK,transport.BANK,cycle.BANK)},
              measure_mass_scales={},equality_labels=[],equality_positive_divisors=[])
    child,details=extend(conic.model(sorted(parent_slots),[],(),meta))
    point=Counter()
    unit=F(1,7)
    all_mixed=0
    for sides,group,classes in ((3,"triangle",TRIS),(4,"quad",QUADS)):
        words=list(product(range(2),repeat=sides))
        census=Counter(_status(word) for word in words)
        if set(census)!=set(classes) or (sides==4 and (census[2,2],census[2,4])!=(4,2)):
            raise ValueError("The cyclic color census lost a class or confused the two-ideal quadrilaterals")
        pools=Counter()
        for word in words:
            j,m=_status(word)
            f=sides-j
            point[_class_name(group,j,m)]+=unit
            if sides==4:
                point["quadrilaterals"]+=unit
            point[group+"_ideal_corner"]+=unit*j
            all_mixed+=m
            right=min(f,1 if sides==3 else 2)
            roles=dict(right=right,finite=f-right,ideal=min(j,2),coupon=F(right,2),
                       coarse_extra_finite=0,coarse_extra_ideal=j-min(j,2))
            if sides==4 and not j:
                # The quad is covered by two right half-coupons, and the
                # coarse scheme charges a different, acute finite corner.
                roles.update(finite=0,coarse_extra_finite=1)
            for role,c in roles.items():
                point[_role_name(group,j,m,role)]+=unit*c
                pools[role]+=unit*c
        point[group+"_right_corner"]=pools["right"]
        point["coarse_paid_"+group+"_finite"]=pools["finite"]+pools["coarse_extra_finite"]
        point["coarse_paid_"+group+"_ideal"]=pools["ideal"]+pools["coarse_extra_ideal"]
        point["local_cover_"+group+"_finite_loss"]=pools["coarse_extra_finite"]
        point["local_cover_"+group+"_coupon"]=pools["coupon"]
        point["local_cover_"+group+"_ideal_increase"]=unit
        point["local_cover_"+group+"_ideal_decrease"]=2*unit
        point[group+"_atom2"]=pools["ideal"]+unit
    for word in ((1,0,1,0,0),(1,0,1,0,1,0)):
        j,m=_status(word)
        point["large_faces"]+=unit
        point["extra_sides"]+=unit*(len(word)-5)
        point["residual_ideal_corner"]+=unit*j
        point[RESIDUAL]+=unit*m
        all_mixed+=m
    point[transport.MASS]=unit*all_mixed/(N-1)
    point["long_cycle_56_quad_restricted_paid"]=unit
    if any(conic.value(row,point) for row in child["equations"]):
        raise ValueError("Mixed edges, coupon/regular payments or coarse margins are not conserved")
    for block in child["blocks"]:
        if conic.value(block["entries"][0][0],point)<0:
            raise ValueError("Colored polygon fixture violates "+block["name"])
    labels=child["metadata"]["equality_labels"]
    point[_class_name("quad",2,2)]+=unit
    point[_class_name("quad",2,4)]-=unit
    violated={name for name,row in zip(labels,child["equations"],strict=True) if conic.value(row,point)}
    if violated!={"all_polygon_mixed_edges"}:
        raise ValueError("Swapping adjacent and alternating status must affect only the mixed side balance")
    row=child["equations"][labels.index("all_polygon_mixed_edges")]
    if conic.value(row,point)/(-row[transport.MASS]/(N-1))!=-2*unit:
        raise ValueError("The two cyclic patterns must differ by exactly two physical side flags")
    return dict(binary_triangles_checked=8,binary_quadrilaterals_checked=16,
                cyclic_two_ideal_quad_multiplicities=[4,2],longer_polygon_sizes_checked=[5,6],
                all_parent_payment_margins_checked=True,per_physical_edge_multiplicity=N-1,
                adjacent_alternating_swap_separated_in_original_units=True,
                arithmetic_fixture_not_a_polytope=True,added_status_counts=6)
