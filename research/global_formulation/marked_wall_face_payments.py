"""Distribute each face and its corners over all of its supporting walls.

A fraction h*m_h(W)/55 of a face is assigned to rank h. The fractions sum
to one and use the SAME supporting diagram at every corner, including
repeated components. Per-face payment bounds hold within each class.
The native totals from marked_wall_partners count the same occurrences
from finite vertices and complete cusps. Above 28 a component is unique,
so the old rank-h cells can be reused with the exact fraction h/55.
Physical marked counts lift every hypothetical dimension-57 polytope.
"""
from fractions import Fraction as F
from . import conic, face_rank_regular as regular, marked_wall_partners as partners
from . import polygon_vertex_status as status, shared_white_face_histogram as hist
from . import medium_white_face_histogram as medium
from .moments import Program

WHITE = hist.N-2
BANK = "marked_wall_face_payments"
SOURCES = tuple(sorted(set((*partners.SOURCES,*regular.SOURCES,
    "research/global_formulation/marked_wall_face_payments.py","research/global_formulation/face_rank_regular.py",
    "research/global_formulation/medium_white_face_histogram.py"))))

def _neg(form):
    return conic.times(-1,form)

def _margins(slots):
    target = {k:{k:F(1)} for k in ("triangles","quadrilaterals","large_faces")}
    for g in ("triangle","quad"):
        margin=status._margins(g,slots)
        key=g+"_ideal_corner"
        target[key]={key:F(1)}
        for e in ("finite","ideal"):
            key=f"coarse_paid_{g}_{e}"
            target[key]={key:F(1)}
            target[f"{g}_loss_{e}"]=margin["coarse_extra_"+e]
        if g=="quad":
            target["quad_coupon"]=margin["coupon"]
    return target

def _cells(p,names,h,slots,keys):
    result={}
    for key in keys:
        if h>hist.LOW:
            prefix=regular.BANK if "_loss_" in key or key=="quad_coupon" else hist.BANK
            slot=f"{prefix}_{h}_{key}"
            if prefix==hist.BANK and slot not in slots:
                raise ValueError("Missing original high-rank occupation "+slot)
            result[key]={slot:F(h,WHITE)} if slot in slots else {}
        else:
            name=f"{BANK}_{h}_{key}"
            names.append(name)
            result[key]={name:F(1)}
            p.ge(name+"_nonnegative",result[key])
    return result

def _class(p,h,n,cells):
    tag = f"{BANK}_{h}_"
    tri,quad,large = (cells[k] for k in ("triangles","quadrilaterals","large_faces"))
    corners = {"triangle":conic.times(3,tri),"quad":conic.times(4,quad)}
    corners["residual"] = conic.plus(n["finite"],n["ideal"],_neg(corners["triangle"]),_neg(corners["quad"]))
    extra = conic.plus(corners["residual"],conic.times(-5,large))
    def residual(role,form):
        if h>hist.LOW:
            p.eq(tag+role,conic.plus(form,{f"{hist.BANK}_{h}_{role}":F(-h,WHITE)}))
        else:
            p.ge(tag+role,form)
    residual("extra_sides",extra)
    ideal = {g:cells[g+"_ideal_corner"] for g in ("triangle","quad")}
    ideal["residual"] = conic.plus(n["ideal"],_neg(ideal["triangle"]),_neg(ideal["quad"]))
    residual("residual_ideal_corner",ideal["residual"])
    regular_pay = {g:{} for g in corners}
    for e in ("finite","ideal"):
        paid = {g:cells[f"coarse_paid_{g}_{e}"] for g in ("triangle","quad")}
        lost = {g:cells[f"{g}_loss_{e}"] for g in ("triangle","quad")}
        paid["residual"] = conic.plus(n[e+"_regular"],n[e+"_loss"],_neg(paid["triangle"]),_neg(paid["quad"]))
        lost["residual"] = conic.plus(n[e+"_loss"],_neg(lost["triangle"]),_neg(lost["quad"]))
        p.ge(tag+"residual_loss_"+e,lost["residual"])
        if h>hist.LOW:
            residual("coarse_paid_residual_"+e,paid["residual"])
        for g,total in corners.items():
            amount = conic.plus(paid[g],_neg(lost[g]))
            p.ge(tag+g+"_"+e+"_regular",amount)
            capacity = ideal[g] if e=="ideal" else conic.plus(total,_neg(ideal[g]))
            free = conic.plus(capacity,_neg(paid[g]))
            p.ge(tag+g+"_"+e+"_available",free)
            regular_pay[g] = conic.plus(regular_pay[g],amount)
            if g=="quad" and e=="finite":
                p.ge(tag+"half_coupons",conic.plus(free,conic.times(-2,cells["quad_coupon"])))
    p.ge(tag+"triangle_regular",conic.plus(regular_pay["triangle"],conic.times(-2,tri)))
    p.ge(tag+"quad_regular_coupon",conic.plus(regular_pay["quad"],cells["quad_coupon"],_neg(quad)))
    p.ge(tag+"quad_coarse",conic.plus(cells["coarse_paid_quad_finite"],cells["coarse_paid_quad_ideal"],_neg(quad)))


def _share(j,a,b):
    # Distinguish one rank-j component. Rank one fills any remainder.
    first = j if a<=j<=b else 0
    cap,rest = min(b,j),WHITE-j
    extra = min(rest,(rest//a)*cap) if cap>=a else 0
    return F(first,WHITE),F(first+extra,WHITE)


def _link_maximum(p,all_cells,roles):
    # Compare the same nonnegative statistic under the wall mark and the
    # maximum rank of the whole face. Below 20 only the pooled cell is known.
    bands = [(a,a) for a in range(2,hist.LOW+1)]+[(a,WHITE) for a in range(2,hist.LOW+1)]
    for a,b in bands:
        limits = {j:_share(j,a,b) for j in range(1,WHITE+1)}
        low,high = zip(*(limits[j] for j in range(1,medium.LOW+1)))
        for role in roles:
            marked = conic.plus(*(all_cells[h][role] for h in range(a,b+1)))
            cap0 = {f"{hist.BANK}_{hist.LOW}_{role}":F(1),
                    **{f"{medium.BANK}_{j}_{role}":F(-1) for j in medium.RANKS}}
            lower,upper = conic.times(min(low),cap0),conic.times(max(high),cap0)
            for j in range(medium.LOW+1,WHITE+1):
                bank = medium.BANK if j<=hist.LOW else hist.BANK
                source = {f"{bank}_{j}_{role}":F(1)}
                lo,hi = limits[j]
                lower = conic.plus(lower,conic.times(lo,source))
                upper = conic.plus(upper,conic.times(hi,source))
            tag = f"{BANK}_maximum_{a}_{b}_{role}"
            if lower:
                p.ge(tag+"_lower",conic.plus(marked,_neg(lower)))
            p.ge(tag+"_upper",conic.plus(upper,_neg(marked)))
    # Above 19 there can be just one additional component besides the
    # largest. A second of rank h needs a largest of rank h..55-h.
    # These admissible intervals are nested, so the cumulative bounds
    # enforce the common supply for every subset of second ranks.
    def maximum(j,role):
        bank = medium.BANK if j<=hist.LOW else hist.BANK
        return {f"{bank}_{j}_{role}":F(1)}
    for role in roles:
        demand = {}
        for h in reversed(medium.RANKS):
            second = conic.plus(conic.times(F(WHITE,h),all_cells[h][role]),_neg(maximum(h,role)))
            p.ge(f"{BANK}_second_{h}_{role}",second)
            demand = conic.plus(demand,second)
            available = conic.plus(*(maximum(j,role) for j in range(h,WHITE-h+1)))
            p.ge(f"{BANK}_second_supply_{h}_{role}",conic.plus(available,_neg(demand)))


def _link_native_loss(p,slots,parent,native):
    finite,ideal,sf,si = regular.mixed._populations(parent)
    uf,ui = sf/hist.N**3,si/hist.N
    scratch,reservations = Program(),[]
    fc = hist._finite_reservations(scratch,reservations,finite,uf)
    ic = hist._ideal_reservations(scratch,reservations,ideal,ui)
    finite_loss,_ = regular._finite_supply(scratch,reservations,finite,uf,fc)
    ideal_loss = regular._ideal_supply(scratch,reservations,ideal,ui,ic)
    if not set(reservations)<=slots:
        raise ValueError("Missing original regular loss reservation")
    inherited = regular._high_totals(finite,ideal,uf,ui,finite_loss,ideal_loss)
    for h,counts in inherited.items():
        for e in ("finite","ideal"):
            p.eq(f"{BANK}_{h}_{e}_total_loss",conic.plus(native[h][e+"_loss"],
                 conic.times(F(-h,WHITE),counts[e])))


def extend(parent):
    meta = parent["metadata"]
    if regular.BANK not in meta or BANK in meta:
        raise ValueError("Requires regular face payments and a fresh marked-wall occupation")
    p,names = Program(),[]
    native,info = partners.native_totals(parent,p,names)
    slots = set(parent["variables"])
    _link_native_loss(p,slots,parent,native)
    target = _margins(slots)
    all_cells = {}
    for h in range(1,WHITE+1):
        cells = _cells(p,names,h,slots,target)
        _class(p,h,native[h],cells)
        all_cells[h] = cells
    for role,row in target.items():
        p.eq(BANK+"_total_"+role,conic.plus(*(c[role] for c in all_cells.values()),_neg(row)))
    _link_maximum(p,all_cells,[k for k in target if "_loss_" not in k and k!="quad_coupon"])
    details = dict(dimension=hist.N,marked_supporting_walls=WHITE,complete_exact_rank_range=[1,WHITE],
                   partner_tables=info,added_variables=len(names),added_equalities=len(p.equations),
                   added_scalar_rows=len(p.blocks))
    extra = dict(meta,**{BANK:details},moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
                 measure_mass_scales={**meta["measure_mass_scales"],BANK:F(1)},
                 equality_labels=[*meta["equality_labels"],*p.labels],
                 equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales])
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],extra),details


def local_checks():
    if (_share(23,20,22)!=(0,F(22,55)) or _share(28,20,55)!=(F(28,55),1)
            or _share(51,20,55)!=(F(51,55),F(51,55))):
        raise ValueError("Incorrect marked-rank partition envelope")
    # Independent per-face arithmetic. In the triangle both finite
    # corners are regular and the ideal corner is coarse-only. In the
    # quadrilateral a coarse-only corner accompanies two half coupons.
    faces = [
        ((28,20,7),dict(triangles=1,triangle_ideal_corner=1,coarse_paid_triangle_finite=2,
                        coarse_paid_triangle_ideal=1,triangle_loss_ideal=1),
         dict(finite=2,ideal=1,finite_regular=2,ideal_regular=0,finite_loss=0,ideal_loss=1)),
        ((31,17,7),dict(quadrilaterals=1,coarse_paid_quad_finite=1,quad_loss_finite=1,quad_coupon=1),
         dict(finite=4,ideal=0,finite_regular=0,ideal_regular=0,finite_loss=1,ideal_loss=0))]
    slots = set()
    roles = _margins(slots)
    point,by_rank = {},{}
    def add(key,x):
        point[key] = point.get(key,F(0))+x
    for parts,counts,_ in faces:
        for role,value in counts.items():
            maximum = max(parts)
            if "_loss_" not in role and role!="quad_coupon":
                add(f"{hist.BANK}_{max(maximum,hist.LOW)}_{role}",value)
                if maximum in medium.RANKS:
                    add(f"{medium.BANK}_{maximum}_{role}",value)
            elif maximum>hist.LOW:
                add(f"{regular.BANK}_{maximum}_{role}",value)
    p,names = Program(),[]
    for h in range(1,WHITE+1):
        all_parent_slots = {f"{hist.BANK}_{h}_{k}" for k in roles}
        cells = _cells(p,names,h,set(point)|all_parent_slots,roles)
        by_rank[h] = cells
        native = {}
        for end in faces[0][2]:
            amount = sum(F(parts.count(h)*h,WHITE)*counts[end] for parts,_,counts in faces)
            native[end] = {"":amount} if amount else {}
        if h<=hist.LOW:
            for k in roles:
                add(next(iter(cells[k])),sum(F(parts.count(h)*h,WHITE)*c.get(k,0) for parts,c,_ in faces))
        _class(p,h,native,cells)
    _link_maximum(p,by_rank,[k for k in roles if "_loss_" not in k and k!="quad_coupon"])
    from collections import defaultdict
    default = defaultdict(F,point)
    if any(conic.value(row,default) for row in p.equations) or any(
            conic.value(b["entries"][0][0],default)<0 for b in p.blocks):
        raise ValueError("Literal common-wall triangle or quadrilateral failed a marked face row")
    return dict(partners=partners.local_checks(),native_census=partners.census.local_checks(),medium_maximum_shares=True,
                mixed_triangle_and_coupon_quad=True,checked_face_rows=len(p.blocks),checked_face_equalities=len(p.equations))
