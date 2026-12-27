"""Regular triangle/quad payments and half-coupons on the shared rank bins.

Use the inherited finite-eight/ideal-five rule in dimension 57. The parent
coarse rule contains every regular unit. Split their binary difference
(the loss) simultaneously by the original face group and maximum supporting
white rank h, with the parent pooled bin <=28. On each triangle the regular
units pay at least two. On each quad regular units and finite cross-component
half-coupons pay at least one. The containing white walls, hence their bin,
are the same at all corners of the face.

For h>28 a finite loss is either a paid difference from a marked pair
inside the unique giant T, counted by both native deletions, or a loss
wholly among spectators. The latter appears exactly at h=rank(T). At a cusp
with giant affine T, a varying loss in T is counted V/(r+1) times. If a
different factor varies, its V-weighted loss is split by the actual one-node
deletion proportions of T. One spectator-loss reservation per finite rank or
affine type serves EVERY high bin, and is tied to the same parent's spectator
coarse payment: both the loss and its regular complement satisfy complete
integer rank-packing bounds. No-giant remainders obey the corresponding
native loss and regular bounds as well.

Both components marked by a coupon have rank <=17, so at h>28 the unique
giant of rank h must be intact. At a finite vertex the exact spectator
coupon count in half-units is (#nodes in components of rank <=5) times
(#designated nodes in other components). Optimize this product over all
spherical partitions with the mandatory second rank. Every coupon lies
at a finite corner outside the coarse paid supply, and the coupon mass
in any group/bin is at most half the number of such corners. The shared
total high-bin coupon capacities include triangles, quadrilaterals and
the residual group. The parent coupon marginals are actual (including
the retained unknown type-product aggregates in the existing relaxation).

Derive each residual-group high loss from its complete census, and each
pooled-low value by subtracting all high values from the old group slot.
This preserves the actual-polytope lift, requires no selected forests and
does not introduce another independent loss or coupon payment law.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb,prod

from . import coarse_face_capacity as coarse, conic, polygon_vertex_status as status
from . import quad_local_cover as cover, quad_shared_wall_cuts as colors, shared_mixed_edges as mixed
from . import shared_white_face_histogram as hist, supporting_counts, surviving_rank_population as top
from . import triangle_ratio_pricing as rank, uniform_white_rank_payment as uniform
from . import white_rank_payment as white
from .moments import Program


N,LOW,BINS = mixed.N,hist.LOW,hist.BINS
BANK = "face_rank_regular"
SOURCES = tuple(sorted(set((*hist.SOURCES,*colors.SOURCES,*cover.SOURCES,
    "research/global_formulation/face_rank_regular.py","research/global_formulation/shared_white_face_histogram.py",
    "research/global_formulation/quad_shared_wall_cuts.py","research/global_formulation/quad_local_cover.py"))))


@cache
def _lost(t,affine):
    graph = supporting_counts.labelled_graph(*t,affine)
    m = len(graph)
    if not affine and m<=17:
        return ()
    small = cover._small_paid(t[0],m) if affine and m<=17 else ()
    distances = [coarse._distances(graph,i) for i in range(m)]
    features = [i for i,row in enumerate(graph) if len(row)>=3 or any(b!=3 for b in row.values())]
    near = [any(row[i]<=5 for i in features) for row in distances] if affine else ()
    lost = []
    for i,j in combinations(range(m),2):
        d = distances[i][j]
        if m>17 and d>9:
            continue
        if affine:
            regular = (i,j) in small if m<=17 else d<=5 or near[i] or near[j]
        else:
            regular = d<=8 or min(len(graph[i]),len(graph[j]))==1
        if not regular:
            lost.append((i,j))
    expected = sum(row[1] for row in colors._native_counts(*t))//2 if affine else cover._finite_lost(*t)
    if len(lost)!=expected:
        raise ValueError("Rank-resolved losses disagree with the retained native regular rule")
    return tuple(lost)


@cache
def _lost_hist(t,affine):
    g = supporting_counts.labelled_graph(*t,affine)
    return Counter(white._maxpart(g,pair) for pair in _lost(t,affine))


@cache
def _cost(t,affine,role):
    loss = F(len(_lost(t,affine)),t[1]+1) if affine else len(_lost(t,affine))
    return loss if role=="loss" else uniform._cost(t,affine)-loss


@cache
def _extent(r,affine,role):
    values = [_cost(t,affine,role) for t in uniform._types_by_rank(affine)[r]]
    return min(values),max(values)


@cache
def _pack(d,cap,affine,role):
    if d==0:
        return 0,0
    lo,hi = [],[]
    for size in range(1,min(d,cap)+1):
        left,right = _pack(d-size,cap,affine,role)
        a,b = _extent(size,affine,role)
        lo.append(left+a)
        hi.append(right+b)
    return min(lo),max(hi)


def _finite_range(r,s,role):
    if s==0:
        return 0,0
    a,b = _extent(s,False,role)
    lo,hi = _pack(N-r-s,s,False,role)
    return lo+a,hi+b


@cache
def _coupon_marks(size):
    counts = [cover._coupon_nodes(*t) for t in uniform._types_by_rank(False)[size]]
    return min(counts),max(counts)


def _take(cases,size,out):
    dl,du = _coupon_marks(size)
    for nodes,(lo,hi) in cases.items():
        key = nodes+(size if size<=5 else 0)
        lower,upper = lo+dl,hi+du
        if key in out:
            lower,upper = min(out[key][0],lower),max(out[key][1],upper)
        out[key] = lower,upper


@cache
def _coupon_pack(d,cap):
    if d==0:
        return {0:(0,0)}
    result = {}
    for size in range(1,min(d,cap)+1):
        _take(_coupon_pack(d-size,cap),size,result)
    return result


@cache
def _coupon_range(r,s):
    if not s:
        return 0,0
    result = {}
    _take(_coupon_pack(N-r-s,s),s,result)
    return (min(F(nodes*lo,2) for nodes,(lo,hi) in result.items()),
            max(F(nodes*hi,2) for nodes,(lo,hi) in result.items()))


def _minus(row):
    return conic.times(-1,row)


def _variable(p,names,suffix):
    name = BANK+"_"+suffix
    names.append(name)
    p.ge(name+"_nonnegative",{name:F(1)})
    return {name:F(1)}


def _between(p,name,actual,lo,hi):
    if lo==hi:
        p.eq(name+"_fixed",conic.plus(actual,_minus(lo)))
    else:
        p.ge(name+"_lower",conic.plus(actual,_minus(lo)))
        p.ge(name+"_upper",conic.plus(hi,_minus(actual)))


def _reserve(p,names,suffix,bounds,coarse_slot):
    lo,hi = bounds["loss"]
    value = lo if lo==hi else _variable(p,names,suffix)
    if lo!=hi:
        _between(p,BANK+"_"+suffix,value,lo,hi)
    regular = conic.plus(coarse_slot,_minus(value))
    _between(p,BANK+"_"+suffix+"_regular",regular,*bounds["regular"])
    return value


def _finite_supply(p,names,finite,uf,cq):
    bounds = defaultdict(lambda:{"loss":({},{}),"regular":({},{})})
    coupons = defaultdict(lambda:({},{}))
    for kind,r,s in top._states(finite):
        tag = max(LOW,r)
        v = rank._state_name(kind,r,s)
        for role in ("loss","regular"):
            for row,amount in zip(bounds[tag][role],_finite_range(r,s,role),strict=True):
                cost = amount+(_cost((kind,r),False,role) if r<=LOW else 0)
                hist._add(row,v,uf*cost)
        if r>LOW:
            for row,cost in zip(coupons[r],_coupon_range(r,s),strict=True):
                hist._add(row,v,uf*cost)
    by = {r:_reserve(p,names,f"finite_spectator_loss_{r}",bounds[r],cq[r]) for r in range(LOW+1,N+1)}
    # Remaining small-host vertices pay their exact regular/loss marginals.
    for role in ("loss","regular"):
        small = {v:uf*_cost(t,False,role) for t,v in finite.items() if t[1]<=LOW}
        reserved = by.values() if role=="loss" else [conic.plus(cq[r],_minus(x)) for r,x in by.items()]
        actual = conic.plus(small,*(_minus(row) for row in reserved))
        _between(p,f"{BANK}_finite_no_giant_{role}",actual,*bounds[LOW][role])
    return by,coupons


def _ideal_supply(p,names,ideal,ui,cq):
    by = {}
    for t,v in ideal.items():
        r = t[1]
        if r<=LOW:
            continue
        deals = {}
        for role in ("loss","regular"):
            deals[role] = tuple({v:ui*x} if x else {} for x in _pack(N-1-r,N-1-r,True,role))
        by[t] = _reserve(p,names,f"ideal_spectator_loss_{t[0]}{r}",deals,cq[t])
    no_giant_mass = {v:ui*(F(t[1],N-1)-int(t[1]>LOW)) for t,v in ideal.items()}
    for role in ("loss","regular"):
        small = {v:ui*_cost(t,True,role) for t,v in ideal.items() if t[1]<=LOW}
        reserved = by.values() if role=="loss" else [conic.plus(cq[t],_minus(x)) for t,x in by.items()]
        actual = conic.plus(small,*(_minus(row) for row in reserved))
        lo,hi = _pack(N-1,LOW,True,role)
        _between(p,f"{BANK}_ideal_no_giant_{role}",actual,conic.times(lo,no_giant_mass),conic.times(hi,no_giant_mass))
    return by


def _high_totals(finite,ideal,uf,ui,floss,iloss):
    out = {h:{"finite":dict(floss[h]),"ideal":{}} for h in BINS[1:]}
    for t,v in finite.items():
        if t[1]>LOW:
            for h,count in _lost_hist(t,False).items():
                if h in out:
                    hist._add(out[h]["finite"],v,uf*count)
    for t,v in ideal.items():
        r = t[1]
        if r<=LOW:
            continue
        for h,count in _lost_hist(t,True).items():
            if h in out:
                hist._add(out[h]["ideal"],v,ui*F(count,r+1))
        for h,rows in out.items():
            rho = F(uniform._affine_single(t,h-1)-uniform._affine_single(t,h),r+1)
            for name,coef in iloss[t].items():
                hist._add(rows["ideal"],name,rho*coef)
    return out


def _group_rows(p,h,loss,coupons):
    for g,face,mult,need in (("triangle","triangles",3,2),("quad","quadrilaterals",4,1),
                             ("residual","large_faces",5,0)):
        def slot(native):
            return {f"{hist.BANK}_{h}_{native}":F(1)}
        ic = slot(g+"_ideal_corner")
        corners = conic.times(mult,slot(face))
        if g=="residual":
            corners = conic.plus(corners,slot("extra_sides"))
        cf,ci = (slot("coarse_paid_"+g+"_"+side) for side in ("finite","ideal"))
        regular = []
        for side,coarse_count in (("finite",cf),("ideal",ci)):
            value = conic.plus(coarse_count,_minus(loss[g,side]))
            regular.append(value)
            if loss[g,side]:
                p.ge(f"{BANK}_{h}_{g}_{side}_loss_slots",value)
        if coupons[g]:
            p.ge(f"{BANK}_{h}_{g}_coupon_finite_noncoarse",conic.plus(
                corners,_minus(ic),_minus(cf),conic.times(-2,coupons[g])))
        if need and (loss[g,"finite"] or loss[g,"ideal"] or (g=="quad" and coupons[g])):
            p.ge(f"{BANK}_{h}_{g}_regular_payment",conic.plus(*regular,
                coupons[g] if g=="quad" else {},conic.times(-need,slot(face))))


def extend(parent,point=None):
    meta = parent["metadata"]
    if hist.BANK not in meta or BANK in meta or status.BANK not in meta["moment_coordinates"]:
        raise ValueError("The shared white histogram and regular/coarse group marginals are required")
    finite,ideal,sf,si = mixed._populations(parent)
    uf,ui = sf/N**3,si/N
    probe,old_names = Program(),[]
    fcq = hist._finite_reservations(probe,old_names,finite,uf)
    icq = hist._ideal_reservations(probe,old_names,ideal,ui)
    slots = set(parent["variables"])
    if not set(old_names)<=slots:
        raise ValueError("A required parent spectator payment is absent")
    p,names = Program(),[]
    fl,cap = _finite_supply(p,names,finite,uf,fcq)
    il = _ideal_supply(p,names,ideal,ui,icq)
    totals = _high_totals(finite,ideal,uf,ui,fl,il)
    high_by_group = defaultdict(list)
    coupon_by_group = defaultdict(list)
    for h in BINS[1:]:
        loss,coupons = {},{}
        for side,total in totals[h].items():
            for g in ("triangle","quad"):
                loss[g,side] = _variable(p,names,f"{h}_{g}_loss_{side}") if total else {}
            rest = conic.plus(total,_minus(loss["triangle",side]),_minus(loss["quad",side]))
            loss["residual",side] = rest
            p.ge(f"{BANK}_{h}_residual_loss_{side}_nonnegative",rest)
        for g in coarse.GROUPS:
            coupons[g] = _variable(p,names,f"{h}_{g}_coupon") if cap[h][1] else {}
            coupon_by_group[g].append(coupons[g])
            for side in ("finite","ideal"):
                high_by_group[g,side].append(loss[g,side])
        _between(p,f"{BANK}_{h}_spectator_coupon_supply",conic.plus(*coupons.values()),*cap[h])
        _group_rows(p,h,loss,coupons)
    loss,coupons = {},{}
    for g in coarse.GROUPS:
        margin = status._margins(g,slots)
        for side in ("finite","ideal"):
            low = conic.plus(margin["coarse_extra_"+side],*(_minus(v) for v in high_by_group[g,side]))
            loss[g,side] = low
            p.ge(f"{BANK}_pooled_{g}_{side}_loss_nonnegative",low)
        coupons[g] = conic.plus(margin["coupon"],*(_minus(v) for v in coupon_by_group[g]))
        p.ge(f"{BANK}_pooled_{g}_coupon_nonnegative",coupons[g])
    _group_rows(p,LOW,loss,coupons)
    if len(set(names))!=len(names) or set(names)&slots:
        raise ValueError("Duplicate regular-payment occupation")
    details = dict(ambient_dimension=N,white_bins=BINS,source_population_pricing=False,
                   full_native_regular_tables=True,common_spectator_coarse_loss_regular_budgets=True,
                   all_three_coupon_group_marginals=True,typed_second_rank_coupon_bounds=True,
                   added_variables=len(names),added_scalar_rows=len(p.blocks),added_equalities=len(p.equations))
    ext = dict(meta,**{BANK:details},moment_coordinates={**meta["moment_coordinates"],
        BANK:[[[v],v] for v in names]},measure_mass_scales={**meta["measure_mass_scales"],BANK:F(1)},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales])
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],ext),details


def _direct_loss(forest,affine):
    result = Counter()
    graphs = [supporting_counts.labelled_graph(*t,affine) for t in forest]
    for i,t in enumerate(forest):
        graph = graphs[i]
        if affine:
            other = graphs[1-i]
            outside = [white._maxpart(other,(j,)) for j in range(len(other))]
        else:
            outside = [max([0,*[u[1] for j,u in enumerate(forest) if i!=j]])]
        for pair in _lost(t,affine):
            inner = white._maxpart(graph,pair)
            for rest in outside:
                result[max(LOW,inner,rest)] += 1
    return result


def local_checks():
    finite = ([("D",57)],[("B",40),("A",17)],[("D",35),("D",14),("A",5),("A",3)],
              [("D",30),("A",20),("B",5),("A",2)])
    ideal = ([("A",40),("D",16)],[("B",30),("A",26)],[("D",29),("C",27)])
    for affine,forests in ((False,finite),(True,ideal)):
        for forest in forests:
            giant = forest[0]
            target = _direct_loss(forest,affine)
            Fslots = {} if affine else {t:f"slot_{t[0]}{t[1]}" for t in set(forest)}
            Islots = {t:f"slot_{t[0]}{t[1]}" for t in set(forest)} if affine else {}
            V = prod(r+1 for _,r in forest) if affine else 1
            spectator = sum(_cost(u,affine,"loss") for u in forest[1:])
            fl = {h:({"spec":F(1)} if not affine and h==giant[1] else {}) for h in BINS[1:]}
            il = {giant:{"spec":F(1)}} if affine else {}
            forms = _high_totals(Fslots,Islots,F(1),F(1),fl,il)
            point = {v:F(0) for v in (*Fslots.values(),*Islots.values())}
            for t in forest:
                point[(Islots if affine else Fslots)[t]]+=V
            point["spec"] = V*spectator
            for h in BINS[1:]:
                value = conic.value(forms[h]["ideal" if affine else "finite"],point)
                if value!=target[h]:
                    raise ValueError("Actual product/finite native loss differs from its high-bin census")
            if sum(target.values())!=V*sum(_cost(t,affine,"loss") for t in forest):
                raise ValueError("Full native loss census lost a pooled or high-bin corner")
            if not affine:
                r,s = giant[1],forest[1][1] if len(forest)>1 else 0
                lo,hi = _coupon_range(r,s)
                actual = F(sum(u[1] for u in forest[1:] if u[1]<=5)*
                           sum(cover._coupon_nodes(*u) for u in forest[1:]),2)
                if not lo<=actual<=hi:
                    raise ValueError("A physical finite coupon violates its conditional half-weight budget")
    if _coupon_range(46,11)!=(0,0) or _coupon_range(45,11)!=(0,F(3,2)):
        raise ValueError("The D11-and-one-node threshold has inconsistent half-coupon units")
    # Two finite quads in two white bins, both with two coarse units:
    # one bin has two losses, the other has none. Their total regular
    # supply is enough before imposing the independent per-bin payments.
    regular = [2-2,2-0]
    if sum(regular)<2 or all(v>=1 for v in regular):
        raise ValueError("The rank-only regular-payment control must expose a transfer between bins")
    return dict(finite_marked_forests=len(finite),literal_product_cusps=len(ideal),
                independent_single_node_cusp_multiplicity=True,rank45_half_coupon_threshold=True,
                original_total_regular_capacity_control=True)
