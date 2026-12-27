"""Split the parent's <=28 face bin into <=19 and every exact rank 20..28.

Color by the maximum rank of ANY component in the complete supporting
white forest, which is the same at every corner. A native finite diagram
has rank 57, an ideal link has total affine rank 56. Neither can contain
three components of rank >=20. We census every possible one- or two-giant
state. The remaining components have rank <=19; their whole diagrams and
all their deletion pieces pass every cumulative threshold k>=19.

For a finite giant T at threshold k, use the four numbers b,g,d,p: the
intact indicator, number of eligible single deletions, and numbers of
eligible double deletions and of paid such doubles. Multiplication for
two giant components is truncated polynomial multiplication through degree
two, with the cross term g_T*g_U counted as corners but never as payments.
If D nodes belong to spectators and their total coarse payment is S, the
cumulative numbers of corners and payments are d+D*g+binom(D,2)*b and
p+b*S. Thus differences at two thresholds give the actual band occupancy;
the SAME spectator payment S appears at both ends. Conditional on the
parent's typed largest component and second rank, bound the single-giant
spectator payment by the full rank knapsack with the mandatory second
component. When there are two giants, include every possible second type
and bound remaining payments at rank D<=17. These are unconditional bounds
for all native forests, independent of a source-point support.

At a cusp, divide the cumulative double and paid-double counts of each
giant by its order and multiply by the fraction of eligible one-node
deletions in every other giant. Contributions varying in the small
factors are (D/2,S) times the product of all giant single-deletion
fractions, per link vertex. These choices are independent in the product
of Euclidean simplices. At total small rank D, the full affine rank
knapsack with cap 19 bounds S=sum p_U/(rank(U)+1). Charge each giant
factor an equal share (one or one half) of every bin's score at its cusp.
Taking the extremes over all admissible remaining giant factors gives a
linear original-coordinate bound on each score; each actual cusp has
exactly one or two charged occurrences. A cusp without giants contributes
zero to every band here.

All contiguous bands in 20..28 have projected original-coordinate rows:
the native lower bound on C-aP cannot exceed the parent's pooled face
budget. The histogram additionally allocates the actual triangle, quad,
residual, ideal-corner and payment totals simultaneously to all nine
ranks, with bin <=19 obtained by subtraction. Native endpoint counts,
paid counts and the scoring bounds use common face allocations. The
parent's coarse polygon theorem applies in each new bin.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import coarse_face_capacity as coarse, conic, shared_mixed_edges as mixed
from . import shared_white_face_histogram as parent_hist, supporting_counts
from . import surviving_rank_population as top, triangle_ratio_pricing as ranking
from . import uniform_white_rank_payment as uniform, white_rank_payment as white
from .moments import Program


N,LOW,HIGH = mixed.N,19,parent_hist.LOW
RANKS = tuple(range(LOW+1,HIGH+1))
BANDS = tuple((lo,hi) for lo in RANKS for hi in RANKS if lo<=hi)
SCORES = (F(3,2),F(4))
BANK = "medium_white_face_histogram"
SOURCES = tuple(sorted(set((*parent_hist.SOURCES,"research/global_formulation/medium_white_face_histogram.py"))))


@cache
def _single(t,affine,k):
    if not affine:
        return white._native(t,False)[0][k]
    return t[1]+1-uniform._affine_single(t,k)


@cache
def _finite_native(t,k):
    one,two,paid,_ = white._native(t,False)
    return int(t[1]<=k),one[k],two[k],paid[k]


def _combine(x,y):
    b,g,d,p=x
    e,h,f,q=y
    return b*e,g*e+b*h,d*e+g*h+b*f,p*e+b*q


@cache
def _fin_band(t,u,lo,hi):
    def cum(k):
        a = _finite_native(t,k)
        return _combine(a,_finite_native(u,k)) if u else a
    x,y = cum(lo-1),cum(hi)
    return tuple(v-w for v,w in zip(y,x,strict=True))


@cache
def _finite_options(t,s,lo,hi):
    """(corners,min-paid,max-paid) for each admissible second giant type."""
    if t[1]<lo:
        return ((0,0,0),)
    opts=[]
    for u in (uniform._types_by_rank(False)[s] if s>LOW else (None,)):
        D=N-t[1]-(s if u else 0)
        b,g,d,p=_fin_band(t,u,lo,hi)
        pl,pu=uniform._packing(D,LOW,False) if u else uniform._any_second(t[1],s)
        opts.append((d+D*g+comb(D,2)*b,p+b*pl,p+b*pu))
    return tuple(opts)


@cache
def _affine_native(t,k):
    r=t[1]
    _,two,paid,_ = white._native(t,True)
    return F(_single(t,True,k),r+1),F(two[k],r+1),F(paid[k],r+1)


@cache
def _ideal_options(t,lo,hi):
    # Even a marked giant of rank <lo may accompany a larger second giant.
    # Its charged half must still be included.
    if t[1]<=LOW:
        return ((0,0,0),)
    partners = [None,*[u for u in mixed._types(True) if LOW<u[1]<=N-1-t[1]]]
    opts=[]
    for u in partners:
        D=N-1-t[1]-(u[1] if u else 0)
        def cum(k):
            b,d,p=_affine_native(t,k)
            e,f,q=_affine_native(u,k) if u else (1,0,0)
            return b*e,d*e+f*b,p*e+q*b
        x,y=cum(lo-1),cum(hi)
        b,d,p = (v-w for v,w in zip(y,x,strict=True))
        pl,pu=uniform._packing(D,LOW,True)
        m=2 if u else 1
        opts.append(((d+F(D,2)*b)/m,(p+b*pl)/m,(p+b*pu)/m))
    return tuple(set(opts))


def _extrema(options,a,b):
    # Extremize a*C+b*P; C and P share the same complete giant state.
    ls,us = [],[]
    for c,l,u in options:
        ls.append(a*c+b*(l if b>=0 else u))
        us.append(a*c+b*(u if b>=0 else l))
    return min(ls),max(us)


def _bounds(finite,ideal,uf,ui,states,lo,hi,a,b):
    dest=[{}, {}, {}, {}]
    for kind,r,s in states:
        if r<lo:
            continue
        slot=ranking._state_name(kind,r,s)
        lower,upper=_extrema(_finite_options((kind,r),s,lo,hi),a,b)
        if lower: dest[0][slot]=uf*lower
        if upper: dest[1][slot]=uf*upper
    for t,slot in ideal.items():
        if t[1]<=LOW:
            continue
        lower,upper=_extrema(_ideal_options(t,lo,hi),a,b)
        if lower: dest[2][slot]=ui*lower
        if upper: dest[3][slot]=ui*upper
    return dest


def _old(role):
    return {f"{parent_hist.BANK}_{HIGH}_{role}":F(1)}


def _pool_cap(a):
    return {next(iter(_old(role))):value for role,value in white._face_cap(a).items()}


def _context(parent):
    if parent_hist.BANK not in parent["metadata"] or BANK in parent["metadata"]:
        raise ValueError("Requires the untouched pooled <=28 parent histogram")
    finite,ideal,sf,si=mixed._populations(parent)
    return finite,ideal,sf/N**3,si/N,top._states(finite)


def _projected(ctx):
    for lo,hi in BANDS:
        for a in SCORES:
            fl,_,il,_=_bounds(*ctx,lo,hi,F(1),-a)
            row=conic.plus(_pool_cap(a),conic.times(-1,fl),conic.times(-1,il))
            name=f"{BANK}_projected_{lo}_{hi}_{a.numerator}_{a.denominator}"
            yield name,row


def projected_rows(parent):
    return dict(_projected(_context(parent)))


def source_slacks(parent,point):
    values = {name:F(v) for name,v in point.items()}
    return {name:conic.value(row,values) for name,row in _projected(_context(parent))}


def _face_rows(p,h,roles):
    for g,face,mult,need in (("triangle","triangles",3,2),("quad","quadrilaterals",4,1),
                             ("residual","large_faces",5,0)):
        c=conic.times(mult,roles[face])
        if g=="residual":
            c=conic.plus(c,roles["extra_sides"])
        ideal=roles[g+"_ideal_corner"]
        pf,pi=(roles["coarse_paid_"+g+"_"+who] for who in ("finite","ideal"))
        pre=f"{BANK}_{h}_{g}_"
        p.ge(pre+"finite_slots",conic.plus(c,conic.times(-1,ideal),conic.times(-1,pf)))
        p.ge(pre+"ideal_slots",conic.plus(ideal,conic.times(-1,pi)))
        if need:
            p.ge(pre+"paid",conic.plus(pf,pi,conic.times(-need,roles[face])))


def _native_rows(p,ctx,h,roles):
    total=conic.plus(conic.times(3,roles["triangles"]),conic.times(4,roles["quadrilaterals"]),
                     conic.times(5,roles["large_faces"]),roles["extra_sides"])
    ic=conic.plus(*(roles[g+"_ideal_corner"] for g in coarse.GROUPS))
    fc=conic.plus(total,conic.times(-1,ic))
    fp,ip=(conic.plus(*(roles["coarse_paid_"+g+"_"+s] for g in coarse.GROUPS)) for s in ("finite","ideal"))
    for (a,b),score in (((1,0),"corners"),((0,1),"paid"),((1,-4),"four"),((1,F(-3,2)),"three_halves")):
        fl,fu,il,iu=_bounds(*ctx,h,h,F(a),F(b))
        for kind,c,w,lo,hi in (("finite",fc,fp,fl,fu),("ideal",ic,ip,il,iu)):
            v=conic.plus(conic.times(a,c),conic.times(b,w))
            name=f"{BANK}_{h}_{kind}_{score}"
            if lo==hi:
                p.eq(name+"_fixed",conic.plus(v,conic.times(-1,lo)))
            else:
                p.ge(name+"_lower",conic.plus(v,conic.times(-1,lo)))
                p.ge(name+"_upper",conic.plus(hi,conic.times(-1,v)))


def _source_record(projections,point):
    exact = {n:F(v) for n,v in point.items()}
    slacks = {n:conic.value(row,exact) for n,row in projections.items()}
    smallest = min(slacks,key=lambda n:(slacks[n],n))
    reference = f"{BANK}_projected_20_22_4_1"
    return dict(strongest_row=smallest,strongest_original_slack=slacks[smallest],
                violated_projected_rows=sum(v<0 for v in slacks.values()),band20_22_four=slacks[reference])


def extend(parent,point=None,*,with_histogram=True):
    ctx = _context(parent)
    projections = dict(_projected(ctx))
    p,names = Program(),[]
    scalar_bank = BANK+"_scalar_bands"
    if scalar_bank in parent["metadata"]:
        if not with_histogram:
            raise ValueError("The medium-rank scalar band family is already present")
    else:
        original_names = {block["name"]:block for block in parent["blocks"] if block["name"] in projections}
        for name,row in projections.items():
            if name in original_names:
                scale = max(abs(v) for v in row.values())
                if original_names[name]["entries"]!=[[conic.times(1/scale,row)]]:
                    raise ValueError("An inherited band label has a different inequality")
                continue
            p.ge(name,row)
    if with_histogram:
        role_keys = [*parent_hist.FACE,*(v for g in coarse.GROUPS for v in
            (g+"_ideal_corner","coarse_paid_"+g+"_finite","coarse_paid_"+g+"_ideal"))]
        used={key:[] for key in role_keys}
        for h in RANKS:
            roles={}
            for key in role_keys:
                name=f"{BANK}_{h}_{key}"
                names.append(name)
                roles[key]={name:F(1)}
                p.ge(name+"_nonnegative",roles[key])
                used[key].append(roles[key])
            _face_rows(p,h,roles)
            _native_rows(p,ctx,h,roles)
        low={key:conic.plus(_old(key),*(conic.times(-1,exp) for exp in used[key])) for key in role_keys}
        for k,v in low.items():
            p.ge(f"{BANK}_{LOW}_{k}_complement_nonnegative",v)
        _face_rows(p,LOW,low)
    if set(names)&set(parent["variables"]) or len(names)!=len(set(names)):
        raise ValueError("Duplicate medium-rank face occupation")
    details=dict(n=N,pooled_low_through=LOW,shared_parent_pool_through=HIGH,exact_face_ranks=RANKS,
                 bands=BANDS,score_multipliers=SCORES,added_variables=len(names),added_scalar_rows=len(p.blocks),
                 added_equalities=len(p.equations),source_population_pricing=False,shared_occupations=with_histogram)
    meta=parent["metadata"]
    ext=dict(meta,**{BANK if with_histogram else scalar_bank:details})
    if names:
        ext.update(moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
                   measure_mass_scales={**meta["measure_mass_scales"],BANK:F(1)},
                   equality_labels=[*meta["equality_labels"],*p.labels],
                   equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales])
    child=conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                      [*parent["equations"],*p.equations],ext)
    diagnostics=dict(details)
    if point is not None:
        diagnostics["original_unit_observation"]=_source_record(projections,point)
    return child,diagnostics


def verify_pricing(parent,point,details):
    record=_source_record(projected_rows(parent),point)
    if "original_unit_observation" in details and conic.canonical(record)!=conic.canonical(details["original_unit_observation"]):
        raise ValueError("The medium-band source projection changed on replay")
    return dict(population_pricing=False,original_unit_observation=record)


def _literal(forest,aff,lo,hi):
    from itertools import product
    graphs=[supporting_counts.labelled_graph(*t,aff) for t in forest]
    one=[[white._maxpart(g,(j,)) for j in range(len(g))] for g in graphs]
    count=paid=0
    for k,g in enumerate(graphs):
        if aff:
            spectator=_max_spectators(one[:k]+one[k+1:])
        else:
            spectator={max([0,*[t[1] for j,t in enumerate(forest) if j!=k]]):1}
        for i in range(len(g)):
            ds=coarse._distances(g,i)
            for j in range(i+1,len(g)):
                r=white._maxpart(g,(i,j))
                for size,m in spectator.items():
                    if lo<=max(size,r)<=hi:
                        count+=m
                        paid+=m*(len(g)<=17 or ds[j]<=9)
    if not aff:
        for a,b in combinations(range(len(graphs)),2):
            c=max([0,*[t[1] for i,t in enumerate(forest) if i not in (a,b)]])
            count+=sum(lo<=max(c,i,j)<=hi for i,j in product(one[a],one[b]))
    return count,paid


def _max_spectators(lists):
    # Histogram of maxima under independent spectator single deletions.
    result={0:1}
    for sizes in lists:
        nxt={}
        for old,occ in result.items():
            for size in sizes:
                k=max(size,old)
                nxt[k]=nxt.get(k,0)+occ
        result=nxt
    return result


def local_checks():
    finite=([("D",23),("A",17),("D",17)],[("A",21),("D",20),("B",16)],
            [("D",30),("B",22),("A",5)],[("A",17)]*3+[("A",5),("A",1)])
    ideal=([("A",23),("D",17),("C",16)],[("D",24),("B",21),("A",11)],
           [("B",31),("A",22),("A",3)],[("A",56)])
    for aff,forests in ((False,finite),(True,ideal)):
        for forest in forests:
            for lo,hi in ((20,22),(20,20),(23,28),(27,28)):
                c,p=_literal(forest,aff,lo,hi)
                for a,b in ((1,0),(0,1),(1,-4)):
                    if aff:
                        bounds=[_extrema(_ideal_options(t,lo,hi),a,b) for t in forest if t[1]>LOW]
                        low,up=sum(z[0] for z in bounds),sum(z[1] for z in bounds)
                        V=1
                        for t in forest:
                            V*=t[1]+1
                        value=F(a*c+b*p,V)
                    else:
                        s=forest[1][1] if len(forest)>1 else 0
                        low,up=_extrema(_finite_options(forest[0],s,lo,hi),a,b)
                        value=a*c+b*p
                    if not low<=value<=up:
                        raise ValueError("Literal one-/two-giant forest or cusp violates the medium-band support")
    if _literal(finite[0],False,20,22)!=(214,6):
        raise ValueError("D23 with rank-17 spectators lost its exact medium-band corners")
    reference=5*F(73163,1409088)-F(45,29356)*(214-4*6)
    if reference!=F(-44585,1409088):
        raise ValueError("The saved population fixture did not separate in original per-face units")
    return dict(finite_forests=len(finite),product_cusps=len(ideal),bands_checked_directly=4,
                all_45_bands_have_global_lifts=True,reference_band20_22_slack=reference)
