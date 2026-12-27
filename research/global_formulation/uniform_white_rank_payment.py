"""Global finite and ideal coarse payments for every largest-white-rank threshold.

For a two-face let low mean that every component of its entire supporting
white diagram has rank at most k. All corners in the face share this color.
Score a corner by 1-a*paid using the manuscript's complete coarse payment.
The original-unit upper bound for either color is white_rank_payment._face_cap.

For a finite forest let C=binom(n,2), and p_T be the number of paid native
pairs in T. The total score is C-a*sum p_T. In the parent's state with
typed largest component T of rank r and second rank s, this is already the
low score when r<=k. Otherwise replace it by the exact low score l by
adding l-C+a*sum p_T. Lower and upper bounds on this correction give lower
bounds on respectively the low score and the high score (minus correction).

If r>k>=s the only component a low pair must touch is T. Its low score is
d_T = g2_T-a*p2_T + (n-r)*g1_T, using actual one- and two-deletion counts.
A second rank-s component is mandatory if s>0; all remaining ranks sum
to n-r-s with each rank at most s. Bound their total p exactly by integer
rank packing over EVERY spherical type. If s>k, a low corner can only
delete one mark from each of the only two large components and is unpaid.
For a typed second U it has g1_T*g1_U possibilities if all remaining ranks
are <=k, and zero if a third large component exists. Minimize/maximize
l+a*sum(spectator p) separately in these two cases and take the endpoints
over both. No population is charged merely for being absent at a source.

For k>=floor(n/2) only one finite component can exceed k. The state endpoints
then have the form d_T plus a times a fixed extremal spectator payment.
They are affine on 1<=a<=4. The original ideal lower score is affine, too.
The face bound has one internal breakpoint at a=3/2: its residual term
is the unpaid residual corners, its quad term is (4-a)(4Q-P_Q)/3, and its
triangle term is (3-2a)_+(3T-P_T). Thus a=1,3/2,4 prove all intermediate
multiplier rows at each of these thresholds. At lower k the integer-state
envelopes can have additional breakpoints. We use five explicit rationals.

At a cusp the factors have total affine rank n-1. At k>=floor(n/2) they
also include at most one giant factor G of rank r>k. Let V be the number of
link vertices and rho the fraction of one-node deletions in G leaving a
component of rank >k. Per V, high corners varying in G score
(highDouble-a*highPaid)/(r+1). A corner varying in a different factor U
has a fraction rho of its spectator-node choices high: its marks are an
unordered pair in U and the node of G is independently deleted. Its score
per V is rho*(rank(U)/2-a*p_U/(rank(U)+1)). Rank-pack the remaining affine
payment at total rank n-1-r over all affine types. The total ideal score is
exactly V*sum(rank(U)/2-a*p_U/(rank(U)+1)), giving the low complement.
If n-1-r<=16, every spectator has order <=17, all its pairs pay, and the
spectator payment equals (n-1-r)/2 exactly. The low and high ideal budgets
are then exact. We also retain the complete original varying-factor bound.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb

from . import coarse_face_capacity as coarse, conic, shared_mixed_edges as mixed
from . import supporting_counts, surviving_rank_population as top, triangle_ratio_pricing as ranking
from . import white_rank_payment as white
from .moments import Program


N, C = mixed.N, comb(mixed.N,2)
BANK = "uniform_white_rank_payment"
SOURCES = tuple(sorted(set((*white.SOURCES,"research/global_formulation/uniform_white_rank_payment.py"))))
THRESHOLDS = tuple(range(1,N-1))
ENDPOINTS = (F(1),F(3,2),F(4))
REFERENCE_POINT = "076fbfda0028fbe6519c6a399cce7b946bfa4d6bf94720f9fadb87dd69b6dff9"


@cache
def _types_by_rank(affine):
    groups = defaultdict(list)
    for key in mixed._types(affine):
        groups[key[1]].append(key)
    return dict(groups)


@cache
def _cost(key,affine):
    amount = coarse.paid_pairs(*key,affine)
    return F(amount,key[1]+1) if affine else amount


@cache
def _rank_cost(rank,affine):
    costs = [_cost(t,affine) for t in _types_by_rank(affine)[rank]]
    return min(costs),max(costs)


@cache
def _packing(amount,limit,affine,threshold=0,require_large=False):
    if amount==0:
        return None if require_large else (0,0)
    if amount<0 or (require_large and min(amount,limit)<=threshold):
        return None
    choices = []
    for size in range(1,min(amount,limit)+1):
        rest = _packing(amount-size,limit,affine,threshold if require_large and size<=threshold else 0,
                        require_large and size<=threshold)
        if rest is not None:
            lower,upper = _rank_cost(size,affine)
            choices.append((lower+rest[0],upper+rest[1]))
    return (min(v[0] for v in choices),max(v[1] for v in choices)) if choices else None


@cache
def _any_second(r,s):
    if not s:
        if r!=N:
            raise ValueError("Only a full component can lack a second component")
        return 0,0
    rest = _packing(N-r-s,s,False)
    lo,hi = _rank_cost(s,False)
    return lo+rest[0],hi+rest[1]


@cache
def _second_options(kind,r,s,k,a):
    # Part A has precisely two large components. Part B has at least three.
    left = N-r-s
    g = white._native((kind,r),False)[0][k]
    options = []
    small = _packing(left,k,False)
    if small is not None:
        second = [g*white._native(u,False)[0][k]+a*_cost(u,False) for u in _types_by_rank(False)[s]]
        options.append((min(second)+a*small[0],max(second)+a*small[1]))
    further = _packing(left,s,False,k,True)
    if further is not None:
        lower,upper = _rank_cost(s,False)
        options.append((a*(lower+further[0]),a*(upper+further[1])))
    if not options:
        raise ValueError("No admissible finite remainder for the stated top state")
    return min(v[0] for v in options),max(v[1] for v in options)


def _correction(t,s,k,a):
    kind,r = t
    if r<=k:
        return 0,0
    if s<=k:
        singles,doubles,paid,_ = white._native(t,False)
        native = doubles[k]-a*paid[k]+(N-r)*singles[k]
        lo,hi = _any_second(r,s)
        lower,upper = native+a*lo,native+a*hi
    else:
        lower,upper = _second_options(kind,r,s,k,a)
    base = a*_cost(t,False)-C
    return base+lower,base+upper


def _finite_lower(finite,unit,states,k,a):
    low = {slot:unit*(F(C*r,N)-a*_cost((kind,r),False)) for (kind,r),slot in finite.items()}
    high = {}
    for kind,r,s in states:
        if r<=k:
            continue
        lower,upper = _correction((kind,r),s,k,a)
        slot = ranking._state_name(kind,r,s)
        if lower:
            low[slot] = unit*lower
        if upper:
            high[slot] = -unit*upper
    return low,high


@cache
def _affine_single(t,k):
    # Counts may repeat across k. The full histogram is built once per type.
    return sum(v>k for v in _affine_parts(t))


@cache
def _affine_parts(t):
    graph = supporting_counts.labelled_graph(*t,True)
    return tuple(white._maxpart(graph,(i,)) for i in range(len(graph)))


def _giant_ideal(ideal,unit,k,a):
    low,high = {},{}
    for (kind,r),slot in ideal.items():
        t = kind,r
        total = F(r,2)-a*_cost(t,True)
        hlo = hhi = 0
        if r>k:
            _,counts,paid,all_paid = white._native(t,True)
            varying = F(comb(r+1,2)-counts[k]-a*(all_paid-paid[k]),r+1)
            rest = N-1-r
            lo,hi = _packing(rest,rest,True)
            rho = F(_affine_single(t,k),r+1)
            hlo = varying+rho*(F(rest,2)-a*hi)
            hhi = varying+rho*(F(rest,2)-a*lo)
        if total!=hhi:
            low[slot] = unit*(total-hhi)
        if hlo:
            high[slot] = unit*hlo
    return low,high


def _original_ideal(ideal,unit,k,a):
    return tuple({slot:unit*white._ideal_score(t,k,high,a)/(t[1]+1) for t,slot in ideal.items()}
                 for high in (False,True))


def _rows_for(finite,ideal,sf,si,states,k,a):
    finite_score = _finite_lower(finite,sf/N**3,states,k,a)
    ideals = [("native",_original_ideal(ideal,si/N,k,a))]
    if k>=N//2:
        ideals.append(("giant",_giant_ideal(ideal,si/N,k,a)))
    upper = white._face_cap(a)
    for version,ideal_score in ideals:
        for i,color in enumerate(("low","high")):
            name = f"{BANK}_{color}_{k}_{a.numerator}_{a.denominator}_{version}"
            yield name,conic.plus(upper,conic.times(-1,finite_score[i]),conic.times(-1,ideal_score[i]))


def reference_slacks(parent,point):
    """Evaluate historical exact coordinates even if a later row cuts them."""
    finite,ideal,sf,si = mixed._populations(parent)
    states = top._states(finite)
    exact = {name:F(v) for name,v in point.items()}
    digest = conic.digest_bytes(conic.canonical(exact))
    rows = _rows_for(finite,ideal,sf,si,states,39,F(3,2))
    slacks = {name:conic.value(row,exact) for name,row in rows}
    if digest==REFERENCE_POINT and any(v!=F(-13770,261199) for name,v in slacks.items() if "_low_" in name):
        raise ValueError("The uniform low-39 row failed the original-unit slack regression")
    return dict(source_point_sha256=digest,historical_point_matched=digest==REFERENCE_POINT,
                threshold=39,score=F(3,2),source_slacks=slacks)


def _scope(thresholds):
    items = tuple(thresholds)
    if (not items or any(type(k) is not int or k not in THRESHOLDS for k in items)
            or len(set(items))!=len(items)):
        raise ValueError("Use distinct integer thresholds in the complete white-rank range")
    return tuple(sorted(items))


def extend(parent,point=None,*,thresholds=THRESHOLDS):
    meta = parent["metadata"]
    if top.BANK not in meta or BANK in meta:
        raise ValueError("Requires a fresh complete top-type/second-rank domain")
    thresholds = _scope(thresholds)
    giant = thresholds[-1]>=N//2
    finite,ideal,sf,si = mixed._populations(parent)
    states = top._states(finite)
    p,attempts = Program(),0
    for k in thresholds:
        for a in (ENDPOINTS if k>=N//2 else white.SCORES):
            for name,row in _rows_for(finite,ideal,sf,si,states,k,a):
                p.ge(name,row)
                attempts += 1
    # The same positive large_faces coefficient occurs in every generated
    # row. Check existing parent rows with that support before appending.
    existing = set()
    for b in parent["blocks"]:
        entries = b["entries"]
        if len(entries)==1 and "large_faces" in entries[0][0]:
            old = entries[0][0]
            scale = max(abs(v) for v in old.values())
            existing.add(conic.canonical([[conic.times(1/scale,old)]]))
    additions = [b for b in p.blocks if conic.canonical(b["entries"]) not in existing]
    physical = dict(ambient_dimension=N,thresholds=thresholds,large_rank_three_endpoints=ENDPOINTS if giant else (),
        unique_large_minimum_threshold=N//2,lower_threshold_scores=white.SCORES if thresholds[0]<N//2 else (),
        full_varying_ideal_rows=True,unique_large_affine_rank_packing=giant,
        giant_spectator_exact_remaining_rank_max=16 if giant else None,attempted_rows=attempts,
        distinct_rows_before_parent_deduplication=len(p.blocks),added_scalar_rows=len(additions),
        added_variables=0,all_spherical_and_affine_types=True,source_population_pricing=False)
    child = conic.model(parent["variables"],[*parent["blocks"],*additions],parent["equations"],
                       dict(meta,**{BANK:physical}))
    details = dict(physical)
    if point is not None and 39 in thresholds:
        details["original_unit_regression"] = reference_slacks(parent,point)
    return child,details


def local_checks():
    if _rank_cost(17,False)!=(136,136) or _any_second(40,17)!=(136,136):
        raise ValueError("A full rank-17 spectator in a rank-40 state lost its native pair count")
    for d in range(17):
        if _packing(d,d,True)!=(F(d,2),F(d,2)):
            raise ValueError("Small affine spectator payments should equal half their total rank")
    forests = ([("D",57)],[("D",40),("A",17)],[("D",39),("A",9),("B",9)],
               [("A",29),("D",17),("B",11)],[("A",19),("B",19),("D",19)],
               [("A",22),("D",16),("B",11),("A",8)])
    for forest in forests:
        t = forest[0]
        s = forest[1][1] if len(forest)>1 else 0
        total_paid = sum(_cost(u,False) for u in forest)
        for k in (1,8,15,18,28,39,55):
            a = F(3,2)
            exact_low = white._actual_low(forest,k,a)
            corr = exact_low-(C-a*total_paid)
            lo,hi = _correction(t,s,k,a)
            if not lo<=corr<=hi:
                raise ValueError("An enumerated native pair contradicts its uniform state interval")
            if k>=N//2:
                for other in (F(2),F(3)):
                    f,g = F(3,2),F(4)
                    lam = (g-other)/(g-f)
                    direct = _correction(t,s,k,other)
                    endpoints = zip(_correction(t,s,k,f),_correction(t,s,k,g),strict=True)
                    if direct!=tuple(lam*x+(1-lam)*y for x,y in endpoints):
                        raise ValueError("A giant finite correction lost its affine multiplier interpolation")
    # Actual two-factor cusp counts per link vertex, including the
    # independent single-deletion choice in the nonvarying factor.
    for big,small,k in ((("A",40),("D",16),39),(("D",43),("B",13),39),
                        (("B",30),("A",26),28)):
        total = sum(F(t[1],2)-F(3,2)*_cost(t,True) for t in (big,small))
        a = F(3,2)
        graph = supporting_counts.labelled_graph(*big,True)
        hg = [i for i in range(len(graph)) if white._maxpart(graph,(i,))>k]
        two = paid_high = 0
        for i in range(len(graph)):
            dist = coarse._distances(graph,i)
            for j in range(i+1,len(graph)):
                if white._maxpart(graph,(i,j))>k:
                    two += 1
                    paid_high += len(graph)<=17 or dist[j]<=9
        actual = F(two-a*paid_high,len(graph))+F(len(hg),len(graph))*(F(small[1],2)-a*_cost(small,True))
        slots = {big:"big",small:"small"}
        low,high = _giant_ideal(slots,F(1),k,a)
        if sum(high.values())>actual or sum(low.values())>total-actual:
            raise ValueError("A two-factor cusp violated the rank-DP ideal bounds")
        if small[1]<=16 and (sum(high.values())!=actual or sum(low.values())!=total-actual):
            raise ValueError("Small spectators did not give exact giant-factor color scores")
    return dict(finite_native_forest_fixtures=len(forests),affine_product_fixtures=3,
                large_threshold_interpolation=True,rank17_spectator_cost=136)


def verify_pricing(parent,point,details,*,thresholds=None):
    if details.get("source_population_pricing") is not False:
        raise ValueError("The uniform rank rows must be independent of the candidate point")
    registered = _scope(details["thresholds"])
    if thresholds is not None and _scope(thresholds)!=registered:
        raise ValueError("Replay requested a different uniform threshold family")
    giant = registered[-1]>=N//2
    attempts = sum(4*len(ENDPOINTS) if k>=N//2 else 2*len(white.SCORES) for k in registered)
    if (details["attempted_rows"]!=attempts or details["unique_large_affine_rank_packing"]!=giant or
            tuple(map(F,details["large_rank_three_endpoints"]))!=(ENDPOINTS if giant else ()) or
            tuple(map(F,details["lower_threshold_scores"]))!=(white.SCORES if registered[0]<N//2 else ())):
        raise ValueError("The recorded scope and uniform native/ideal score counts disagree")
    if 39 not in registered:
        if "original_unit_regression" in details:
            raise ValueError("The k=39 regression is outside the installed threshold family")
        return dict(point_independent_rows=True,registered_thresholds=list(registered))
    observation = reference_slacks(parent,point)
    if "original_unit_regression" in details and conic.canonical(observation)!=conic.canonical(details["original_unit_regression"]):
        raise ValueError("The original-unit witness evaluation did not replay")
    return dict(point_independent_rows=True,registered_thresholds=list(registered),source_observation=observation)
