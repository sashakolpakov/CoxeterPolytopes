"""Price two-ideal length ratios with exact populations of a verified point.

F is its positive spherical type support except H/I. I is its positive
affine type support. Form all products of two squared kernel-label ratios
coming from I (the set is reciprocal). Any two-ideal triangle which lacks
an allowed ratio must have a varying ideal type outside I; count all its
eligible varying corners there. Count every finite pair incident to a
type outside F permissively at its occurrence, with right counts using
cross-component pairs only. These payments keep the row valid outside the
source support, including arbitrary dihedral labels.

For a tag t in F, compatible partners from u in F contribute W(t,u),
the number of compatible ordered wall pairs across two occurrences.
Maximize the sum of W over other types by an exact integer unbounded
knapsack of capacity n-r_t. Zero-reward rank fillers allow any outside
components. Divide by two when summing oriented known-known incidences;
within-component pairs are counted directly.

The second price fixes the actual largest type t and second rank s in
each existing population state. The second item has rank s; all following
items have rank <=s. Its type and any residual types outside F may give
zero reward since their incident pairs are already charged externally.
The largest tag has a conditional partner bound. For a tagged remaining
u there is one possible partner t; all its other known partners pack in
n-r_t-r_u nodes with ranks <=s. Half of these oriented per-occurrence
bounds plus optional within-component payments are again maximized in
the same conditional integer packing. This bounds the total known-known
payments of each whole forest in the state. An inactive top state can
conservatively receive the whole pair capacity since its mass at this
point is zero. No retained vertex forest list or global realization
assumption enters either price.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations

from . import conic, cycle_finite_endpoints as ends, shared_mixed_edges
from . import surviving_rank_population as top, triangle_affine_mark_ratios as ratio
from .cusp_height_pricing import _checked_point
from .moments import Program


N=57
SOURCES=(*ratio.SOURCES,"research/global_formulation/triangle_ratio_pricing.py",
         "research/global_formulation/cusp_height_pricing.py")
BANK="support_priced_triangle_ratios"


def _digest(value):
    return conic.digest_bytes(conic.canonical(value))


def _labels(types):
    return [[kind,r] for kind,r in sorted(types)]


def _gate(types):
    local=set()
    for t in types:
        k=ratio._kernel_squares(*t)
        local.update(a/b for a in k for b in k)
    return frozenset(a/b for a in local for b in local)


def _packing(capacity,offers):
    """Allow zero-reward fillers: the other types need not fill the rank."""
    best=[F(0)]*(capacity+1)
    for q in range(1,capacity+1):
        best[q]=max([best[q-1],*(w+best[q-d] for d,w in offers.items() if d<=q)])
    return best


def _force_second(r,s,second,other):
    if s==0:
        return F(0)
    return second.get(s,0)+_packing(N-r-s,other)[-1]


def _rank_offers(types,cap,cost):
    offers={}
    for u in types:
        d=u[1]
        if d<=cap:
            offers[d]=max(offers.get(d,0),cost(u))
    return offers


def _finite_prices(known,gate,states):
    hist={t:Counter(ratio._diagonal(*t)) for t in known}
    @cache
    def cross(t,u):
        if t not in hist or u not in hist:
            return 0
        return sum(na*nb for a,na in hist[t].items() for b,nb in hist[u].items() if a/b in gate)
    @cache
    def partner(t,cap,limit):
        return _packing(cap,_rank_offers(known,limit,lambda u:cross(t,u)))[-1]
    within={t:sum(a/b in gate for a,b in combinations(ratio._diagonal(*t),2)) for t in known}
    useful={t:F(partner(t,N-t[1],N-t[1]),2) for t in known}
    conditional={}
    for kind,r,s in states:
        t=kind,r
        children=_rank_offers(known,s,lambda u:cross(t,u))
        top_part=_force_second(r,s,children,children)/2
        for right in (False,True):
            def weight(u):
                residual=N-r-u[1]
                return (0 if right else within[u])+F(cross(t,u)+partner(u,residual,s),2)
            other=_rank_offers(known,s,weight)
            remainder=_force_second(r,s,other,other)
            conditional[t,s,right]=top_part+remainder+(0 if right else within.get(t,0))
    return within,useful,conditional


def _state_name(kind,r,s):
    return f"top_finite_{kind}{r}_second_{s}"


def _prices(parent,point):
    finite,ideal,sf,si=shared_mixed_edges._populations(parent)
    if any(point[v]<0 for v in (*finite.values(),*ideal.values())):
        raise ValueError("A certified component population is negative")
    known=frozenset(t for t,v in finite.items() if point[v]>0 and t[0] not in ratio.UNCERTAIN)
    good=frozenset(t for t,v in ideal.items() if point[v]>0)
    states=top._states(finite)
    active=tuple(state for state in states if point[_state_name(*state)]>0)
    gate=_gate(good)
    inside,orient,conditional=_finite_prices(known,gate,active)
    sources=({}, {})
    for t,v in ideal.items():
        if t not in good:
            for form,c in zip(sources,ratio._exception_counts(*t),strict=True):
                if c:
                    form[v]=si*c/(N*(t[1]+1))
    all_demand={"triangles_with_2_ideals":F(-1)}
    right_demand=conic.form(triangle_right_corner=-1,triangles_with_0_ideals=1,triangles_with_1_ideals=1)
    for r in ends.RANKS:
        right_demand[f"long_cycle_{r}_one_ideal_no_right"]=F(-1)
    forms={}
    for right,demand,source in zip((False,True),(all_demand,right_demand),sources,strict=True):
        base=conic.plus(demand,source)
        for t,v in finite.items():
            if t not in known:
                r=t[1]
                cost=r*(N-r)+(0 if right else r*(r-1)//2)
                if cost:
                    base[v]=sf*cost/N**3
        marginal=dict(base)
        for t in known:
            cost=orient[t]+(0 if right else inside[t])
            if cost:
                marginal[finite[t]]=sf*cost/N**3
        name="right" if right else "all"
        forms["support_ratio_"+name+"_marginals"]=marginal
        ranked=dict(base)
        for kind,r,s in states:
            # All pairs, or all possible cross pairs after deducting at
            # least the two known component interiors, is safe off-support.
            outside=N*(N-1)//2-(r*(r-1)//2+s*(s-1)//2 if right else 0)
            cost=conditional.get(((kind,r),s,right),outside)
            if cost:
                ranked[_state_name(kind,r,s)]=sf*cost/N**3
        forms["support_ratio_"+name+"_top_two_ranks"]=ranked
    info=dict(known_finite_support=_labels(known),varying_affine_support=_labels(good),
              affine_squared_ratio_gate=sorted(gate),active_top_states=[list(t) for t in active])
    return forms,info


def _record(parent,point):
    forms,info=_prices(parent,point)
    slacks={name:conic.value(row,point) for name,row in forms.items()}
    selected=[name for name,value in slacks.items() if value<0]
    return forms,dict(**info,parent_sha256=_digest(parent),source_point_sha256=_digest(point),
        original_unit_slacks=slacks,row_sha256={n:_digest(row) for n,row in forms.items()},
        selected_rows=selected,added_scalar_rows=len(selected),added_variables=0,
        status=("EXACT_SUPPORT_RATIO_PRICE_VIOLATED" if selected else "NO_VIOLATED_SUPPORT_RATIO_PRICE"),
        accepted_bounds_changed=False)


def extend(parent,point):
    meta=parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"])!=(N,N) or top.BANK not in meta or BANK in meta:
        raise ValueError("Expected the fixed-57 largest-component population model")
    point=_checked_point(parent,point)
    forms,details=_record(parent,point)
    if not details["selected_rows"]:
        return parent,details
    p=Program()
    for name in details["selected_rows"]:
        p.ge(name,forms[name])
    details["added_scalar_rows"]=len(p.blocks)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(meta,**{BANK:details})),details


def verify_pricing(parent,point,details):
    point=_checked_point(parent,point)
    forms,expected=_record(parent,point)
    p=Program()
    for name in expected["selected_rows"]:
        p.ge(name,forms[name])
    expected["added_scalar_rows"]=len(p.blocks)
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("The exact support, rows, source slacks or separation decision did not replay")
    return dict(exact_source_slacks_verified=True,all_violated_rows_only=True,
                priced_rows=len(forms),added_rows=len(p.blocks))


def local_checks():
    if _packing(5,{2:3,3:1})!=[0,0,3,3,6,6]:
        raise ValueError("An inactive rank filler or unbounded repeated partner was lost")
    if _force_second(50,3,{3:4},{1:1,2:3,3:4})!=10:
        raise ValueError("The largest component's mandatory second rank was lost")
    kinds=frozenset({("A",1),("A",6),("D",17),("A",17),("D",19),("A",57)})
    aff=frozenset({("D",16),("A",56)})
    gate=_gate(aff)
    if gate!={F(4)**i for i in range(-2,3)}:
        raise ValueError("The point-dependent affine gate has changed")
    forests=(
        [("A",57)],[("D",17),("A",17),("D",17),("A",6)],
        [("D",19),("D",17),("A",17),("H",4)],
        [("H",4)]*14+[("A",1)], [("D",19)]*3, [("A",1)]*57)
    states=[(*f[0],f[1][1] if len(f)>1 else 0) for f in forests]
    inside,bound,cond=_finite_prices(kinds,gate,states)
    for f,state in zip(forests,states,strict=True):
        if sum(r for _,r in f)!=N or f!=sorted(f,key=lambda t:-t[1]):
            raise ValueError("The top-state fixture is not a sorted full rank partition")
        actual_same=actual_cross=0
        for i,t in enumerate(f):
            if t not in kinds:
                continue
            a=ratio._diagonal(*t)
            actual_same+=sum(x/y in gate for x,y in combinations(a,2))
            for u in f[:i]:
                if u in kinds:
                    actual_cross+=sum(x/y in gate for x in a for y in ratio._diagonal(*u))
        if sum(bound[t] for t in f if t in kinds)<actual_cross:
            raise ValueError("Two oriented tag bounds missed an unordered interior-support pair")
        if sum(inside[t] for t in f if t in kinds)!=actual_same:
            raise ValueError("Wrong same-component ratio count")
        t=state[:2]
        if (cond[t,state[2],True]<actual_cross or
                cond[t,state[2],False]<actual_cross+actual_same):
            raise ValueError("A conditional top state missed known pair mass")
        if len(f)==1 and cond[t,state[2],False]!=actual_same:
            raise ValueError("The single-component top state should be exact")
    return dict(typed_forest_controls=len(forests),unknown_positive_top_type_allowed=True,
                exact_source_support_gate_verified=True,partial_rank_fill_verified=True,
                conditional_second_rank_packing_verified=True)
