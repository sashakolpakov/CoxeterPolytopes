"""Match the missing regular unit on a quadrilateral across its supporting walls.

The inherited finite-eight / ideal-five theorem gives >=1 unit including
cross-component half-weights on every quadrilateral; its coarser distance-nine
rule gives >=1 without these half-weights. Regular and coarse indicators are
binary, and regular implies coarse. An actual quad with no regular unit has a
coarse-only corner. Choose one such corner and assign its unit among the
coupon corners of that same quad up to their available half-weights.

The n-2 containing walls W are identical at both chosen corners. At the
coupon end a marked component T is one of the complete target types, and W
contains all connected components of T minus its designated node as WHOLE
labelled components. At the coarse-only end erase both nodes of its varying
component S; every resulting component is likewise whole in W. At an ideal
end the remaining cusp factors contribute their spherical one-node deletions.
The rank not used by S after deleting the marks is n - order(S), for finite
and ideal ends alike. Missing target pieces must fit in that rank. Ignoring
their other restrictions gives a necessary host test valid for every corner.

When any known white component has rank >17, it must be a spectator at the
coupon end: the two marked components there have ranks <=17 and <=5. For
each such spectator of rank r, the entire coupon weight at its vertex is
bounded by the largest possible coupon weight in remaining rank n-r. Counting
all eligible spectators gives an upper bound even when there are several.
Flows here count selected units per two-face; they compete for physical
coarse-only pairs and for physical coupons. No vertex forests are enumerated.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from . import conic, coarse_face_capacity as coarse, coupon_rank_population as coupon
from . import data, polygon_vertex_status as status, quad_local_cover as cover
from . import quad_shared_wall_cuts as colors, shared_mixed_edges as mixed, supporting_counts
from .moments import Program

N = 57
BANK = "shared_quad_coupon"
SOURCES = tuple(sorted(set((*coupon.SOURCES,*colors.SOURCES,*cover.SOURCES,
    "research/global_formulation/coupon_rank_population.py","research/global_formulation/quad_shared_wall_cuts.py",
    "research/global_formulation/quad_local_cover.py","research/global_formulation/polygon_vertex_status.py",
    "research/global_formulation/supporting_counts.py"))))


def _pieces(graph,deleted):
    remaining = set(range(len(graph)))-set(deleted)
    pieces = []
    while remaining:
        root = remaining.pop()
        todo, seen = [root],{root}
        while todo:
            nxt = remaining.intersection(graph[todo.pop()])
            todo.extend(nxt)
            seen.update(nxt)
            remaining.difference_update(nxt)
        pieces.append((supporting_counts.family(graph,seen),len(seen)))
    return tuple(sorted(pieces))


@cache
def _profiles():
    table = {}
    for key in mixed._types(False):
        k,r = key
        if not cover._coupon_nodes(k,r):
            continue
        graph=supporting_counts.labelled_graph(k,r)
        if k=="D":
            center, = [i for i,row in enumerate(graph) if len(row)==3]
            marks=[center,*[i for i in graph[center] if len(graph[i])==1]]
        else:
            marks=[5,11] if r==17 else [r//2]
        if len(marks)!=cover._coupon_nodes(k,r):
            raise ValueError("Unexpected finite-eight coupon marks")
        table[key]=tuple(set(_pieces(graph,[i]) for i in marks))
    return dict(sorted(table.items()))


@cache
def _compatible(signature,room):
    result=0
    have=Counter(signature)
    for i,profiles in enumerate(_profiles().values()):
        for need in profiles:
            deficit=Counter(need)-have
            if sum(rank*count for (_,rank),count in deficit.items())<=room:
                result |= 1<<i
                break
    return result


@cache
def _counts(kind,r,affine):
    graph=supporting_counts.labelled_graph(kind,r,affine)
    order=len(graph)
    distances=[coarse._distances(graph,a) for a in range(order)]
    small=cover._small_paid(kind,order) if affine and order<=17 else ()
    features=[i for i,row in enumerate(graph) if len(row)>=3 or any(m!=3 for m in row.values())]
    near=[any(d[i]<=5 for i in features) for d in distances] if affine else ()
    result=Counter()
    for a,b in combinations(range(order),2):
        d=distances[a][b]
        if order>17 and d>9:
            continue
        if affine:
            regular=(a,b) in small if order<=17 else d<=5 or near[a] or near[b]
        else:
            regular=order<=17 or d<=8 or (d==9 and min(len(graph[a]),len(graph[b]))==1)
        if not regular:
            pieces=_pieces(graph,[a,b])
            mask=_compatible(pieces,N-order)
            large=any(rank>17 for _,rank in pieces)
            result[mask,large]+=1
    if affine:
        expected=sum(row[1] for row in colors._native_counts(kind,r))//2
    else:
        expected=cover._finite_lost(kind,r)
    if sum(result.values())!=expected:
        raise ValueError("Coarse-only native census differs from the registered payment tables")
    return result


@cache
def _coupon_cap(room):
    # s small marked nodes can always be overestimated by s rank-one factors.
    best=[0]*(room+1)
    for d in range(1,room+1):
        best[d]=max([best[d-1],*[best[d-r]+cover._coupon_nodes(k,r)
                                for k,r in _profiles() if r<=d]])
    return max(F(s*best[room-s],2) for s in range(room+1))


def extend(parent):
    finite,ideal,sf,si=mixed._populations(parent)
    if status.BANK not in parent["metadata"]["moment_coordinates"] or BANK in parent["metadata"]:
        raise ValueError("Expected the registered polygon status populations")
    supplies=defaultdict(dict)
    for affine,types,scale in ((False,finite,sf),(True,ideal,si)):
        for (k,r),slot in types.items():
            unit=scale/(N*(r+1)) if affine else scale/N**3
            for (mask,large),count in _counts(k,r,affine).items():
                if mask:
                    supplies[affine,mask,large][slot]=count*unit
    p=Program()
    added=[]
    def flow(name):
        added.append(name)
        variable={name:F(1)}
        p.ge(name+"_nonnegative",variable)
        return variable
    def neg_sum(terms):
        return conic.times(-1,conic.plus(*terms))
    targets=list(_profiles())
    by_end=defaultdict(list)
    by_target=defaultdict(list)
    high=[]
    for (affine,mask,large),supply in sorted(supplies.items()):
        outgoing=[]
        for i,key in enumerate(targets):
            if not mask&(1<<i):
                continue
            value=flow(f"{BANK}_pair_{int(affine)}_{mask}_{int(large)}_{i}")
            outgoing.append(value)
            by_end[affine].append(value)
            by_target[key].append(value)
            if large:
                high.append(value)
        p.ge(f"{BANK}_available_{int(affine)}_{mask}_{int(large)}",conic.plus(supply,neg_sum(outgoing)))
    products,_=coupon._products(parent,finite,sf)
    for key,supply in products.items():
        p.ge(f"{BANK}_target_{key[0]}{key[1]}",conic.plus(
            conic.times(F(cover._coupon_nodes(*key),2),supply),neg_sum(by_target[key])))
    high_supply={slot:sf*_coupon_cap(N-r)/N**3 for (_,r),slot in finite.items()
                 if r>17 and _coupon_cap(N-r)}
    p.ge(BANK+"_large_white_at_coupon",conic.plus(high_supply,neg_sum(high)))
    # This projection exposes the deficit in original coordinates before
    # solving for the distribution of missing units.
    finite_quad={status._role_name("quad",0,0,"finite"):F(1),
                 status._class_name("quad",0,0):F(-1)}
    low_finite=[s for (affine,_,large),s in supplies.items() if not affine and not large]
    p.ge(BANK+"_finite_quad_low_or_spectator",conic.plus(finite_quad,high_supply,*low_finite))
    consumed=defaultdict(list)
    for j,m in status.QUADS:
        count={status._class_name("quad",j,m):F(1)}
        regular,uses=[],[]
        for affine,present,role in ((False,j<4,"finite"),(True,j>0,"ideal")):
            if present:
                regular.append({status._role_name("quad",j,m,role):F(1)})
                if j<4:
                    value=flow(f"{BANK}_quad_{j}_{m}_{role}")
                    uses.append(value)
                    consumed[affine].append(value)
                    extra=status._role_name("quad",j,m,"coarse_extra_"+role)
                    p.ge(f"{BANK}_extra_{j}_{m}_{role}",conic.plus({extra:F(1)},neg_sum([value])))
        if j<4:
            pay=status._role_name("quad",j,m,"coupon")
            p.ge(f"{BANK}_coupon_{j}_{m}",conic.plus({pay:F(1)},neg_sum(uses)))
        p.ge(f"{BANK}_face_{j}_{m}",conic.plus(*regular,*uses,conic.times(-1,count)))
    for affine in (False,True):
        p.eq(f"{BANK}_shared_{int(affine)}",conic.plus(*consumed[affine],neg_sum(by_end[affine])))
    meta=parent["metadata"]
    if set(added)&set(parent["variables"]):
        raise ValueError("Duplicate payment allocation coordinate")
    details=dict(n=N,added_variables=len(added),source_buckets=len(supplies),targets=targets,
                 added_rows=len(p.blocks),added_equations=len(p.equations))
    changed=dict(meta,equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in added]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},**{BANK:details})
    return conic.model([*parent["variables"],*added],[*parent["blocks"],*p.blocks],[*parent["equations"],*p.equations],changed),details


def local_checks():
    profiles=_profiles()
    for i,((_,r),options) in enumerate(profiles.items()):
        for signature in options:
            assert sum(d for _,d in signature)==r-1
            assert _compatible(signature,0)&(1<<i)
    assert profiles["A",17]==((("A",5),("A",11)),)
    # Removing a distance-nine nonleaf pair in full D57 cannot leave
    # both A5 and A11 as whole components, and leaves a large spectator.
    full=_counts("D",57,False)
    i=list(profiles).index(("A",17))
    assert sum(full.values())==45 and all(large and not (mask&(1<<i)) for mask,large in full)
    assert _coupon_cap(0)==0 and _coupon_cap(12)==F(3,2)
    cases=sum(len(_counts(k,r,a)) for a in (False,True) for k,r in mixed._types(a))
    return dict(target_types=len(profiles),type_bucket_pairs=cases,full_D57_extra_pairs=45,
                full_D57_cannot_use_A17=True,large_spectator_rank_budget_checked=True)
