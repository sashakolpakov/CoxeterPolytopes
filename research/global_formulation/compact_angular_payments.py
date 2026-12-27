"""Assign a price to unknown edge lengths using single groups and their intersections.

No new observation variables are needed. Each occurrence belongs to the
two domains where applicable, with the single shared moments of the parent.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product,combinations_with_replacement
from . import compact_angular_margins as paired,compact_angular_slope as slope
from . import compact_angular_crossings as crs,compact_angular_balances as bal
from . import compact_angular_network as net,compact_angular_legs as leg
from . import compact_angular_groups as gr,compact_angular_sizes as kind
from . import compact_angular_matching as mat,compact_angular_transport as tr
from . import compact_angular_directions as dr,compact_angular_images as im
from .compact_distances import O,Z,HALF,root,Row
from .compact_angular_model import join,down,up

DESCRIPTION="research/global_formulation/compact_angular_payments.md"
summ=gr.sumrow


@lru_cache(90000)
def value(f,u):
    """Price at the lower bound u for a squared speed."""
    assert 0<=u<1
    if f=="speed":
        return down(u)
    if isinstance(f,Q):
        return down(min(u,f))
    if f=="turn":
        return down(root(u))
    z=root(1-u,True)
    if f=="half":
        return down((1-z)/(1+z))
    if f=="distance":
        return down((1/z-1)/2)
    raise ValueError(f)


def totals(p,obs):
    cap={f:summ(p.V[join(name,c,T,i)] for c,T in p.pop for i in range(T[1]))
         for f,name in (("speed","speed"),("turn","turn"),("half","axis"))}
    cap["distance"]=cap["half"]
    for f in (Q(1,4),Q(1,2),Q(3,4)):
        def charge(s):
            return sum((max(Z,leg.enclosure(u)[0]-f) for _,_,u in leg.observation(s)[1]),Z)
        cap[f]=cap["speed"]-summ(down(charge(s))*w for s,(_,d,b,w) in obs.items())
    return cap


def pairs(n,rows):
    adj=defaultdict(set)
    for s,t,R,m in rows:
        adj[s].add(t)
        adj[t].add(s)
    for s in sorted(adj):
        for t in sorted(adj[s]):
            if s>t:
                continue
            for u in adj[s]&adj[t]:
                if u>=t and s[0]+t[0]+u[0]<=n:
                    yield ((s,t),(s,u),(t,u)),(s,t,u)


def penalties(rows,triples,one,two):
    """Enforce the three pair bound, including self-pairs of repeated types."""
    high=defaultdict(Q)
    for record in rows:
        key=record[:2]
        high[key]=max(high[key],two[record])
    charges=defaultdict(Q)
    equations=[]
    for X,V in triples:
        r=sum(high[i] for i in X)-sum(one[i] for i in V)
        if r>0:
            equations.append((X,r))
            for a in X:
                charges[a]=max(charges[a],r/3)
    yield "equal",dict(charges)
    # Lower a charge when the other two prices already cover the demand.
    touch=defaultdict(list)
    for X,r in equations:
        for k in set(X):
            touch[k].append((X,r))
    for label,L in [("few",sorted(touch,key=lambda k:(len(touch[k]),k))),
                    ("many",sorted(touch,key=lambda k:(-len(touch[k]),k)))]:
        q=dict(charges)
        for k in L:
            q[k]=max(Z,max((r-sum(q[x] for x in X if x!=k))/X.count(k)
                           for X,r in touch[k]))
        assert all(sum(q[k] for k in X)>=r for X,r in equations)
        if q!=charges:
            yield label,q


def residual(n,r):
    return tuple((k,u) for j,k,u,_ in slope.facts(n,r))


def bill(p,key,tables,obs,cap):
    I,rows,_=tables[key]
    S=slope.S
    n=p.n
    facts1={s:residual(n,slope.single(s)) for s in sorted(I)}
    facts2={r:residual(n,r) for r in rows}
    def valid(L):
        return all(u<S for k,u in L)
    gone1={s for s in I if not valid(facts1[s])}
    gone2={r for r in rows if not valid(facts2[r]) or set(r[:2])&gone1}
    p.ge(join("slope_forbidden",key),-summ(obs[s][-1] for s in sorted(gone1))
                  -summ(rows[r][2] for r in sorted(gone2)))
    active=[s for s in sorted(I) if s not in gone1]
    records=[r for r in rows if r not in gone2]
    trips=list(pairs(n,records))
    stats=Counter(removed_groups=len(gone1),removed_profiles=len(gone2),triple_prices=len(trips))
    for j,(f,c) in enumerate(cap.items()):
        d=f=="distance"
        def base(facts):
            return sum((k*value(f,Q(t*t,S*S)) for k,t in facts),Z)
        own={s:sum((value(f,leg.enclosure(u)[0]) for _,_,u in leg.observation(s)[1]),Z)
             for s in active}
        one={s:base(facts1[s]) for s in active}
        two={r:base(facts2[r]) for r in records}
        first=summ((own[s]+one[s])*obs[s][1 if d else 3] for s in active)
        seen=[]
        for variant,R in penalties(records,trips,one,two):
            if R in seen:
                continue
            seen.append(R)
            cost=summ((two[r]-R.get(r[:2],Z)-one[r[0]]-one[r[1]])*rows[r][0 if d else 2]
                      for r in records)
            p.ge(join("third_prices",key,j,variant),c-first-cost)
            stats["prices"]+=1
    return dict(stats)


def add(p,masses,tables):
    p.registry="residual_lengths"
    obs=crs.observations(p,masses)
    cap=totals(p,obs)
    return {k:bill(p,k,tables,obs,cap) for k in tables}


def extra_projection(Replay,p,F,d):
    # A local wedge obtained by adding one orthogonal half-space.
    # Only the old pairs and their reversible steps are being tested.
    _,_,dot,walls,G,V,rays,norms,actual=Replay.example()
    z=next(iter(actual.values()))[1]
    e=F(1)
    delta=-dot(z,z)
    while (delta-e*e).sign()<=0:
        e/=2
    # Extra normal of squared length two would require sqrt(2),
    # so use a unit normal for the extra wall.
    z1=[*z,-e]
    extra=[F(0)]*len(z)+[F(1)]
    def product0(v,w):
        return dot(v[:-1],w[:-1])+v[-1]*w[-1]
    assert all(product0(extra,[*w,F(0)])==0 for w in walls)
    f=-product0(z1,extra)
    a=-product0(z1,z1)
    assert f.sign()>0 and a.sign()>0 and a+f*f==delta
    cols={k:d.get(k,F(0)) for k in p.V if k.startswith("profile_")}
    changes=0
    for key in list(cols):
        if key.startswith("profile_ordinary_"):
            # All measured pairs in this fixture touch every old component.
            b=key.replace("profile_ordinary_","profile_base_")
            assert cols[b]==cols[key]
            k=cols[key]/delta
            cols[key]=a*k
            cols[b]=(a+f*f)*k
            changes+=int((cols[b]-cols[key]).sign()>0)
    tested=0
    for block in p.B:
        if not block["name"].startswith(("profile_common_","profile_positive_",
                "profile_height_ratio_","profile_distance_")):
            continue
        [[row]]=block["entries"]
        assert paired.am.element_value(row,cols,F).sign()>=0
        tested+=1
    assert tested and changes
    return dict(local_wedge_only=True,changed_classes=changes,inequalities=tested)


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    bal.add(p,masses)
    crs.add(p,masses)
    tables,counts=paired.add(p,masses)
    add(p,masses,tables)
    return p


def finish(p):
    P,obj=paired.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+22)
    return P,obj

def measured_control(fixture):
    occ=net.occ
    path=occ.path
    quad=path.quad
    speed,census=quad.speed,quad.census
    transport=tr
    matching=mat
    side=kind.side
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    sample=fixture.example()
    p,F,d,total,stats=side.measurements(Replay)
    matching.pol.add(p)
    matching.turn.measure(Replay,p,F,d)
    matching.table(p)
    order={k:i for i,k in enumerate(matching.ex.template_list())}
    for k,t,z,x,y in matching.ex.measurement(sample,fixture):
        tag=matching.name(order[k],*t)
        for label,v in zip(("cellz","cellx","celly"),(z,x,y),strict=True):
            d[label+"_"+tag]+=v
    capacity=kind.add(p)
    stats["sizes"]=kind.measure(Replay,p,d,capacity)
    assert stats["sizes"]["corners"]==1148
    speed.add(p)
    stats['tangents']=speed.measure(Replay,p,F,d)
    assert stats['tangents']['corners']==1148
    index=im.add(p)
    stats['images']=im.measure(Replay,p,d,index)
    stats['domain']=quad.census.add(p,index)
    stats['census']=quad.census.measure(Replay,p,F,d,index)
    stats['pairs']=transport.add(p)
    stats['directions']=dr.add(p)
    stats['measurements']=dr.point_checks(Replay)
    stats['moments']=quad.mixed.add(p)
    stats['moments_measured']=quad.mixed.measure(Replay,p,F,d)
    stats['quad']=quad.add(p)
    stats['quad_measured']=quad.measure(Replay,p,F,d)
    stats['separators']=path.add(p)
    stats['separators_measured']=path.measure(Replay,p,F,d)
    stats['symbols']=path.symbolic()
    registry=occ.add(p)
    stats['packing']=registry[0]
    stats['packing_measured']=occ.measure(Replay,p,F,d,registry)
    data,stats["network"],masses=net.add(p,registry)
    stats["net_measured"]=net.measure(Replay,p,F,d,data,masses)
    stats["net_symbolic"]=net.symbolic()
    stats["balance"],(base,areas)=bal.add(p,masses)
    stats["rectangles"]=bal.measure_rectangles(Replay,F,d,areas)
    stats["section_measured"]=bal.measure_speeds(Replay,p,F,d,base)
    stats["finite_symbolic"]=bal.symbolic(F)
    rates,stats["crossings"]=crs.add(p,masses)
    stats["crossings_measured"]=crs.measure(Replay,p,F,d,rates)
    tables,stats["profiles"]=paired.add(p,masses)
    stats["profiles_measured"]=paired.measure(Replay,p,F,d,tables)
    stats["price_checks"]=add(p,masses,tables)
    stats["one_untouched"]=extra_projection(Replay,p,F,d)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
