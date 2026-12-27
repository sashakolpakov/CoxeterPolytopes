"""Packing compatible groups by a directed acyclic network.

A path is obtained from the single partition of the edges at a vertex.
No vertex forest is an input. Two separate flows use the ordinary
counts and the energies of the vertices.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_legs as leg
from . import compact_angular_shared as sh,compact_angular_classes as occ
from . import compact_angular_completion as comp,compact_angular_directions as dr
from . import compact_angular_model as am,compact_angular_groups as gr
from . import compact_angular_images as im,compact_angular_transport as tr
from . import compact_angular_matching as mat,compact_angular_sizes as kind
from . import compact_angular_census as census,compact_angular_common as common
from .compact_distances import Row,O,Z,root
from .compact_angular_model import join,up,down

alg=sh.alg
DESCRIPTION="research/global_formulation/compact_angular_network.md"
summ=gr.sumrow


def active_bits(i):
    while i:
        v=i&-i
        yield v.bit_length()-1
        i^=v


def neighbors(n,items):
    table=[0]*len(items)
    for i,s in enumerate(items):
        for j in range(i,len(items)):
            if sh.accepts(n,s,items[j]):
                table[i]|=1<<j
                table[j]|=1<<i
    return tuple(table)


def use(n,items):
    """Place low-degree types first, then merge equal continuations."""
    K=neighbors(n,items)
    blocks=defaultdict(list)
    for i,q in enumerate(K):
        blocks[items[i][0],q].append(i)
    groups=sorted(blocks.values(),key=lambda I:(K[I[0]].bit_count(),items[I[0]]))
    rep=[r[0] for r in groups]
    ids={items[j]:i for i,H in enumerate(groups) for j in H}
    seen=[]
    for i in rep:
        k=sum(1<<r for r,v in enumerate(rep) if K[i]>>v&1)
        seen.append(k)
    return (tuple(items[j][0] for j in rep),tuple(seen),ids)


def network(n,orders,K):
    """Append a letter in nondecreasing order and intersect neighbor sets."""
    T=len(orders)
    masks=[sum(1<<i for i,s in enumerate(orders) if s<=r) for r in range(n+1)]
    states=[(n,masks[n])]
    ids={states[0]:0}
    steps=[]
    for i,(budget,available) in enumerate(states):
        row={}
        for s in active_bits(available):
            b=budget-orders[s]
            assert b>=0
            rem=available&K[s]&masks[b]&(-1<<s)
            nxt=-1
            if rem:
                nxt=ids.get((b,rem))
                if nxt is None:
                    nxt=len(states)
                    states.append((b,rem))
                    ids[b,rem]=nxt
            row[s]=nxt
        steps.append(row)
    assert len(steps[0])==T
    return tuple(steps)


def arcs(steps):
    return sum(map(len,steps[1:]))


def conditional(n,orders,K,pay):
    """Maximum possible total price at a vertex containing a specified type."""
    @lru_cache(None)
    def best(budget,S):
        answer=0
        for t in active_bits(S):
            if orders[t]<=budget:
                answer=max(answer,pay[t]+best(budget-orders[t],S&K[t]&(-1<<t)))
        return answer
    c=tuple(pay[i]+best(n-a,K[i]) for i,a in enumerate(orders))
    best.cache_clear()
    return tuple(Q(x,y) if x else Z for x,y in zip(pay,c,strict=True))


def prices(n,orders,K):
    if not orders:
        return ()
    vectors=[tuple(1 for a in orders),orders,tuple(a*(a-1)//2 for a in orders)]
    vectors.extend(tuple(int(a==u) for a in orders) for u in sorted(set(orders)))
    fields=sorted({conditional(n,orders,K,r) for r in vectors if any(r)})
    return tuple(v for v in fields if not any(u!=v and all(x>=y for x,y in zip(u,v,strict=True)) for u in fields))


def sums(x):
    return tuple(summ(w[i] for w in x) for i in (0,1))


def cost(p,tag,steps,D):
    """A transition out of the source is the total less all later uses."""
    inbound=defaultdict(list)
    arrivals=defaultdict(list)
    exits=defaultdict(list)
    for j,row in enumerate(steps):
        if j==0:
            continue
        for i,t in row.items():
            y=p.pos("net",tag,j,i)
            inbound[i].append(y)
            arrivals[t].append(y)
            exits[j].append(y)
    first=defaultdict(list)
    lower=[]
    for i,t in steps[0].items():
        used=summ(inbound[i])
        lo,hi=D[i]
        lower.append(lo-used)
        if inbound[i]:
            p.ge(join("net_first",tag,i),hi-used)
        first[t].append(hi-used)
    for j in range(1,len(steps)):
        p.ge(join("net_visit",tag,j),summ(arrivals[j])+summ(first[j])-summ(exits[j]))
    return summ(lower)


def fill(d,tag,steps,items,x):
    j=0
    for i in sorted(items):
        assert j>=0 and i in steps[j]
        if j:
            d[join("net",tag,j,i)]+=x
        j=steps[j][i]


def coverage(n,table):
    """Groups no further than one in g, and all groups of rank at least three."""
    active=sorted(k for k in table if k[2] and alg.rational(k[1],1)<=0)
    large=sorted(k for k in table if k[2] and k[0]>=3)
    signs=defaultdict(list)
    for v in active:
        signs[alg.fingerprint(v[1])].append(v)
    return [(f,signs[f]) for f in sorted(signs)]+[((),large)]


def build(n):
    data=[]
    for f,items in coverage(n,sh.catalog(n)):
        if not items:
            continue
        order,K,ids=use(n,items)
        quotes=prices(n,order,K)
        graph=network(n,order,K) if f else ()
        data.append((f,ids,order,quotes,graph))
    return data


def supplies(p):
    ordinary=defaultdict(lambda:defaultdict(list))
    base=defaultdict(lambda:defaultdict(list))
    rest=defaultdict(list)
    count=Counter()
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        W=dr.images(p,k,U)
        a,A=gr.catalog()[g]
        S=range(a+1)
        for h,star in sh.projected_group(p.n,g,U,P):
            label=sh.signature(g,U,h,star)
            count["observations"]+=1
            for q in range(1,p.n+1):
                y=join("ordinary",k,q)
                if y not in p.V:
                    continue
                c=census.face_count(U,A,S,q,{h})
                ordinary[label][c].append(p.V[y])
                base[label][c].append(p.V[join("baseheight",k,q)]-p.V[y])
            rest[label].append(tuple(summ(row[t] for B,row in W.items() if B and h not in B)
                                     for t in (0,1)))
    contrib={}
    masses={}
    for idx,label in enumerate(sorted(rest,key=lambda s:(s[0],s[1],s[2] or ()))):
        D={c:summ(x) for c,x in ordinary[label].items()}
        B={c:summ(x) for c,x in base[label].items()}
        d,z=summ(D.values()),summ(B.values())
        l,u=sums(rest[label])
        if label[2]:
            m=p.pos("net_mass",idx)
            masses[label]=m
            p.ge(join("net_mass_min",idx),m-d-z-l)
            p.ge(join("net_mass_max",idx),d+z+u-m)
            contrib[label]=(D,B,(m-d,m-d))
        else:
            p.ge(join("net_unavailable",count["removed"]),-d-z-u)
            count["removed"]+=1
    return contrib,count,masses


def add(p,registry):
    p.registry="simultaneous_groups"
    S=registry[2]
    population={c:p.cm[c]-summ(p.pop[c,T][1] for T in V) for c,V in p.classes.items()}
    constraints=defaultdict(list)
    data=build(p.n)
    supply,stats,masses=supplies(p)
    incoming=[[],[]]
    for k,(f,ids,sizes,prices0,steps) in enumerate(data):
        stats["letters"]+=len(sizes)
        stats["signatures"]+=len(ids)
        stats["networks"]+=int(bool(steps))
        groups=defaultdict(list)
        for label,i in ids.items():
            groups[i].append(label)
        D,R=[[] for _ in sizes],[[] for _ in sizes]
        at=defaultdict(list)
        for i,labels in groups.items():
            for tag in labels:
                A,B,E=supply[tag]
                D[i].append(summ(A.values()))
                R[i].append(E)
                for c,y in A.items():
                    at[0,c,i].append(y)
                    at[1,c,i].append(B[c])
        d=list(map(summ,D))
        e=list(map(sums,R))
        cap=[p.obj,p.total-p.obj]
        if steps:
            stats["arcs"]+=arcs(steps)
            stats["states"]+=len(steps)
            cap=[p.pos("net_cap",k,b) for b in (0,1)]
            p.ge(join("net_signature",k),p.V[join("field_sign",S.index(f))]-summ(cap))
            for b,tables in enumerate(([(x,x) for x in d],e)):
                incoming[b].append(cap[b])
                used=cost(p,join(k,b),steps,tables)
                p.ge(join("net_coverage",k,b),cap[b]-used)
        for j,Y in enumerate(prices0):
            for b,row in enumerate([d,[l for l,u in e]]):
                p.ge(join("net_price",k,b,j),cap[b]-summ(a*t for a,t in zip(Y,row,strict=True)))
            for c,m in population.items():
                for b in (0,1):
                    used=summ(a*summ(at[b,c,i]) for i,a in enumerate(Y) if at[b,c,i])
                    if not used:
                        continue
                    q=(m if not b else p.cm[c]-m)
                    if f:
                        # For each sign use a separate local budget. They add up
                        # over disjoint vertex sets at this component count.
                        ref=(b,c,k)
                        if ref not in constraints:
                            v=p.pos("net_local",*ref)
                            constraints[ref]=v
                            constraints[b,c].append(v)
                            constraints[b,"sign",k].append(v)
                        q=constraints[ref]
                    p.ge(join("net_location",k,b,c,j),q-used)
        if steps:
            for b in (0,1):
                p.ge(join("net_combined",k,b),cap[b]-summ(constraints[b,"sign",k]))
    for b in (0,1):
        H=p.obj if not b else p.total-p.obj
        p.ge(join("net_total",b),H-summ(incoming[b]))
        for c,m in population.items():
            local=constraints[b,c]
            if local:
                p.ge(join("net_coverage_by_rank",b,c),(m if not b else p.cm[c]-m)-summ(local))
    stats.update(leg_prices(p,data,masses))
    return data,dict(stats),masses


def make(n,mode):
    p=occ.path.make(n,mode)
    reg=occ.add(p)
    add(p,reg)
    return p


def finish(p):
    P,obj=occ.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+15)
    return P,obj


@lru_cache(100000)
def value(typ,x,high=False):
    """Upper or lower rational value for an increasing function of squared speed."""
    u=leg.enclosure(x)[int(high)]
    assert 0<=u<=1
    if typ=="half":
        v=root(1-u,not high)
        q=(1-v)/(1+v)
    elif typ=="turn":
        q=root(u,high)
    elif typ=="speed":
        q=u
    else:
        assert isinstance(typ,Q) and 0<typ<1
        q=min(typ,u)
    return (up if high else down)(q)


def coefficients(n,key,typ):
    B,M,E=leg.observation(key)
    g=key[1]
    size=n-len(M)-len(E)
    own=sum((value(typ,t) for T,i,t in M),Z)
    middle=Z
    give=defaultdict(Q)
    for T,i,D in E:
        G,_=leg.profile(D)
        t=alg.sub(alg.ONE,alg.div(G,g))
        middle+=value(typ,t)
        _,escape=leg.bound(n,D)
        if leg.compare(escape,t)>0:
            complement=1-leg.enclosure(t)[1]
            assert complement>0
            give[D]+=up((value(typ,escape,True)-value(typ,t))/complement)
    low,high=leg.bound(n,B)
    return own,middle,size*value(typ,low),size*value(typ,high),dict(give)


def weights(n,data,available):
    """Each pack of prices sums to at most one at a single vertex."""
    yield "rank",{s:Q(s[0],n) for s in available}
    near,large={},{}
    for f,ids,sizes,quotes,steps in data:
        target=near if f else large
        # This uses just the first quote and keeps the order deterministic.
        chosen=max(quotes,key=lambda r:sum(x*a for x,a in zip(r,sizes,strict=True)))
        for s,i in ids.items():
            if s in available and chosen[i]:
                target[s]=chosen[i]
    yield "near",near
    yield "large",large


def leg_prices(p,data,masses):
    """If a short exterior length does not occur, charge its cost at the first end.
    Otherwise an allowed return at the other end must pay for the difference.
    """
    p.registry="leg_charges"
    n=p.n
    table,absent=leg.states(n)
    good=sorted(k for k in masses if k not in set(absent))
    p.ge("leg_excluded",-summ(masses[s] for s in absent if s in masses))
    basic={key:[] for key in ("speed","axis","turn")}
    away=[]
    for c,T in p.pop:
        for i in range(T[1]):
            for key in basic:
                basic[key].append(p.V[join(key,c,T,i)])
            away.append((n-T[1])*p.V[join("speed",c,T,i)])
    budgets={k:summ(v) for k,v in basic.items()}
    specific=summ(away)
    stats=Counter(available=len(good),forbidden=len(absent),bases=len(table))
    packs=list(weights(n,data,good))
    for it,typ in enumerate(("speed","half","turn",Q(1,3),Q(1,2))):
        columns={s:coefficients(n,s,typ) for s in good}
        cap=budgets[{"speed":"speed","half":"axis","turn":"turn"}.get(typ,"speed")]
        if isinstance(typ,Q):
            # Remove the compulsory excess on every observed marked edge.
            surplus=[]
            for s in good:
                B,M,E=leg.observation(s)
                y=sum((max(Z,value("speed",u)-typ) for T,i,u in M),Z)
                if y:
                    surplus.append(y*masses[s])
            cap-=summ(surplus)
        plans=[(k,price,cap,False) for k,price in packs]
        if typ=="speed":
            plans.append(("outside",{s:s[0] for s in good},specific,True))
        for name,price,budget,outside in plans:
            zero=defaultdict(Q)
            demand=[]
            improvement=[]
            returns=[]
            for s,r in price.items():
                B,M,E=leg.observation(s)
                own,mid,lo,hi,give=columns[s]
                if len(M)+len(E)<n:
                    zero[B]=max(zero[B],r)
                base=Z if outside else own+mid
                demand.append((base+lo)*r*masses[s])
                improvement.append((hi-lo)*r*masses[s])
            for s,(_,_,_,_,give) in columns.items():
                charge=sum((zero.get(B,Z)*cost for B,cost in give.items()),Z)
                if charge:
                    returns.append(charge*masses[s])
            remaining=budget-summ(demand)
            p.ge(join("leg_minimum",it,name),remaining)
            p.ge(join("leg_return",it,name),remaining-summ(improvement)+summ(returns))
            stats["prices"]+=2
    return dict(stats)

def measure(fixture,p,F,d,data,masses):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    marks=defaultdict(list)
    index={(g,U):P for g,U,P in comp.completions(8)}
    for g,U,S,R in comp.measured_sides(G,V):
        for h,star in sh.projected_group(8,g,U,index[g,U]):
            s=sh.signature(g,U,h,star)
            assert s[2]
            w,=[j for j,J in enumerate(V) if set(J)==(set(S)|set(R))-{S[h]}]
            marks[w].append(s)
            variable,=masses[s]
            H=dot(z,rays[w])
            d[variable]+=H*H/norms[w]
    count=Counter()
    for w,items in marks.items():
        c=len(am.match_components(V[w],G,sh.ex.components(8)))
        H=dot(z,rays[w])
        m=H*H/norms[w]
        seen=set()
        for k,(f,ids,sizes,prices0,steps) in enumerate(data):
            selected=sorted(ids[t] for t in items if t in ids)
            if not selected:
                continue
            assert sum(sizes[i] for i in selected)<=p.n
            assert all(sum((Y[i] for i in selected),Z)<=1 for Y in prices0)
            count["priced_vertices"]+=1
            count["priced_occurrences"]+=len(selected)
            if not steps:
                continue
            seen.add(f)
            count["nonempty_paths"]+=1
            count["later_steps"]+=len(selected)-1
            for b,y in enumerate((delta,m-delta)):
                d[join("net_cap",k,b)]+=y
                name=join("net_local",b,c,k)
                if name in p.V:
                    d[name]+=y
                fill(d,join(k,b),steps,selected,y)
        assert len(seen)<=1
    return dict(count)


def symbolic():
    # One incompatible pair, repetition allowed on the last letter only.
    sizes=(2,3,4)
    K=(2,5,6)
    G=network(10,sizes,K)
    for path in ([0],[0,1],[1,2],[2,2]):
        j=0
        for i in path:
            j=G[j][i]
        for r in prices(10,sizes,K):
            assert sum(r[t] for t in path)<=1
    assert 0 not in G[G[0][0]] and 2 not in G[G[0][0]]
    assert 2 in G[G[0][2]]
    return dict(size_and_neighbor_controls=4)

def measured_control(fixture):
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
    data,stats["network"],masses=add(p,registry)
    stats["net_measured"]=measure(Replay,p,F,d,data,masses)
    stats["net_symbolic"]=symbolic()
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
