"""Charge every marked direction and its crossings to the same vertex.

The section prices are checked for every admissible partner. The
conditional prices on groups use intersections of sets of neighbors.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter,defaultdict
from . import compact_angular_network as net,compact_angular_balances as bal
from . import compact_angular_continuation as carry,compact_angular_pairs as pair
from . import compact_angular_shared as sh,compact_angular_legs as leg
from . import compact_angular_slots as slot,compact_angular_conjugates as alg
from . import compact_angular_model as am,compact_angular_groups as gr
from . import compact_angular_matching as mat,compact_angular_transport as tr
from . import compact_angular_extension as ex,compact_angular_images as im
from . import compact_angular_census as census,compact_angular_sizes as kind
from . import compact_angular_directions as dr
from .compact_distances import O,Z,Row,HALF
from .compact_angular_model import join,down,up

DESCRIPTION="research/global_formulation/compact_angular_crossings.md"
summ=gr.sumrow
comp=net.comp


def observations(p,masses):
    """Read only the two common weights and the vertex mass of the parent."""
    rows=defaultdict(lambda:defaultdict(list))
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        a,A=gr.catalog()[g]
        S=range(a+1)
        for h,star in sh.projected_group(p.n,g,U,P):
            s=sh.signature(g,U,h,star)
            if not slot.eligible(s):
                continue
            for q in range(1,p.n+1):
                tag=join("ordinary",k,q)
                if tag in p.V:
                    c=census.face_count(U,A,S,q,{h})
                    d=p.V[tag]
                    rows[s][c].append((d,p.V[join("baseheight",k,q)]-d))
    obs={}
    for s,m in masses.items():
        if slot.eligible(s):
            by={c:net.sums(items) for c,items in rows[s].items()}
            obs[s]=(by,*net.sums(list(by.values())),m)
    return obs


def charges(n,minimum,rate,obs):
    """A constant weight on a mark or a lower bound on its remaining speed allowance."""
    return {s:sum((max(Z,O-rate*net.value("speed",u,True))
                  for T,i,u in leg.observation(s)[1]),Z)
            for s in obs if s[0]>=minimum}


def budget(n,A,parts):
    """Upper prices for class totals with one common count across the two sides."""
    initial={a:v[()] for a,v in parts.items()}
    # With paired classes the two maxima use the same identification of the feet.
    bounds={a:max([initial[a]]+[v for b,v in row.items() if b]) for a,row in parts.items()}
    yields=[]
    ordered=sorted(A,key=lambda a:(len(parts[a]),a))
    for sequence in (ordered,ordered[::-1]):
        price=dict(bounds)
        for a in sequence:
            price[a]=max([initial[a]]+[
                (p/2 if a==b else p-price[b]) for b,p in parts[a].items() if b])
        for a,items in parts.items():
            assert price[a]>=initial[a]
            for b,p in items.items():
                if b:
                    assert price[a]+price[b]>=p
        yields.append(price)
    return yields


def active_options(M,views,raw,minimum,rate,rho):
    """All residual colorings, preserving one and the same opposite class."""
    high={A:[Z]*len(M) for A in views}
    unit={A:Z for A in views}
    options={A:{():Z} for A in views}
    for A,B,perm,left,right,cols in raw:
        def cap(X,L,other):
            val=Z
            for color,flags in L:
                total=Z
                for i,u,q,l in flags:
                    j=perm.index(i) if other else i
                    if j in cols and all(c<minimum for name,c in cols[j]):
                        continue
                    x=rho[X][i]*max(Z,O-rate*u)
                    high[X][i]=max(high[X][i],x)
                    total+=x
                val=max(val,total)
            unit[X]=max(unit[X],val)
            return val
        v=cap(A,left,False)
        if B:
            v+=cap(B,right,True)
            options[A][B]=options[B][A]=max(options[A].get(B,Z),v)
        else:
            options[A][()]=v
    # One can always keep the independent maxima if a proposed
    # adjustment would have paid too much.
    return high,unit,budget(len(M),views,options)


def aggregate(n,M,views,source,obs):
    """The ordinary and common base excess are counted once per side."""
    numbers={}
    for A in views:
        w=source[M,A]
        d=summ(k*obs[s][1] for (orb,s),k in w.items())/pair.size(A)
        b=summ(k*obs[s][2] for (orb,s),k in w.items())/pair.size(A)
        terms=defaultdict(list)
        for (orb,s),k in w.items():
            terms[orb].append(k*obs[s][-1])
        numbers[A]=d,b,{key:summ(v) for key,v in terms.items()}
    return numbers


def emit_sections(p,obs,stats):
    n=p.n
    p.registry="perpendicular_marks"
    data,rows=pair.tables(n)
    assert set(s for sources in rows.values() for orb,s in sources)<=set(obs)
    rules=tuple((k,r) for k in (2,3,4) for r in (0,1,2))
    tariffs={key:charges(n,*key,obs) for key in rules}
    upper={key:[[],[],[]] for key in rules}
    for M,views in data.items():
        raw=list(pair.pairs(n,M,views))
        stats["opposite_class_choices"]+=len(raw)
        numbers=aggregate(n,M,views,rows,obs)
        for rule,weights in tariffs.items():
            minimum,rate=rule
            rho={A:[Z]*len(M) for A in views}
            for A in views:
                for (orb,s) in rows[M,A]:
                    for i in orb:
                        rho[A][i]=max(rho[A][i],weights.get(s,Z))
            if not any(any(v) for v in rho.values()):
                continue
            high,unit,pay=active_options(M,views,raw,minimum,rate,rho)
            for A in views:
                d,b,terms=numbers[A]
                cap={orb:max(high[A][i] for i in orb) for orb in terms}
                reserve=sum(len(orb)*u for orb,u in cap.items())
                base=summ(cap[orb]*v for orb,v in terms.items())-reserve*(b+d)+unit[A]*b
                for j,price in enumerate((*pay,unit)):
                    upper[rule][j].append(base+price[A]*d)
    for rule,weight in tariffs.items():
        b=summ(v*obs[s][-1] for s,v in weight.items())
        a=summ(v*v*obs[s][-1] for s,v in weight.items())
        minimum,rate=rule
        if not rate:
            R={0}
            for j in range(n):
                R.update(x+k for x in tuple(R) for k in range(minimum,5) if x+k<=n)
            s=sorted(R)
            supports=tuple(zip(s,s[1:]))
        else:
            supports=tuple((Q(i,2),)*2 for i in range(1,2*n+1))
        first=p.pos("mark_first",minimum,rate)
        second=p.pos("mark_second",minimum,rate)
        p.identity(join("mark_average",minimum,rate),first,b)
        p.ge(join("mark_square_max",minimum,rate),n*first-second)
        for k,(x,y) in enumerate(supports):
            p.ge(join("mark_square",minimum,rate,k),second-(x+y)*first+(x*y)*p.total)
        if p.level==2:
            p.psd(join("mark_matrix",minimum,rate),[[p.total,first],[first,second]])
        seen=[]
        for j,rows in enumerate(upper[rule]):
            W=a+summ(rows)
            if W in seen:
                continue
            seen.append(W)
            p.ge(join("crossing_mark",minimum,rate,j),W-second)
            stats["crossing_prices"]+=1
    return tariffs

@lru_cache(180000)
def unions(X,Y):
    """For a partial identification of touched components keep rank AND count."""
    if not X or not Y:
        return ((alg.ZERO,0,sum(t[0][1] for t in X+Y),len(X)+len(Y)),)
    if X>Y:
        return unions(Y,X)
    u=X[0][0][1]
    answers={(z,m,r+u,c+1) for z,m,r,c in unions(X[1:],Y)}
    for j,y in enumerate(Y):
        for w,ban in sh.links(X[0],y):
            for z,m,r,c in unions(X[1:],Y[:j]+Y[j+1:]):
                answers.add((alg.add(w,z),m|ban,r+u,c+1))
    return tuple(sorted(answers))


def counts(n,r,c):
    # Untouched components require at least one further node each.
    if r==n:
        return (c,)
    return range(c+1,c+1+n-r)


def populations(n,s,t,options):
    """A permissible label and a joint match are required at the same population."""
    product=alg.prod(s[1],t[1])
    mask=sum(1<<l for l,q in options)
    keep=set()
    for z,m,r,c in unions(slot.slots(s),slot.slots(t)):
        if r>n:
            continue
        w=alg.add(alg.ONE,z)
        if ((mask&1 and alg.sign(alg.sub(product,alg.prod(w,w)))>0) or
                any(a==z and key&mask&~m for a,key in sh.labels(product))):
            keep.update(counts(n,r,c))
    return tuple(sorted(keep))


def matrices(n,items,table):
    """Symmetric compatibility matrices with repetitions, and both polygon costs."""
    seq={s:i for i,s in enumerate(items)}
    one=defaultdict(list)
    for i,s in enumerate(items):
        a=slot.slots(s)
        for c in counts(n,sum(t[0][1] for t in a),len(a)):
            one[c].append(i)
    K=[[0]*len(items) for _ in range(n+1)]
    costs=[{},{}]
    for (s,t),info in table.items():
        i,j=seq[s],seq[t]
        C=populations(n,s,t,info)
        if not C:
            continue
        for c in [0,*C]:
            K[c][i]|=1<<j
            K[c][j]|=1<<i
        Y=[v for lab,h in info for v in h]
        costs[0][i,j]=costs[0][j,i]=min(Y)
        costs[1][i,j]=costs[1][j,i]=s[0]*t[0]-max(Y)
    return one,K,costs


def payoffs(items):
    # The coefficients are arbitrary nonnegative integers. Use small integers
    # here so the resulting conditional prices stay small.
    orders=tuple(s[0] for s in items)
    variants={(1,)*len(items),orders,tuple(a*(a-1)//2 for a in orders)}
    variants.update(tuple(int(a==b) for a in orders) for b in set(orders))
    for r in (1,2,3):
        variants.add(tuple(sum(int(12*max(Z,O-r*net.value("speed",u,True)))
                            for _,_,u in leg.observation(s)[1]) for s in items))
    return sorted(w for w in variants if any(w))


def tariffs(n,items,K):
    orders=tuple(s[0] for s in items)
    rates=sorted({net.conditional(n,orders,K,v) for v in payoffs(items)})
    return [r for r in rates if not any(s!=r and all(a<=b for a,b in zip(r,s,strict=True)) for s in rates)]


def paid(n,orders,K,cost,pay,scale):
    """A larger budget for a vertex forced to spend on pairs of distinct groups."""
    row=[]
    for i,a in enumerate(orders):
        if not pay[i]:
            row.append(Z)
            continue
        @lru_cache(None)
        def best(b,S):
            by={0:0}
            for t in net.active_bits(S):
                if orders[t]>b:
                    continue
                for v,w in best(b-orders[t],S&K[t]&(-1<<t)):
                    k=v+cost[i,t]
                    by[k]=max(by.get(k,0),w+pay[t])
            return tuple(sorted(by.items()))
        B=max(Q(w+pay[i],1+scale*v) for v,w in best(n-a,K[i]))
        row.append(Q(pay[i])/B)
        best.cache_clear()
    return tuple(row)


def corners(p):
    keys=list(kind.capacities(p))
    q=summ(p.V[join("ordinary_quad",*k)] for k in keys)
    t=summ(p.V[join("ordinary_tri",*k)] for k in keys)
    l=(p.n*(p.n-1)//2)*p.obj-q-t
    def mass(t):
        return summ(p.V[join("size_"+s,t,*k)] for k in keys for s in ("z","b","c"))
    return (q,mass(4)),(l,mass(5))


def pressure(p,obs,stats):
    n=p.n
    p.registry="group_pressure"
    bells=corners(p)
    for key in ("near","three"):
        items,table,reduced=carry.closed(n,key)
        stats[key]=reduced
        assert set(items)<=set(obs)
        one,K,costs=matrices(n,items,table)
        orders=tuple(s[0] for s in items)
        for c,V in p.classes.items():
            cap=p.cm[c]-summ(p.pop[c,T][1] for T in V)
            index=set(one[c])
            extra=[x for i,s in enumerate(items) if i not in index
                   for x in obs[s][0].get(c,())]
            p.ge(join("impossible_charge",key,c),-summ(extra))
            for j,Y in enumerate(tariffs(n,items,K[c])):
                for b,m in enumerate((cap,p.cm[c]-cap)):
                    terms=[r*obs[s][0][c][b] for i,(r,s) in enumerate(zip(Y,items,strict=True))
                           if r and i in index and c in obs[s][0]]
                    if terms:
                        p.ge(join("group_limit",key,j,b,c),m-summ(terms))
                        stats["population_limits"]+=1
        def give(name,Y,penalty=(Row(),Row())):
            for b,cap in enumerate((p.obj,p.total-p.obj)):
                used=summ(y*(obs[s][1] if not b else obs[s][-1]-obs[s][1])
                          for y,s in zip(Y,items,strict=True) if y)
                price=penalty[b]-(penalty[0] if b else Row())
                p.ge(join("group_pressure",key,name,b),cap+price-used)
                stats["pressure_limits"]+=1
        for j,Y in enumerate(tariffs(n,items,K[0])):
            give(join("fixed",j),Y)
        for side,cost in enumerate(costs):
            for k,lam in enumerate([Q(1,8),Q(1,2)]):
                for j,pay in enumerate([orders,tuple(a*(a-1)//2 for a in orders)]):
                    Y=paid(n,orders,K[0],cost,pay,lam)
                    give(join("pair",side,k,j),Y,tuple(lam*v for v in bells[side]))

def add(p,masses):
    obs=observations(p,masses)
    stats=Counter()
    rates=emit_sections(p,obs,stats)
    pressure(p,obs,stats)
    return rates,dict(stats)


def measure(fixture,p,F,d,rates):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    height=[dot(z,p0)*dot(z,p0)/n0 for p0,n0 in zip(rays,norms,strict=True)]
    idx={(g,U):P for g,U,P in comp.completions(8)}
    at=defaultdict(list)
    for g,U,S,R in comp.measured_sides(G,V):
        for h,star in sh.projected_group(8,g,U,idx[g,U]):
            name=sh.signature(g,U,h,star)
            v,=[a for a,J in enumerate(V) if set(J)==(set(S)|set(R))-{S[h]}]
            at[v].append(name)
    controls=Counter()
    for (a,c),costs in rates.items():
        for v,signs in at.items():
            y=sum((costs.get(s,Z) for s in signs),Z)
            d[join("mark_first",a,c)]+=height[v]*y
            d[join("mark_second",a,c)]+=height[v]*(y*y)
            controls["positive_vertices"]+=int(y>0)
            controls["squares"]+=1
    return dict(controls)


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    bal.add(p,masses)
    add(p,masses)
    return p


def finish(p):
    P,obj=bal.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+18)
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
    rates,stats["crossings"]=add(p,masses)
    stats["crossings_measured"]=measure(Replay,p,F,d,rates)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
