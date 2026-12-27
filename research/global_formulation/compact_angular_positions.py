"""Exact linear prices on the complete set of represented positions.

All the weights on a set of n+2 walls come from the same chamber
and the same timelike vector. No list of unused components is needed.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from . import compact_angular_payments as pay,compact_angular_represented as rep
from . import compact_angular_margins as paired,compact_angular_slope as slope
from . import compact_angular_crossings as crs,compact_angular_balances as bal
from . import compact_angular_network as net,compact_angular_legs as leg
from . import compact_angular_groups as gr,compact_angular_sizes as kind
from . import compact_angular_matching as mat,compact_angular_transport as tr
from . import compact_angular_directions as dr,compact_angular_images as im
from .compact_distances import O,Z,HALF,root,Row
from .compact_angular_model import join,down,up

DESCRIPTION="research/global_formulation/compact_angular_positions.md"
summ=gr.sumrow


@lru_cache(32000)
def chord(d):
    a,b=leg.enclosure(d)
    return max(O,down(root(a))),max(Z,down(1/b))


def kernel(cls):
    ids={r:i for i,(r,v) in enumerate(cls)}
    H=[[Z]*len(ids) for _ in ids]
    distances={}
    for r,i in ids.items():
        for (s,d),k in rep.orbit(r)["distances"]:
            j=ids[s]
            a,b=chord(d)
            H[i][j]+=a*k
            if i<=j:
                x,y=distances.get((i,j),(Z,Z))
                distances[i,j]=max(a,x),max(b,y)
    N=[k for r,k in cls]
    assert all(sum(H[i])>=sum(N) for i in range(len(N)))
    assert all(H[i][j]*N[i]==H[j][i]*N[j] for i,j in distances)
    return N,H,distances


def weights(cls):
    labels=set()
    def offer(name,fn):
        w=tuple(fn(r) for r,k in cls)
        if any(w) and w not in labels:
            labels.add(w)
            yield name,w
    def corners(r):
        return r[0][0]*r[1][0]
    def marked(r):
        return r[0][0]+r[1][0]
    yield from offer("all",lambda r:1)
    yield from offer("corners",corners)
    yield from offer("marks",marked)
    yield from offer("one",lambda r:int(r[0][0]==1))
    yield from offer("two",lambda r:int(r[0][0]>=2))
    yield from offer("leaves",lambda r:int(not r[0][0] and r[1][0]>0))
    yield from offer("long",lambda r:corners(r)-len(rep.tw.corners(r[2],r[3],r[0],r[1])))
    yield from offer("four",lambda r:len(rep.tw.corners(r[2],r[3],r[0],r[1])))


def action(H,x):
    return [sum((a*b for a,b in zip(r,x,strict=True) if b),Z) for r in H]


def price(N,H,w):
    """A prescribed Rayleigh quotient with a rational lower Gram kernel."""
    x=w
    lower=sum(a*b for a,b in zip(N,w,strict=True))
    for _ in range(4):
        y=action(H,x)
        u=sum(a*b*c for a,b,c in zip(N,x,y,strict=True))
        v=sum(Q(a*b*b,c) for a,b,c in zip(N,x,w,strict=True) if c)
        lower=max(lower,down(u/v))
        t=max(y)
        x=tuple(c*(1+int(10000*r/t)) for c,r in zip(w,y,strict=True))
    return lower


def metric(p,key,cls,M,Z0,stats):
    N,H,L=kernel(cls)
    for (i,j),(a,b) in L.items():
        x,y=M[i]/N[i],M[j]/N[j]
        p.ge(join("position_distance",key,i,j),x+y-(1+a)*Z0)
        if i!=j and b:
            p.ge(join("position_from",key,i,j),y-b*x)
            p.ge(join("position_from",key,j,i),x-b*y)
        stats["distances"]+=1
    for name,w in weights(cls):
        q=price(N,H,w)
        budget=summ(a*m for a,m in zip(w,M,strict=True) if a)
        p.ge(join("position_rayleigh",key,name),budget-q*Z0)
        stats["support_prices"]+=1


def observed(tables):
    U={}
    groups=set()
    for I,rows,classes in tables.values():
        groups.update(I)
        for r,v in rows.items():
            U[r]=v
    return U


def assign(p,tables):
    original=observed(tables)
    classes,absent,counts=rep.family(p.n)
    stats=Counter(counts)
    p.ge("positions_forbidden",-summ(original[r][2] for r in absent if r in original))
    result={r:v for r,v in original.items() if not 2<=r[3]<=6}
    ids={}
    for k,cls in enumerate(classes):
        start=next(((r,j) for r,j in cls if r in original),None)
        if start is None:
            continue
        r0,j=start
        X,Y=original[r0][:2]
        X,Y=X/j,Y/j
        if rep.orbit(r0)["mobile"]<2+paired.active(r0[2]):
            z=p.pos("position_inactive",k)
            p.ge(join("position_extra",k),z-Y)
            stats["more_fixed"]+=1
        else:
            z=Y
        M=[]
        for i,(r,b) in enumerate(cls):
            assert r not in result
            tag=join(k,i)
            ids[r]=(k,i)
            if r in original:
                d,q,m,junk,h=original[r]
                p.identity(join("position_mass",tag),d,b*X)
                p.identity(join("position_fixed",tag),q,b*Y)
            else:
                m=p.pos("position_height",k,i)
                stats["new_heights"]+=1
            if any(r[0] in I and r[1] in I and r not in rows for I,rows,C in tables.values()):
                p.ge(join("position_missing",tag),-m)
            p.ge(join("position_floor",tag),m-b*z)
            M.append(m)
            result[r]=(b*X,b*z,m,k,i)
        metric(p,k,cls,M,z,stats)
    return result,ids,dict(stats)


def stars(p,result,obs):
    """Two ways of spending an outside direction.
    The first peers at the given vertex, the second at the entire simplex.
    """
    n=p.n
    charged=defaultdict(lambda:[[],[],[]])
    for r,(d,z,m,k,i) in result.items():
        side=rep.orbit(r)["star"] if 2<=r[3]<=6 else (0,0)
        for h in (0,1):
            s,t=r[h],r[1-h]
            a=s[0]
            if not a:
                continue
            assert a<=4 and a<n
            group=s if a>1 else ()
            assert not group or group in obs
            assert 0<=side[h]<=(a+1)*(n-a)
            for b,rate in enumerate((Q(t[0],n-a),Q(side[h],(a+1)*(n-a)))):
                if rate:
                    for buf,value in zip(charged[b,group],(d,m-d,z-d),strict=True):
                        buf.append(rate*value)
    # Some groups outside the known domain may have two or more marks.
    # A single direction in any such group is charged only to the larger pool.
    d=n*p.obj-summ(t[0]*v[1] for t,v in obs.items())
    y=n*(p.total-p.obj)-summ(t[0]*(v[3]-v[1]) for t,v in obs.items())
    missing=(d,y,y)
    for i,((q,s),L) in enumerate(charged.items()):
        if s:
            _,d,b,m=obs[s]
            W=d,m-d,b
        else:
            W=missing
        for j,v in enumerate(W):
            p.ge(join("position_credit",i,q,j),v-summ(L[j]))
    return len(charged)


def saturated(p,result,obs):
    """If all variable positions at p are marked by the two groups, their
    two simplex displacement energies cover the entire variable part.
    """
    n=p.n
    def covers(r):
        s,t,R,m=r
        return 2<=m<=6 and s[0]>=2 and s[0]+t[0]+2==rep.orbit(r)["mobile"]
    rows=[(r,x[2]-x[1]) for r,x in result.items() if covers(r)]
    tariffs=[
        {s:O for s in obs if s[0]>=a} for a in (2,3,4)]
    tariffs.extend({s:O for s in obs if s[0]>=a and rep.alg.rational(s[1],1)<=0}
                   for a in (2,3))
    tariffs.extend({s:Q(s[0],1) for s in obs if s[0]>=a} for a in (2,3))
    for k,W in enumerate(tariffs):
        edges=[(r,x) for r,x in rows if r[0] in W and r[1] in W]
        if not edges:
            continue
        V={s for r,x in edges for s in r[:2]}
        least={s:min(t[0] for r,x in edges for i,t in enumerate(r[:2]) if r[1-i]==s) for s in V}
        price={s:W[s]/((n-s[0])//least[s]) for s in V}
        cap=summ(W[s]*(obs[s][3]-obs[s][1]-obs[s][2]) for s in sorted(V))
        need=summ(min(price[r[0]],price[r[1]])*v for r,v in edges)
        p.ge(join("position_covered",k),cap-need)
    return len(rows)


def add(p,masses,tables):
    p.registry="represented_positions"
    obs=crs.observations(p,masses)
    rows,ids,stats=assign(p,tables)
    stats["priced_stars"]=stars(p,rows,obs)
    stats["covered_releases"]=saturated(p,rows,obs)
    active={r:v for r,v in rows.items() if r[0][0]>0}
    work=Counter()
    paired.bill(p,"all_margins",active,paired.reserves(p),work)
    stats.update(work)
    return rows,ids,stats


def measure(fixture,p,F,d,rows,ids):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    _,controls=rep.tw.measured(fixture)
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    def label(i,j):
        if i==j:
            return 1
        x=leg.to_field(-G[i][j]/2)
        m,=[m for m,v in rep.C.items() if v==x]
        return m
    stats=Counter()
    used=set()
    for a,h,w,r in controls:
        if not 2<=r[3]<=6:
            continue
        J=tuple(sorted(set(V[a])|{h,w}))
        if J in used:
            continue
        used.add(J)
        assert paired.active(r[2])+2==len(J)
        A=tuple(tuple(label(i,j) for j in J) for i in J)
        I=set(J)
        nr=Counter()
        k=ids[r][0]
        for q,T in enumerate(V):
            if not set(T)<=set(J):
                continue
            I.intersection_update(T)
            i,j=sorted(J.index(x) for x in J if x not in T)
            record=rep.tw.absolute(*rep.view(A,i,j))
            c,l=ids[record]
            assert c==k
            tag=join("position_height",c,l)
            if tag in p.V:
                d[tag]+=dot(z,rays[q])*dot(z,rays[q])/norms[q]
                stats["unobserved_before"]+=1
            nr[record]+=1
            stats["positions"]+=1
        assert nr==dict(rep.orbit(r)["frequency"])
        tag=join("position_inactive",k)
        if I:
            I=sorted(I)
            C=fixture.inverse([[G[i][j]/2 for j in I] for i in I],F)
            f=[-dot(z,walls[i]) for i in I]
            a0=sum((C[i][j]*f[i]*f[j]/2 for i in range(len(I)) for j in range(len(I))),F(0))
            assert a0.sign()>0 and tag in p.V
            d[tag]+=delta+a0
            stats["fixed_rank"]+=len(I)
        else:
            assert tag not in p.V
        stats["sets"]+=1
    return dict(stats)


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    bal.add(p,masses)
    crs.add(p,masses)
    tables,counts=paired.add(p,masses)
    pay.add(p,masses,tables)
    add(p,masses,tables)
    return p


def finish(p):
    P,obj=pay.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+24)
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
    stats["price_checks"]=pay.add(p,masses,tables)
    stats["one_untouched"]=pay.extra_projection(Replay,p,F,d)
    rows,ids,stats["represented"]=add(p,masses,tables)
    stats["positions_measured"]=measure(Replay,p,F,d,rows,ids)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
