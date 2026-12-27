"""Supports for the sum over a whole vertex with at most one close wall.

All edge prices are paid on the original vertex mass. A multiple group is
used only when its exact contacts are present in the existing marginal.
"""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from . import compact_angular_payments as pay, compact_angular_length as dist
from . import compact_angular_slope as slope,compact_angular_legs as leg
from . import compact_angular_network as net,compact_angular_crossings as crs
from . import compact_angular_slots as slot,compact_angular_shared as sh
from . import compact_angular_conjugates as alg
from .compact_distances import O,Z,HALF,root
from .compact_angular_model import down,up,join
DESCRIPTION="research/global_formulation/compact_angular_close.md"
LEMMA="research/global_formulation/compact_angular_unique.md"
summ=pay.summ
QUARTER=Q(1,4)
CLIP=Q(13,20)
THRESHOLDS=(Q(9,16),Q(3,5),CLIP,Q(3,4),O)
KINDS=("turn","speed","half","distance","length")


@lru_cache(None)
def is_close(s):
    return alg.rational(s[1],QUARTER)<=0 or any(
        alg.rational(u,QUARTER)<=0 for _,_,u in leg.observation(s)[1])


@lru_cache(None)
def support(n,s,mode="joint"):
    """Lower bounds for every squared speed, in and out of this group."""
    cells,marks,rest=leg.observation(s)
    own=tuple(leg.enclosure(v)[0] for _,_,v in marks)
    assert len(own)==s[0] and all(0<v<1 for v in own)
    if not is_close(s):
        return own,()
    if mode=="joint":
        facts=pay.residual(n,slope.single(s))
        out=tuple(Q(u*u,slope.S**2) for k,u in facts for _ in range(k))
    else:
        assert mode=="direct"
        hits=[]
        for x in leg.label(s):
            for j,w in enumerate(leg.differences(x)[1]):
                if not (x[2]>>j)&1:
                    hits.append(leg.enclosure(alg.div(w,s[1]))[0])
        P=leg.minimum(cells)
        r=leg.enclosure(alg.div(P,alg.add(P,s[1])))[0]
        out=tuple(hits)+(r,)*(n-s[0]-len(hits))
    assert len(out)==n-s[0] and all(0<=v<=1 for v in out)
    return own,tuple(max(QUARTER,v) for v in out)


@lru_cache(None)
def value(f,v):
    if f=="length":
        return down(dist.atanh(min(CLIP,root(v)),False))
    return pay.value(f,v)


def top(f,x):
    if f=="length":
        return up(dist.atanh(min(CLIP,x)))
    if x==1:
        assert f!="distance"
        return O
    if f=="turn":
        return x
    if f=="speed":
        return x*x
    z=root(1-x*x)
    return up((1-z)/(1+z) if f=="half" else (1/z-1)/2)


def price(n,s,f,x):
    own,out=support(n,s)
    if O in out:
        return Z
    if not is_close(s):
        if x==1:
            return Z
        return sum((max(Z,value(f,u)-top(f,x)) for u in own),Z)
    return (sum((value(f,u) for u in own),Z)+sum((value(f,min(u,x*x)) for u in out),Z)
            -n*value(f,QUARTER))


def add(p,masses):
    p.registry="one_close_wall"
    n=p.n
    assert n>=8
    obs=crs.observations(p,masses)
    assert set(obs)=={s for s in sh.catalog(n) if slot.eligible(s)}
    special=[s for s in obs if is_close(s)]
    impossible=[s for s in special if O in support(n,s)[1]]
    p.ge("close_impossible",-summ(obs[s][3] for s in impossible))
    p.ge("close_ordinary",p.obj-summ(obs[s][1] for s in special))
    p.ge("close_excess",p.total-p.obj-summ(obs[s][3]-obs[s][1] for s in special))
    for c,V in p.classes.items():
        ordinary=p.cm[c]-summ(p.pop[c,T][1] for T in V)
        p.ge(join("close_ordinary",c),ordinary-summ(obs[s][0][c][0] for s in special if c in obs[s][0]))
        p.ge(join("close_base",c),p.cm[c]-ordinary-summ(obs[s][0][c][1] for s in special if c in obs[s][0]))
    for s in special:
        for T,b,mask,contacts in leg.label(s):
            assert all((mask>>i)&1 for i,m in contacts)
    limits=pay.totals(p,obs)
    limits["length"]=2*summ(p.V[join("distance",c,T,i)] for c,T in p.pop for i in range(T[1]))+top("length",CLIP)*limits["half"]
    for f in KINDS:
        d=f=="distance"
        for j,x in enumerate(THRESHOLDS):
            if x*n<HALF*n+x: # x(n-1) >= n/2 is needed for an unpriced short singleton
                continue
            L=n*value(f,QUARTER)*(p.obj if d else p.total)
            P=summ(price(n,s,f,x)*w[1 if d else 3] for s,w in obs.items())
            p.ge(join("close_joint",f,j),limits[f]-L-P)
    return dict(groups=len(obs),close=len(special),impossible=len(impossible))


def audit(n):
    clean={s for s in sh.catalog(n) if slot.eligible(s)}
    cases=sorted(s for s in clean if is_close(s))
    table={}
    impossible=[]
    for i,s in enumerate(cases):
        own,out=support(n,s)
        if O in out:
            impossible.append(i)
            continue
        for mode in ("direct","joint"):
            own,out=support(n,s,mode)
            for f in KINDS:
                for x in (CLIP,O):
                    z=sum((value(f,u) for u in own),Z)+sum((value(f,min(u,x*x)) for u in out),Z)-n*top(f,HALF)
                    key=f+"_"+mode+"_"+str(x)
                    table.setdefault(key,[]).append((z,i))
    results={}
    for key,values in sorted(table.items()):
        z,i=min(values)
        s=cases[i]
        results[key]=dict(low=z,negative=sum(t<0 for t,j in values),squares=support(n,s),
                          minimum_marks=leg.label(s))
        if key.startswith("turn") or key.startswith("speed"):
            print(n,key,float(z),results[key]['negative'],flush=True)
    return dict(n=n,eligible=len(clean),close=len(cases),impossible=impossible,findings=results)


def control(fixture):
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    c=Counter()
    for p,I in enumerate(V):
        outsider={i:dot(P[p],walls[i])*dot(P[p],walls[i])/(2*d[p]) for i in range(len(walls)) if i not in I}
        close={i for i,g in outsider.items() if (4*g-1).sign()<=0}
        c["points"]+=1
        c["near"]+=len(close)
        c["walls"]+=len(outsider)
        groups=defaultdict(list)
        for i in I:
            J=set(I)-{i}
            q,=(q for q,K in enumerate(V) if J<set(K) and q!=p)
            h,=set(V[q])-J
            a=dot(P[p],P[q])
            t=1-d[p]*d[q]/(a*a)
            groups[h].append((i,t))
            if (4*t-1).sign()<=0:
                c["short"]+=1
                close.add(h)
        c["close"]+=len(close)
        assert len(close)<=1
        for h in close:
            marks={i for i,t in groups[h]}
            assert marks and all(G[h][j].sign()==0 for j in I if j not in marks)
            c["marked"]+=len(marks)
        for h,Y in groups.items():
            if h not in close:
                assert all((4*t-1).sign()>0 for i,t in Y)
    assert c["points"]==41 and c["walls"]==123
    return dict(c)
