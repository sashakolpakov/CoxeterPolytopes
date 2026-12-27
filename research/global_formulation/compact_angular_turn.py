"""Joint edge tangents at every vertex of a compact chamber."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict
from . import compact_angular_model as am,compact_angular_dual as cert,compact_angular_groups as gr
from . import compact_angular_incidence as mark,compact_endpoint_reach as core
from .compact_distances import Row,O,Z,root
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_turn.md"


@lru_cache(None)
def support(x,y):
    assert 0<x<1 and 0<y<1
    r=x*x
    s=(1-r)*y*y/(1-y*y)
    t=(x+y)/(1+x*y)
    b=(1-t*t)*(1/x+y)/(2*(1-r))
    c=(1-t*t)*y/(2*s)
    a=t-b*r-c*s
    assert a>0 and b>0 and c>0
    return up(a),up(b),up(c)


TT=tuple(support(Q(i,20),Q(j,20)) for i,j in
         [(i,i) for i in (1,2,3,4,5,6,7,8,10,12,15,18)]+
         [(i,j) for i in (1,3,6,10) for j in (1,3,6,10) if i!=j])


def corner(A,h,i,j):
    G=core.omit(A,h)
    return core.correlate(G)[i-int(i>h)][j-int(j>h)]


def lower_tangent(u,b,c):
    d=(b+u*c)**2
    w=(1-u*u)*(1-c*c)
    return Z if d<=w else root(1-w/d)


@lru_cache(None)
def envelope(k,b,c):
    assert all(0<=x<1 for x in (k,b,c))
    ans=Z
    for t in range(48):
        u=k+t*(1-k)/48
        v=k+(t+1)*(1-k)/48
        ans=max(ans,2*root(v,True)-lower_tangent(u,b,c)-lower_tangent(u,c,b))
    return up(ans)


def allowance(p):
    capacity=defaultdict(list)
    if p.light:
        return {}
    for g,(a,A) in enumerate(gr.catalog()):
        if a<2:
            continue
        S=tuple(range(a+1))
        for h in S:
            m=gr.sumrow(p.V[gr.weight_key(g,B)] for B in gr.walks.subsets(S) if h not in B)
            for i,j in combinations([l for l in S if l!=h],2):
                k=corner(A,h,i,j)
                b=corner(A,i,h,j)
                c=corner(A,j,h,i)
                cap=envelope(k,min(b,c),max(b,c))
                if cap:
                    capacity[min(5,A[i][j])].append(cap*m)
    return {k:gr.sumrow(v) for k,v in capacity.items()}


def row_targets(T,i,j):
    if T==am.BIG:
        k=down((1+root(5))/4)
    else:
        k=cert.data_at(T)[2][i][j]
    return mark.labels(T)[i][j],down(2*root(k))


def add(p):
    p.registry="axis_reversals"
    balances=defaultdict(list)
    demand=defaultdict(list)
    for (c,T),(m,e) in p.pop.items():
        d={}
        for i,a in enumerate(am.degrees(T)):
            tag=join(c,T,i)
            x=p.V["axis_"+tag]
            y=p.pos("reversed",tag)
            d[i]=w=p.pos("turn",tag)
            balances[c+a-1].append(y-x)
            p.ge("turn_unit_"+tag,m-w)
            for j,(r,s,t) in enumerate(TT):
                p.ge(join("turn_upper",tag,j),r*m+s*x+t*y-w)
        for i,j in combinations(range(T[1]),2):
            label,k=row_targets(T,i,j)
            tag=join(c,T,i,j)
            r=Row() if p.light else p.pos("loss",tag)
            p.ge("turn_lower_"+tag,d[i]+d[j]+r-k*m)
            if not p.light:
                demand[label].append(r)
    for t,v in sorted(balances.items()):
        p.identity(join("axis_reversed",t),gr.sumrow(v),Row())
    avail=allowance(p)
    for k,v in sorted(demand.items()):
        p.ge(join("turn_cost",k),avail.get(k,Row())-gr.sumrow(v))


def measure(fixture,p,F,d):
    """Collect the reversed heights, without taking lengths in the coefficient field."""
    _,_,dot,_,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    H=[dot(z,y)*dot(z,y)/s
       for y,s in zip(rays,norms,strict=True)]
    types=sorted(set(t for v in p.classes.values() for t in v))
    for u,I in enumerate(V):
        J=set(I)
        chosen=am.match_components(I,G,types)
        for T,L in chosen:
            for i,node in enumerate(L):
                w,=[w for w,B in enumerate(V) if w!=u and J-{node}<=set(B)]
                d[join("reversed",len(chosen),T,i)]+=H[w]-H[u]
    for (c,T),(m,e) in p.pop.items():
        v=d[join("copies",c,T)]
        a={}
        for i in range(T[1]):
            tag=join(c,T,i)
            x=d["axis_"+tag]
            d["reversed_"+tag]+=x
            y=d["reversed_"+tag]
            assert y.sign()>=0
            b=v
            if v.sign():
                for r,s,t in TT:
                    w=v*r+x*s+y*t
                    if (w-b).sign()<0:
                        b=w
            d["turn_"+tag]=a[i]=b
        for i,j in combinations(range(T[1]),2):
            label,k=row_targets(T,i,j)
            r=v*k-a[i]-a[j]
            if r.sign()>0:
                d[join("loss",c,T,i,j)]=r
