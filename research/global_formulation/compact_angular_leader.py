"""A separated rank test, with a distinct angle support on the large component.

For all the choices of the supports in this file only exact rational
positive-pivot checks are used to draw conclusions. No solver is invoked.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import sqrt
from . import compact_angular_schur as old,compact_angular_joint as joint
from . import compact_angular_model as am,compact_angular_dual as cert
from . import compact_angular_perspective as side
from .compact_distances import O,Z,HALF
from .compact_angular_schur import DEN,D

DESCRIPTION="research/global_formulation/compact_angular_leader.md"


@lru_cache(200000)
def cut(x,y,t):
    """One direction from each of two different components."""
    z=max(1.e-5,1-x-y)
    r,s=side.rounded(sqrt(x/z)),side.rounded(sqrt(y/z))
    a,p,q=side.support(Z,r,s)
    b=a-joint.law.charge(0,t,False)*cert.PI1
    return b,b+p,b+q


def residual(n,c,r):
    if c==1:
        return ()
    return tuple(T for T in am.scope(n,True)[c] if T[1]<=r and
         c-2<=n-r-T[1]<=(c-2)*r)


def rank_min(k,h,choices):
    """Minimum sum at fixed count, with a missing index denoting infeasibility."""
    v={0:Z}
    for _ in range(h):
        a={}
        for r,x in v.items():
            for T,y in choices.items():
                w=r+T[1]
                if w<=k and (w not in a or a[w]>x+y):
                    a[w]=x+y
        v=a
    return v.get(k)


@lru_cache(160000)
def smaller(T,m,pen,t):
    a,B=old.local(T,m,pen,t,False)
    return a,B


@lru_cache(50000)
def larger(n,T,m,y,pen,t):
    r=T[1]
    C,N,*_=joint.exact_data(T)
    u=side.sample(T,m,DEN)
    A,B=old.local(T,m,pen,t,r==n)
    L=[cut(x,y,t) for x in u] if r<n else []
    a=A+(n-r)*sum((x for x,_,_ in L),Z)
    b=[[B[i][j]-(n-r)*sum((v*N[k][i][j] for k,(_,v,_) in enumerate(L)),Z)
        for j in range(r)] for i in range(r)]
    return a,b,sum((v for _,_,v in L),Z)


def pivots(T,a,B,w=Z):
    C,L,N=old.heights(T)
    I=range(T[1])
    M=[[int((D*(B[i][j]+a*C[i][j]-w*N[i][j]))//1) for j in I] for i in I]
    return old.bordered(M,[0]*len(M)) is not None


def lower(n,c,T,pen,t,m,y,small):
    r=T[1]
    k=n-r
    a,B,w=larger(n,T,m,y,pen,t)
    s,price,_=cut(y,y,t)
    low={U:smaller(U,p,pen,t)[0]+U[1]*(k-U[1])*s/2 for U,p in small.items()}
    v={}
    if k:
        for U in small:
            b=rank_min(k-U[1],c-2,low)
            assert b is not None
            v[U]=low[U]+b+a
        f=min(v.values())
    else:
        f=a
    if f<=0 or not pivots(T,f,B):
        return None
    for U,b in v.items():
        if not pivots(U,b,smaller(U,small[U],pen,t)[1],w+(k-U[1])*price):
            return None
    return dict(leader=am.join(T),floor=f,m=m,complement=str(y),
                smaller={am.join(U):p for U,p in small.items()})


def trials(n,c,T,depth):
    r=T[1]
    k=n-r
    if not k:
        yield DEN,0.1,{}
        return
    types=residual(n,c,r)
    used=set()
    for power in [1.5,1,2,0.75,2.5,3]:
        if not depth and power in (0.75,2.5,3):
            continue
        z=r**power+(c-1)*(k/(c-1))**power
        m=min(DEN-1,round(DEN*r**power/z))
        rates=[1.0,0.75,1.25,0.5] if depth else [1.,0.75]
        U={t:min(DEN,max(1,round((DEN-m)/(c-1)*(t[1]*(c-1)/k)**power))) for t in types}
        for rate in rates:
            y=max(0.001,min(0.48,round(rate*(1-m/DEN)/(c-1),3)))
            sig=m,y,tuple(U.values())
            if sig not in used:
                used.add(sig)
                yield m,y,U
    if depth<2:
        return
    for m in range(DEN-1,1,-1):
        for rate in (1,0.85,0.65,1.2,0.45):
            y=max(0.001,min(0.48,round(rate*(1-m/DEN)/(c-1),3)))
            for power in (1.,1.8):
                U={t:min(DEN,max(1,round((DEN-m)/(c-1)*(t[1]*(c-1)/k)**power))) for t in types}
                sig=m,y,tuple(U.values())
                if sig not in used:
                    used.add(sig)
                    yield m,y,U


def check(n,pen=HALF,t=O,depth=1):
    proved=[]
    blocked=[]
    for c,V in am.scope(n,True).items():
        for T in V:
            r=T[1]
            if r*c<n or r>n-c+1:
                continue
            for m,y,U in trials(n,c,T,depth):
                a=lower(n,c,T,pen,t,m,y,U)
                if a:
                    proved.append(dict(components=c,certificate=a))
                    break
            else:
                blocked.append([c,am.join(T)])
    print("Lead occurrence",n,pen,t,len(proved),"passed",len(blocked),"open",blocked[:24],flush=True)
    return dict(n=n,penalty=pen,angle_price=t,blocked=blocked,all_verified=not blocked,checked=proved)
