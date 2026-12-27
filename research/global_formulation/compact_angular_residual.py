"""Certified improvement of individual charges with one centre per quadratic parameter."""
from fractions import Fraction as Q
from functools import lru_cache
from math import sqrt
from . import compact_angular_quadratic as initial
from .compact_angular_quadratic import product,dot,Z,O,root,tail

DESCRIPTION="research/global_formulation/compact_angular_residual.md"
S=10**9


def rounded(row):
    return tuple(Q(-((-S*x)//1),S) for x in row)


@lru_cache(None)
def rows(T,r):
    return tuple(tuple((rounded(initial.upper_vector(T,i,r,entry)),root(entry[-1]),entry[0])
                       for entry in initial.contacts(T,i)) for i in range(T[1]))


def trials(A,B,D,m,r2):
    """Propose a nonnegative coefficient, then evaluate it exactly."""
    if A*r2>m*m:
        z=(B+m*root((A*D-B*B)/(A*r2-m*m)))/A
    else:
        z=Q(100) if m>0 else Z
    return max(Z,Q(int(z*S),S))


def score(Ow,R2,A,B,D,m):
    assert A>0 and D>0 and B*B<=A*D
    if m>0 and m*m>A*R2:
        return None
    t=trials(A,B,D,m,R2)
    return max(Z,Ow-root(R2*D,True),
               Ow+t*m-root(R2*(D-2*B*t+A*t*t),True))


def combine(G,W,lows):
    """Exact evaluation of any one choice of nonnegative multipliers."""
    n=len(W)
    I=range(n)
    U=[product(G,w) for w in W]
    K=[[dot(U[i],W[j]) for j in I] for i in I]
    L=[[float(x) for x in row] for row in K]
    b=list(map(float,lows))
    t=[0.]*n
    for it in range(125):
        for i in I:
            t[i]=max(0.,(b[i]-sum(t[j]*L[i][j] for j in I if i!=j))/L[i][i])
    weights=[int(x*S) for x in t]
    if not any(weights):
        return Z,[Z]*n,weights
    assert min(weights)>=0
    d=dot(weights,lows)
    C0=product(K,weights)
    D=dot(weights,C0)
    y0=[d*sum(weights[i]*U[i][j] for i in I)/D for j in I]
    return d*d/D,y0,weights


def blocks(T,r,note):
    C,G,_=tail.data(T)
    L=rows(T,r)
    W=tuple(tuple(C[i]) if note=="axis" else L[i][0][0] for i in range(T[1]))
    A=[]
    for w,U in zip(W,L,strict=True):
        B=product(G,w)
        D=dot(B,w)
        A.append((w,D,tuple((v,a,dot(product(G,v),v),dot(v,B)) for v,a,_ in U)))
    return W,A


def charge(T,r,note,count=10):
    C,G,_=tail.data(T)
    W,A=blocks(T,r,note)
    n=T[1]
    I=range(n)
    y0=[Z]*n
    bound=Z
    lo=[Z]*n
    steps=[]
    for _ in range(count):
        checks=[]
        for i,(w,D,U) in enumerate(A):
            values=[]
            Ow=dot(w,y0)
            for j,(v,a,H,B) in enumerate(U):
                u=score(Ow,1-bound,H,B,D,a-dot(v,y0))
                if u is not None:
                    values.append((int(u*S),j))
            if not values:
                return dict(bound=2,empty=i,steps=steps,note=note)
            x,arg=min(values)
            lo[i]=max(lo[i],Q(x,S))
            checks.append([len(values),arg])
        b,y,weights=combine(G,W,lo)
        if b<=bound:
            break
        y0,bound=y,b
        steps.append(dict(price=int(bound*S),possible=checks,weights=weights,lower=[int(x*S) for x in lo]))
        if bound>=1:
            break
    return dict(bound=Q(min(2*S,int(bound*S)),S),steps=steps,note=note)


def report(rates):
    results={}
    for d in range(1,11):
        for T in tail.types(10,d):
            entries=[]
            for r in rates:
                v=charge(T,r,"direct")
                if v["bound"]<1:
                    v=max(v,charge(T,r,"axis"),key=lambda w:w["bound"])
                entries.append(v)
            if d>=4:
                print(T,*[round(float(v["bound"]),6) for v in entries],flush=True)
            results[T]=entries
    rank={}
    for n in (9,10):
        data=[]
        for j,r in enumerate(rates):
            prices={}
            for T,Q1 in results.items():
                if T[1]>n:
                    continue
                P=Q1[j]["bound"]
                b=initial.radial(n-T[1],r)**2
                if (P>=1 and b<1) or P>1:
                    prices[T]=O
                elif b==1:
                    prices[T]=Z
                else:
                    prices[T]=P*(1-b)/(1-P*b)
            minimum=tail.minimum(n,prices)
            data.append(dict(rate=r,prices={t[0]+str(t[1]):v for t,v in prices.items()},
                          lowest=minimum[n]))
        rank[str(n)]=data
    return dict(samples=rates,components={t[0]+str(t[1]):L for t,L in results.items()},charges=rank)
