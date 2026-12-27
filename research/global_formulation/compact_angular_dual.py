"""Exact checks for prescribed angular tangents. No optimization."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from math import sqrt
from . import compact_distances as base,data,conic
from .compact_distances import O,Z,root,HALF

DESCRIPTION="research/global_formulation/compact_angular_dual.md"
G=10**11
F=10**10


def floor(x,n=G):
    return Q(x*n//1,n)


def ceil(x,n=G):
    return -floor(-x,n)


def series(u):
    assert 0<=u<=HALF
    t=u
    ans=Z
    for k in range(27):
        ans+=t/(2*k+1)
        t*=-u*u
    return ans+t/55,ans


a,b=series(Q(1,5))
c,d=series(Q(1,239))
PI0,PI1=floor(16*a-4*d,10**16),ceil(16*b-4*c,10**16)
assert Q(314159,100000)<PI0<PI1<Q(314160,100000)


@lru_cache(None)
def atan(u):
    if u<0:
        a,b=atan(-u)
        return -b,-a
    if u>1:
        a,b=atan(1/u)
        return PI0/2-b,PI1/2-a
    if u>HALF:
        a,b=atan((u-1)/(u+1))
        return PI0/4+a,PI1/4+b
    a,b=series(u)
    return floor(a,10**15),ceil(b,10**15)


@lru_cache(None)
def tangent(u,h):
    assert isinstance(u,Q) and u>0 and h>=0
    a=floor(atan(u)[0]+u/(2+2*u*u)-h*PI1)
    b=ceil(u**3/(2+2*u*u))
    return a,b


def mul(x,X,y,Y,upper=False):
    fn=max if upper else min
    return fn(x*y,x*Y,X*y,X*Y)


@lru_cache(None)
def Cpair(T):
    if T==("I",2):
        raise ValueError("Separate symbolic dihedral calculation needed")
    return base.inverse(T),base.inverse(T,True)


@lru_cache(None)
def deleted(T,i,j):
    """Principal inverse by two consecutive one-node deletions with outward rounding."""
    L,H=Cpair(T)
    I=range(T[1])
    for k in (i,j):
        assert H[k][k]>=L[k][k]>=1
        A=[[max(Q(m==n),floor(L[m][n]-H[m][k]*H[k][n]/L[k][k]))
                if m!=k and n!=k else Z for n in I] for m in I]
        # An earlier deletion has identically zero row and column.
        if k==j:
            A[i][i]=Z
        B=[[ceil(H[m][n]-L[m][k]*L[k][n]/H[k][k]) if m!=k and n!=k else Z
              for n in I] for m in I]
        assert all(0<=A[m][n]<=B[m][n] for m in I for n in I)
        L,H=A,B
    return L,H


@lru_cache(None)
def data_at(T):
    I=range(T[1])
    C,U=Cpair(T)
    v=[[floor(C[i][j]/root(U[i][i],True)) for j in I] for i in I]
    V=[[ceil(U[i][j]/root(C[i][i])) for j in I] for i in I]
    K=[[O if i==j else floor(v[i][j]/root(U[j][j],True)) for j in I] for i in I]
    R=[[O if i==j else ceil(V[i][j]/root(C[j][j])) for j in I] for i in I]
    assert all(Z<=K[i][j]<=R[i][j]<O for i,j in combinations(I,2))
    graph=data.graph(*T)
    return v,V,K,R,graph


@lru_cache(None)
def row(T,i,j,u,h):
    """Lower bounds for A and for each coefficient of the symmetric matrix B."""
    n=T[1]
    C,U=Cpair(T)
    v,V,K,R,_=data_at(T)
    L,J=deleted(T,i,j)
    a,b=tangent(u,h)
    k,k1=K[i][j],R[i][j]
    c=ceil(b*(1-k)/(1+k))
    p,q=floor(b/(1+k1)),ceil(b/(1+k))
    g=[v[i][k]-V[j][k] for k in range(n)]
    f=[V[i][k]-v[j][k] for k in range(n)]
    B=[[Z]*n for _ in range(n)]
    for x in range(n):
        for y in range(x,n):
            w=mul(g[x],f[x],g[y],f[y])
            val=a*(L if a>=0 else J)[x][y]-c*U[x][y]+(p if w>=0 else q)*w
            B[x][y]=B[y][x]=floor(val,F)
    return floor(a-c,F),B


def population(T,u,s=O,h_law=None):
    n=T[1]
    *_,graph=data_at(T)
    D=[len(x) for x in graph]
    B=[[Z]*n for _ in range(n)]
    A=Z
    for i,j in combinations(range(n),2):
        e=int(j in graph[i])
        h=Q(2+e,10) if h_law is None else h_law(i,j,e)
        a,H=row(T,i,j,u[i,j],h)
        w=s**(D[i]+D[j]-2-e)
        A+=w*a
        for k in range(n):
            for l in range(k,n):
                B[k][l]=B[l][k]=B[k][l]+w*H[k][l]
    return A,B
def proposal(T,kind="constant",grid=10000):
    C,_=Cpair(T)
    v,V,K,R,g=data_at(T)
    n=T[1]
    I=range(n)
    if kind=="constant":
        f=[1.]*n
    elif kind=="dual":
        f=[1/sqrt(C[i][i]) for i in I]
    elif kind=="diagonal":
        f=[1/float(C[i][i]) for i in I]
    elif kind=="flat":
        U=[sqrt(C[i][i]) for i in I]
        f=[U[i]-sum(U[j]*(sqrt(.5) if T[0]=="B" and max(i,j)==n-1 else .5)
             for j in g[i]) for i in I]
    elif kind=="end":
        f=[1. if len(g[i])==1 else .35 for i in I]
    else:
        f=kind
    t=[sum(float(a)*b for a,b in zip(c,f,strict=True)) for c in C]
    r=sqrt(sum(a*b for a,b in zip(t,f,strict=True)))
    X=[a/(r*sqrt(C[i][i])) for i,a in enumerate(t)]
    result={}
    for i,j in combinations(I,2):
        k=(float(K[i][j])+float(R[i][j]))/2
        a,b=X[i],X[j]
        z=1-(a*a+b*b-2*a*b*k)/(1-k*k)
        d=(1-k-(a-b)**2)/(1+k)
        u=sqrt(max(z,1e-7)/max(d,1e-7))
        result[i,j]=Q(max(1,round(grid*u)),grid)
    return result


def test(s,kind,start=9,stop=12):
    cases={}
    good=[]
    for n in range(start,stop+1):
        for t in "ABD":
            T=t,n
            u=proposal(T,kind)
            A,B=population(T,u,s)
            name=base.code(T)
            try:
                piv=conic.psd_pivots(B)
            except ValueError as ex:
                cases[name]=dict(verified=False,error=str(ex),constant=A)
                continue
            ok=A>0
            cases[name]=dict(verified=ok,constant=A,pivots=piv,tangents=u,lower_matrix=B)
            if ok:
                good.append(name)
    return good,cases


def controls(fixture):
    from .compact_all_vertices import bracket
    F,_,dot,walls,gram,V,rays,norms,selected=fixture.example()
    # Compare (1) at a prescribed tangent with the sum about the
    # centre on the entire polygon. Use the actual input heights.
    z=next(iter(selected.values()))[1]
    H=[(dot(z,v)*dot(z,v))/n for v,n in zip(rays,norms,strict=True)]
    f=[-dot(z,n) for n in walls]
    delta=-dot(z,z)
    from collections import defaultdict
    trial=defaultdict(lambda:defaultdict(lambda:F(0)))
    values=(Q(1,4),Q(1,2),O,Q(3,2),Q(3),Q(9))
    seen=0
    for p,I in enumerate(V):
        A=fixture.inverse([[gram[i][j]/2 for j in I] for i in I],F)
        q=[sum((v*f[j] for v,j in zip(row,I,strict=True)),F(0)) for row in A]
        Y=[a*a/(2*A[i][i]) for i,a in enumerate(q)]
        for i,j in combinations(range(len(I)),2):
            S=tuple(sorted(set(I)-{I[i],I[j]}))
            P=(Y[i]+Y[j]-A[i][j]*q[i]*q[j]/(A[i][i]*A[j][j]))/(
                1-A[i][j]*A[i][j]/(A[i][i]*A[j][j]))
            W=H[p]-P
            assert W.sign()>0
            k=bracket(A[i][j]*A[i][j]/(A[i][i]*A[j][j]),True)[0]
            xy=bracket(Y[i]*Y[j],True)[1]
            D=(H[p]*(1-k)-Y[i]-Y[j]+2*xy)/(O+k)
            assert D.sign()>0
            if "height" in trial[S]:
                assert trial[S]["height"]==W
            trial[S]["height"]=W
            for u in values:
                a,b=tangent(u,Z)
                trial[S][u]+=W*a-D*b
            seen+=1
    assert seen==1148 and len(trial)==316
    for group in trial.values():
        for u in values:
            assert (group["height"]*PI1-group[u]).sign()>=0
    return dict(corners=seen,polygons=len(trial),tangents=values)
