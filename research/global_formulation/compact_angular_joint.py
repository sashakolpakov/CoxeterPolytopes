"""Explicit flag comparison with the two perpendicular distances at each corner.

Every contraction is checked exactly. The proposal values are only choices of
tangent points, with no constraints on the original centre.
"""
from functools import lru_cache
from fractions import Fraction as Q
from math import comb,sqrt
from itertools import combinations,product
import numpy as np
from . import compact_angular_energy as old,compact_angular_flag as law
from . import compact_angular_perspective as side,compact_angular_length as edge
from . import compact_angular_model as am,compact_angular_dual as cert,compact_distances as base,conic
from .compact_distances import O,Z,HALF,code
DESCRIPTION="research/global_formulation/compact_angular_joint.md"
D=10**7
F=10**9
R=512
INF=10**15


@lru_cache(None)
def exact_data(T):
    # Rational ADE model, with no perturbation of the inverse or squared heights.
    n=T[1]
    I=range(n)
    C,U=cert.Cpair(T)
    assert C==U and T[0] in "ADE"
    v,V,K,M,G=cert.data_at(T)
    N=[[[C[a][i]*C[a][j]/C[a][a] for j in I] for i in I] for a in I]
    L={}
    for h,k in combinations(I,2):
        A=C
        for b in (h,k):
            assert A[b][b]>0
            A=[[A[i][j]-A[i][b]*A[b][j]/A[b][b] for j in I] for i in I]
        assert all(A[i][j]>=0 for i in I for j in I)
        L[h,k]=A
    return C,N,L,K,G


def matrix(n):
    return [[Z]*n for i in range(n)]


@lru_cache(None)
def piece(T,m):
    C,N,L,K,G=exact_data(T)
    n=T[1]
    I=range(n)
    A=Z
    B=matrix(n)
    e=Z
    H=matrix(n)
    V=side.sample(T,m,8)
    for i in I:
        u=min(Q(999,1000),max(Q(1,100),side.rounded(sqrt(V[i]))))
        a,b=edge.prices(C[i][i],u)
        e+=a
        for h in I:
            for j in I:
                H[h][j]+=a*C[h][j]-b*N[i][h][j]
    for i,j in combinations(I,2):
        u,v=side.anchor(T,i,j,m,8)
        a,p,q=side.support(K[i][j],u,v)
        A+=a
        for h in I:
            for k in range(h,n):
                B[h][k]=B[k][h]=B[h][k]+(a+p+q)*L[i,j][h][k]-(p+q)*C[h][k]+p*N[i][h][k]+q*N[j][h][k]
    return A,B,e,H


@lru_cache(None)
def angles_paid(T,t,conn):
    C,N,L,K,G=exact_data(T)
    n=T[1]
    I=range(n)
    P=Z
    M=matrix(n)
    for i,j in combinations(I,2):
        charge=cert.PI1*law.charge(int(j in G[i]),t,conn)
        P+=charge
        for h in I:
            for k in I:
                M[h][k]+=charge*L[i,j][h][k]
    return P,M


@lru_cache(None)
def linear_bounds(T,t,conn,price):
    C=exact_data(T)[0]
    I=range(T[1])
    a,M=angles_paid(T,t,conn)
    ans=[]
    for m in range(9):
        A,B,e,H=piece(T,m)
        left=A-a+price*e
        cost=[[cert.floor(B[i][j]-M[i][j]+price*H[i][j],F) for i in I] for j in I]
        b=old.minor(cost,C)
        # Thus the total contribution of this component is >=
        # left * (1-rho) + b*rho. Endpoint rounding uses rho in [0,1].
        ans.append((left*D//1,b*D//1))
    return tuple(ans)


@lru_cache(None)
def table(t):
    """Cross lower support table, directed to integral arithmetic on the mesh."""
    assert 0<=t<=1
    U=np.arange(R+1,dtype=np.int64)
    tab=np.full((R+1,R+1),-INF,dtype=np.int64)
    r=law.charge(0,t)*cert.PI1
    grid=(1,2,4,6,8,10,12,16,20,24,32,40,56,80,112,176,256)
    for i,j in product(grid,repeat=2):
        a,p,q=side.support(Z,Q(i,32),Q(j,32))
        a-=r
        cost=a*D//1
        w=max(0,-(-(a+q)*D//1))
        v=max(0,-(-(a+p)*D//1))
        assert max(abs(cost),w,v)<10**11
        # cost - w*x/R - v*y/R, with x,y upper bins
        np.maximum(tab,cost-(w*U[:,None]+v*U[None,:]+R-1)//R,out=tab)
    assert np.all(tab==tab.T)
    return tab


@lru_cache(None)
def exposure(T,m,K):
    # Sorted addition, compare the entire earlier aggregate using
    # its largest admissible lambda.
    c=old.cap(T)
    r=T[1]
    earlier=max((old.cap(U) for U in am.scope(12,True)[2] if U[1]<=m),default=Z)
    def upper(w,n):
        return np.array([-(-w*(i+1)*R//(K*n)) for i in range(K)],dtype=np.int64)
    return upper(c,r),upper(min(c,earlier),max(1,m))


def cost_bounds(T,t,conn,price,K):
    A=linear_bounds(T,t,conn,price)
    i=np.arange(K,dtype=np.int64)
    assert max(max(abs(a),abs(b)) for a,b in A)<10**11
    return np.maximum.reduce([a+(b-a)*(i+int(b<a))//K for a,b in A])


def check(n,t,price,K=48):
    assert 4<=K<=1024 and price>=0
    types=am.scope(n,True)[2]
    conn=am.scope(n,True)[1]
    M=np.full((n+1,K),INF,dtype=np.int64)
    M[0,0]=0
    previous=np.zeros((n+1,K),dtype=object)
    order=sorted(types,key=lambda v:(old.cap(v),v))
    a,b=np.tril_indices(K)
    i,j=b,a-b
    # i is the extra share, j the accumulated one. The last addition
    # can cross one grid point in either direction of the minimization.
    keys=table(t)
    for T in order:
        r=T[1]
        u=cost_bounds(T,t,False,price,K)
        for m in range(n-r+1):
            if M[m].min()>=INF:
                continue
            if not m:
                scores=u
                q=np.arange(K)
                h=np.zeros(K,dtype=np.int64)
            else:
                x,y=exposure(T,m,K)
                w=u[i]+M[m,j]+m*r*keys[x[i],y[j]]
                assert np.max(np.abs(w))<2*INF
                w=np.where(M[m,j]>=INF,INF,w)
                # Group by the sum of the two interval indices.
                k=np.arange(K,dtype=np.int64)
                f=k*(k+1)//2
                scores=np.minimum.reduceat(w,f)
                q=np.array([int(np.argmin(w[o:o+z+1])) for z,o in enumerate(f)])
                h=k-q
                move=np.r_[False,scores[:-1]<scores[1:]]
                scores[1:]=np.minimum(scores[1:],scores[:-1])
                for v in (q,h):
                    v[move]=np.roll(v,1)[move]
            mask=scores<M[m+r]
            idx=np.where(mask)[0]
            for k in idx:
                previous[m+r,k]=(previous[m,h[k]] or [])+[(code(T),int(q[k]),int(h[k]),int(k),int(scores[k]))]
            M[m+r,mask]=scores[mask]
    a=int(M[n].argmin())
    best=int(M[n,a])
    cases={code(T):int(cost_bounds(T,t,True,price,K).min()) for T in conn}
    return dict(n=n,t=t,price=price,mesh=K,disconnected=best,connected=cases,
                minimum=min(best,*cases.values()),path=previous[n,a],scale=D)
