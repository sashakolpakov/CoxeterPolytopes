"""Scalar rank recurrence for the flag angular inequality.

A single rank-one term couples the irreducible components.
All proposed supports are used in rational inequalities before
the positive definite test. No numerical optimization is done.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import sqrt
from itertools import combinations
from . import compact_angular_joint as joint,compact_angular_perspective as side
from . import compact_angular_dual as cert,compact_angular_model as am
from . import compact_angular_length as edge
from .compact_distances import O,Z,HALF,root

DESCRIPTION="research/global_formulation/compact_angular_schur.md"
DEN=64
D=10**9
GRID=(Q(1,10),Q(3,20),Q(1,20),Q(1,5),Z,Q(1,4))
POWERS=(1.5,1.,2.,0.75)


@lru_cache(None)
def cross(q):
    """An upper tangent to (1-2x) arctan(x/sqrt(1-2x))/2."""
    assert Z<=q<=Q(1,4)
    a,b=root(1-2*q),root(1-2*q,True)
    l,u=cert.atan(cert.floor(q/b))[0],cert.atan(cert.ceil(q/a))[1]
    A=cert.ceil((u-q*a/(1-q))/2)
    B=cert.ceil(b/(2*(1-q))-l)
    assert A>=0 and B>0
    return A,B


@lru_cache(None)
def terms(T,m):
    """Elementary angle and distance supports at this fraction of the energy."""
    assert 1<=m<=DEN
    if m%8==0:
        return joint.piece(T,m//8)
    C,N,L,K,G=joint.exact_data(T)
    n=T[1]
    I=range(n)
    A=E=Z
    B=joint.matrix(n)
    H=joint.matrix(n)
    V=side.sample(T,m,DEN)
    for i in I:
        u=min(Q(999,1000),max(Q(1,100),side.rounded(sqrt(V[i]))))
        a,b=edge.prices(C[i][i],u)
        E+=a
        for h in I:
            for j in range(h,n):
                H[h][j]=H[j][h]=H[h][j]+a*C[h][j]-b*N[i][h][j]
    for i,j in combinations(I,2):
        u,v=side.anchor(T,i,j,m,DEN)
        a,p,q=side.support(K[i][j],u,v)
        A+=a
        for h in I:
            for k in range(h,n):
                B[h][k]=B[k][h]=B[h][k]+(a+p+q)*L[i,j][h][k]-(p+q)*C[h][k]+p*N[i][h][k]+q*N[j][h][k]
    return A,B,E,H


@lru_cache(None)
def heights(T):
    C,N,L,K,G=joint.exact_data(T)
    I=range(T[1])
    V=cert.data_at(T)[1]
    return C,[sum((V[i][k] for i in I),Z) for k in I],[
                 [sum((N[i][j][k] for i in I),Z) for k in I] for j in I]


@lru_cache(None)
def local(T,m,pen,t,connected):
    """Coefficient of H^2 and the remaining quadratic on the component."""
    r=T[1]
    C,X,N=heights(T)
    A,B,E,H=terms(T,m)
    paid,M=joint.angles_paid(T,t,connected)
    a=A+pen*E-paid
    I=range(r)
    Y=[[B[i][j]+pen*H[i][j]-M[i][j]-a*C[i][j] for j in I] for i in I]
    return a,Y


@lru_cache(40000)
def cost(n,T,m,pen,t,q):
    r=T[1]
    I=range(r)
    a,Y=local(T,m,pen,t,r==n)
    C,L,N=heights(T)
    alpha,beta=cross(q)
    gamma=cert.PI0/4-joint.law.charge(0,t,False)*cert.PI1
    w=gamma*(n-r)
    a=a+(gamma-alpha)*r*(n-r)/2
    Z0=[[Y[i][j]-w*N[i][j]+(beta/2)*L[i]*L[j] for j in I] for i in I]
    return a,Z0


def bordered(A,L):
    """Verify positive pivots and compute L^t A^-1 L by fraction-free elimination."""
    n=len(A)
    V=[[*r,x] for r,x in zip(A,L,strict=True)]+[[*L,0]]
    prev=1
    for k in range(n):
        p=V[k][k]
        if p<=0:
            return None
        for i in range(k+1,n+1):
            for j in range(i,n+1):
                z=(p*V[i][j]-V[k][i]*V[k][j])
                y,b=divmod(z,prev)
                assert not b
                V[i][j]=y
        prev=p
    return Q(-V[n][n],prev*D)


@lru_cache(150000)
def norm(n,T,m,pen,t,q,v):
    C,L,N=heights(T)
    B=cost(n,T,m,pen,t,q)[1]
    I=range(T[1])
    # Replace L by its upward grid approximation consistently in both
    # terms of the cross sum. The positive diagonal term already uses the
    # original upper approximation and therefore remains a lower bound.
    M=[[int((D*B[i][j]+v*C[i][j])//1) for j in I] for i in I]
    z=bordered(M,[-int((-D*x)//1) for x in L])
    if z is None:
        return None
    assert z>=0
    return cross(q)[1]*z/2


def recurrence(r,c,highest,prices,f):
    """Condition on one occurrence of largest rank. All types of that rank are possible."""
    zero=Q(0)
    U={(0,0):zero}
    for j in range(c-1):
        for rank in range(r-highest+1):
            if (rank,j) not in U:
                continue
            for T,a in prices.items():
                v=rank+T[1]
                if v>r-highest:
                    continue
                key=v,j+1
                score=a+U[rank,j]
                U[key]=score if key not in U else f(U[key],score)
    return U[r-highest,c-1]+f(a for T,a in prices.items() if T[1]==highest)


@lru_cache(None)
def possible(n,c,r):
    assert (n+c-1)//c<=r<=n-c+1
    return tuple(T for T in am.scope(n,True)[c] if T[1]==r or
           (c>=2 and T[1]<r and c-2<=n-r-T[1]<=(c-2)*r))


def levels(n,c,r,power):
    types=possible(n,c,r)
    denom=r**power+((c-1)*((n-r)/(c-1))**power if c>=2 else 0)
    return {T:min(DEN,max(1,round(DEN*T[1]**power/denom))) for T in types}


def test(n,c,r,S,pen,t,q):
    amounts={T:cost(n,T,m,pen,t,q)[0] for T,m in S.items()}
    A=recurrence(n,c,r,amounts,min)
    v=int(A*D//1)
    if v<=0:
        return None
    costs={T:norm(n,T,m,pen,t,q,v) for T,m in S.items()}
    if any(x is None for x in costs.values()):
        return None
    w=recurrence(n,c,r,costs,max)
    # Giving 1 or less proves the assertion with a strictly positive
    # coefficient of the original squared timelike norm.
    return dict(maximum=w,positive_constant=Q(v,D),q=q,
                supports={am.join(T):m for T,m in S.items()})


def check(n,pen=HALF,t=O):
    checked=[]
    blocked=[]
    worst=Z
    for c in range(1,n+1):
        for r in range((n+c-1)//c,n-c+2):
            best=None
            for power in POWERS:
                S=levels(n,c,r,power)
                for q in GRID:
                    w=test(n,c,r,S,pen,t,q)
                    if w is not None and (not best or w["maximum"]<best["maximum"]):
                        best=w
                    if (best and best['maximum']<=1) or c==1:
                        break
                if (best and best['maximum']<=1) or c==1:
                    break
            if best is None or best["maximum"]>1:
                blocked.append([c,r,None if not best else round(float(best['maximum']),6)])
            else:
                worst=max(worst,best["maximum"])
            checked.append(dict(components=c,largest=r,proof=best))
    print("Rank comparison",n,pen,t,len(checked)-len(blocked),"/",len(checked),blocked[:12],flush=True)
    return dict(n=n,penalty=pen,bond_fraction=t,blocked=blocked,all_verified=not blocked,
                worst_verified=worst,checked=checked)
