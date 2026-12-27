"""The same angular and length weights in all ranks after compact descent.

These are scalar comparisons with rational supports. No optimization
or data from a floating point solver is involved.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import sqrt
from . import compact_angular_dual as trig,compact_angular_perspective as angle
from . import compact_angular_length as length,compact_angular_schur as pivot
from .compact_distances import O,Z,HALF,root

DESCRIPTION="research/global_formulation/compact_angular_tail.md"
GRID=10**10
DIM0=13
DIM1=32
DEN=64


@lru_cache(None)
def data(T):
    r=T[1]
    I=range(r)
    graph=trig.data.graph(*T)
    G=[[O if i==j else -HALF if j in graph[i] else Z for j in I] for i in I]
    C,U=trig.Cpair(T)
    assert C==U
    for i in I:
        for j in I:
            assert C[i][j]-sum((C[k][j] for k in graph[i]),Z)/2==(i==j)
    if T[0]=='A':
        assert all(C[i][j]==Q(2*(min(i,j)+1)*(r-max(i,j)),r+1) for i in I for j in I)
    return C,G,graph


@lru_cache(None)
def internal(T,m):
    """A*H^2 - v'Mv in coordinates v=Cf. Edge coefficient 1/2."""
    C,G,graph=data(T)
    I=range(T[1])
    sample=angle.sample(T,m,DEN)
    A=Z
    M=[[Z]*len(I) for i in I]
    for i in I:
        t=min(Q(999,1000),max(Q(1,100),angle.rounded(sqrt(sample[i]))))
        a,b=length.prices(C[i][i],t)
        A+=a/2
        M[i][i]+=b/(2*C[i][i])
    for i,j in combinations(I,2):
        u,v=angle.anchor(T,i,j,m,DEN)
        k=root(C[i][j]**2/(C[i][i]*C[j][j]))
        w,p,q=angle.support(k,u,v)
        g=w-trig.PI1*(1+int(j in graph[i]))/5
        A+=g
        # Invert the unnormalized principal inverse on these marks.
        den=C[i][i]*C[j][j]-C[i][j]**2
        assert den>0
        h=(g+p+q)/den
        M[i][i]+=h*C[j][j]-p/C[i][i]
        M[j][j]+=h*C[i][i]-q/C[j][j]
        M[i][j]=M[j][i]=-h*C[i][j]
    return A,M


@lru_cache(None)
def right(x,y):
    """A*H^2 - B*X_i^2 - C*X_j^2 across components."""
    z=max(1.e-6,1-x-y)
    a,b,c=angle.support(Z,angle.rounded(sqrt(x/z)),angle.rounded(sqrt(y/z)))
    g=a-trig.PI1/5
    return g,g+b,g+c


def test(T,m,w,paid):
    """Test paid*G-M-diag(w_i/C_ii) at an entrywise lower rounding."""
    if paid<=0:
        return False
    C,G,_=data(T)
    M=internal(T,m)[1]
    I=range(T[1])
    L=[[int((GRID*(paid*G[i][j]-M[i][j]-(w[i]/C[i][i] if i==j else Z)))//1)
            for j in I] for i in I]
    return pivot.bordered(L,[0]*len(I)) is not None


def minimum(k,choices):
    dp=[Z]
    for h in range(1,k+1):
        dp.append(min(dp[h-T[1]]+v for T,v in choices.items() if T[1]<=h))
    return dp


def types(n,r):
    assert 1<=r<=n
    if n>=DIM0:
        return [('A',r)]
    return [('A',r)]+([('D',r)] if r>=4 else [])+([('E',r)] if 6<=r<=8 else [])


def support(n,T,m,y,small):
    r=T[1]
    k=n-r
    pairs=[right(x,y) for x in angle.sample(T,m,DEN)] if k else []
    fixed=internal(T,m)[0]+k*sum((a for a,b,c in pairs),Z)
    leader=[k*b for a,b,c in pairs] if k else [Z]*r
    charge=sum((c for a,b,c in pairs),Z)
    a,b,c=right(y,y)
    assert b==c
    costs={V:internal(V,t)[0]+a*V[1]*(k-V[1])/2 for V,t in small.items()}
    dp=minimum(k,costs)
    floor=fixed+dp[k]
    if not test(T,m,leader,floor):
        return None
    for V,t in small.items():
        d=V[1]
        assert d<=min(k,r)
        if not test(V,t,[charge+(k-d)*b]*d,fixed+costs[V]+dp[k-d]):
            return None
    return floor


def level(x):
    return min(DEN,max(1,round(DEN*x)))


def propose(n,r):
    k=n-r
    others=[T for d in range(1,min(r,k)+1) for T in types(n,d)]
    if not k:
        yield DEN,.1,{}
        return
    for power,rate in [(1,1.),(1.5,1.),(2,1.),(1,.5),(1.5,.5),(1.5,1.5),(2,.5),(.75,1.)]:
        divisor=r**power+k
        m=level(r**power/divisor)
        y=max(.001,min(.475,round(rate/divisor,4)))
        yield m,y,{T:level(T[1]**power/divisor) for T in others}


def run(n):
    detail=[]
    failures=[]
    for r in range(1,n+1):
        for T in types(n,r):
            for j,(m,y,small) in enumerate(propose(n,r)):
                f=support(n,T,m,y,small)
                if f is not None:
                    detail.append(dict(leader=T,alternative=j,m=m,y=str(y),
                                       other={''.join(map(str,t)):l for t,l in small.items()},floor=f))
                    break
            else:
                failures.append(T)
    print('Vertex support',n,len(detail),'open',failures,flush=True)
    return dict(n=n,proof=detail,open=failures)


def tail():
    """The explicit tangent to the mean squared rank at the endpoint."""
    # Write n=32+u, k=n-r, s >= (n+k-1)/2.
    # V/H^2 >= 3/40 * ((n+k-1)*(n+k-29)/4)
    #            - k/4 - 3/8*(9/2+u/32).
    # Check the constant, two linear coefficients and the square.
    assert DIM1==32 and trig.PI0>3
    h=sum(Q(1,j) for j in range(1,33))
    assert h<Q(9,2)
    a=DIM1-1
    b=DIM1-29
    c=Q(3,40)*Q(a*b,4)-Q(27,16)
    d=Q(3*(a+b),160)
    poly=dict(constant=c,u=d-Q(3,256),k=d-Q(1,4),square=Q(3,160))
    assert all(w>0 for w in poly.values())
    return dict(start=DIM1,H32=h,coefficients=poly)
