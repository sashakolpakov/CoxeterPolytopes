"""Quadratic angular certificate with all spherical components and all rank partitions."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from . import conic,compact_angular_dual as cert,compact_angular_model as am,compact_distances as base
from .compact_distances import O,Z,HALF,code
DESCRIPTION="research/global_formulation/compact_angular_flag.md"


@lru_cache(None)
def rows(T,kind):
    return cert.proposal(T,kind) if T[1]>=2 else {}


def charge(e,t,connected=False):
    return (1+e*t+(1-t)*(e if connected else O)/2)/5


@lru_cache(None)
def local(T,t,kind,connected=False):
    return cert.population(T,rows(T,kind),O,lambda i,j,e:charge(e,t,connected))


def right(u,t):
    a,b=cert.tangent(u,charge(0,t))
    return a-b,b


@lru_cache(None)
def offset_data(T):
    C,U=cert.Cpair(T)
    v,V,*_=cert.data_at(T)
    n=T[1]
    R=[[cert.floor(C[i][j]) for j in range(n)] for i in range(n)]
    S=[[cert.ceil(U[i][j]) for j in range(n)] for i in range(n)]
    N=[[cert.floor(sum(v[a][i]*v[a][j] for a in range(n))) for j in range(n)] for i in range(n)]
    W=[[cert.ceil(sum(V[a][i]*V[a][j] for a in range(n))) for j in range(n)] for i in range(n)]
    return R,S,N,W


def shift(T,B,l,cost):
    """Lower entries for B+l*C-cost*sum(v_i^t v_i)."""
    C,U,N,W=offset_data(T)
    I=range(T[1])
    return [[cert.floor(B[i][j]+l*(C if l>=0 else U)[i][j]-cost*(W if cost>=0 else N)[i][j],10**10)
        for j in I] for i in I]


def decision(A):
    try:
        piv=conic.psd_pivots(A)
    except ValueError:
        if all(v>=0 for row in A for v in row):
            return dict(entrywise_nonnegative=True)
        return None
    return dict(pivots=piv)


def all_ranks(n,t,u,kind):
    """Try one prescribed set of angular supports with the entire simply laced family."""
    types=am.scope(n,True)[2]
    allT=am.scope(n,True)[1]
    a,b=right(u,t)
    source={D:local(D,t,kind) for D in types}
    m=[Z]
    for q in range(1,n+1):
        m.append(min(m[q-D[1]]+v-a*comb(D[1],2) for D,(v,_) in source.items() if D[1]<=q))
    constants={}
    tests={}
    failures=[]
    for T in (*types,*allT):
        r=T[1]
        conn=r==n
        A,B=local(T,t,kind,conn)
        k=Z if conn else a*(comb(n,2)-comb(r,2))+m[n-r]
        cost=(a+b)*(n-r)
        H=shift(T,B,k,cost)
        status=decision(H)
        label=code(T)
        constants[label]=A+k
        if not status or A+k<=0:
            failures.append(label)
        tests[label]=dict(lower_matrix=H,certificate=status,offset=k,penalty=cost,constant=A+k,
                          supports=rows(T,kind))
    assert set(tests)=={code(T) for S in am.scope(n,True).values() for T in S}
    assert min(constants.values())==min(a*comb(n,2)+m[n],*(constants[code(T)] for T in allT))
    return dict(dimension=n,t=t,u=u,kind=kind,failed=failures,steps=m,minimum_constant=min(constants.values()),
                full_tests=tests)


def batches():
    for n in (12,11,10,9):
        for kind in ("dual","end","constant"):
            for t in (O,Q(9,10),Q(4,5),Q(7,10)):
                for u in (O,Q(9,10),Q(4,5),Q(7,10),Q(1,2)):
                    yield all_ranks(n,t,u,kind)
