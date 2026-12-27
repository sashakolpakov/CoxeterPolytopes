"""Face counts and common squared heights. See compact_angular_walks.md."""
from collections import defaultdict,Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations,chain
from math import comb
from . import compact_angular_model as am,compact_angular_dual as cert,compact_distances as base,data
from .compact_distances import O,Z,HALF,Row
from .compact_angular_model import BIG,up,down,join,linear_sum

DESCRIPTION="research/global_formulation/compact_angular_walks.md"


def subsets(L):
    a=tuple(sorted(L))
    return chain.from_iterable(combinations(a,h) for h in range(len(a)+1))


def connected(G):
    """Complete connected subsets of a spherical tree from growth by one vertex."""
    waiting={frozenset([i]) for i in range(len(G))}
    while waiting:
        after=set()
        for J in sorted(waiting,key=lambda s:tuple(sorted(s))):
            yield tuple(sorted(J))
            after.update(J|{i} for i in set().union(*(G[a] for a in J))-J)
        waiting=after


@lru_cache(None)
def principal(T,J):
    """An inverse on a subset with all entries extended by zero."""
    I=range(T[1])
    G=data.graph(*T)
    answer=[]
    for upper in (False,True):
        r=len(J)
        A=[[Q(i==k) for k in J]*2 for i in J]
        for x,i in enumerate(J):
            for y,j in enumerate(J):
                if j in G[i]:
                    edge=max(i,j)
                    if T[0]=="H" and edge==1:
                        b=(O+base.root(5,upper))/4
                    elif T[0]=="B" and edge==T[1]-1 or T[0]=="F" and edge==2:
                        b=base.root(HALF,upper)
                    else:
                        b=HALF
                    A[x][y]=-b
        for x in range(r):
            h=A[x][x]
            assert h>0
            A[x]=[q/h for q in A[x]]
            for y in range(r):
                if x!=y and A[y][x]:
                    A[y]=[a-A[y][x]*b for a,b in zip(A[y],A[x],strict=True)]
        B=[[Z]*len(I) for _ in I]
        for x,i in enumerate(J):
            for y,j in enumerate(J):
                B[i][j]=(cert.ceil if upper else cert.floor)(A[x][r+y])
        answer.append(B)
    return answer


@lru_cache(None)
def coefficients(T):
    """Lower and upper matrices at each nonempty support, including singletons."""
    assert T!=BIG
    G=data.graph(*T)
    I=range(len(G))
    B={}
    for J in connected(G):
        U=set(J)
        L=[i for i in J if len(G[i]&U)<=1]
        assert 1<=len(L)<=3
        A=[[[Z]*len(G) for _ in I] for _ in (0,1)]
        for K in subsets(L):
            a,b=principal(T,tuple(i for i in J if i not in K))
            plus=len(K)%2==0
            for i in J:
                for j in J:
                    A[0][i][j]+=a[i][j] if plus else -b[i][j]
                    A[1][i][j]+=b[i][j] if plus else -a[i][j]
        for i in J:
            for j in J:
                A[0][i][j]=max(Z,A[0][i][j])
                assert A[0][i][j]<=A[1][i][j]
        B[J]=A
    low,hi=cert.Cpair(T)
    for i in I:
        for j in I:
            assert sum(A[0][i][j] for A in B.values())<=hi[i][j]
            assert sum(A[1][i][j] for A in B.values())>=low[i][j]
    return B


def b(a):
    return Q(a*(a-2)+a%2,8)


def linear(v):
    return sum(v,Row())


def term(M,S):
    return linear((1 if i==j else 2)*M[i][j]*S[i,j] for i,j in S)

def odd_weights(p):
    """A component basis for the parity correction, with no new coordinates."""
    s=p.obj if p.n%2 else Row()
    for (c,T),(m,e) in p.pop.items():
        if T==BIG:
            if p.n%2:
                k=down((O+base.root(5))/4)
                s+=down(k*k)*e
            continue
        S={(i,j):p.V[join("wall",c,T,i,j)] for i in range(T[1]) for j in range(i,T[1])}
        A=coefficients(T)
        for i,j in S:
            a=sum((R[0][i][j] for J,R in A.items() if (p.n-len(J))%2),Z)
            s+=(2 if i!=j else 1)*down(a)*S[i,j]
    return s


def add_count(p):
    """Use the consequence of (2) eliminating the actual angular integrals."""
    B=linear(p.corner[r,"height"] for r in range(1,p.n-1))
    Q4=linear(p.V[join("quadrilaterals",r)] for r in range(1,p.n-1))
    T3=Row() if p.light else linear(p.V[join("triangles",r)] for r in range(1,p.n-1))
    p.ge("walk_height_count",8*(2*T3+Q4)-2*B+5*p.edges-5*odd_weights(p))


def control(fixture):
    """Check walk masses on each measured component, then all incidence identities."""
    F,_,dot,walls,G,V,rays,norms,seeds=fixture.example()
    z=next(iter(seeds.values()))[1]
    delta=-dot(z,z)
    f=[-dot(z,n) for n in walls]
    n=8
    U=sorted({t for q in am.scope(8,False).values() for t in q})
    weights={():delta}
    subset_slots=0
    shared=Counter()
    faces=defaultdict(set)
    observed=defaultdict(lambda:F(0))
    def Z2(J):
        K=sorted(J)
        A=fixture.inverse([[G[i][j]/2 for j in K] for i in K],F) if K else []
        return delta+sum((f[i]*f[j]*A[x][y]/2 for x,i in enumerate(K) for y,j in enumerate(K)),F(0))
    def remember(J,val):
        assert val.sign()>=0
        key=tuple(sorted(J))
        assert key not in weights or weights[key]==val
        weights[key]=val
    for v,I in enumerate(V):
        local={():delta}
        for T,L in am.match_components(I,G,U):
            if T==BIG:
                y=Z2(L)-delta
                unit=sum((f[i]*f[i]/2 for i in L),F(0))
                k=down((1+base.root(5))/4)
                assert (y*(1-k*k)-unit).sign()>=0
                for i in L:
                    local[i,]=f[i]*f[i]/2
                local[L]=y-unit
                continue
            for J,(A,B) in coefficients(T).items():
                K=tuple(sorted(L[i] for i in J))
                val=Z2(K)-sum((x for H,x in local.items() if set(H)<=set(K)),F(0))
                def value(C):
                    return sum((f[L[i]]*f[L[j]]*C[i][j]/2 for i in J for j in J),F(0))
                assert (val-value(A)).sign()>=0 and (value(B)-val).sign()>=0
                local[K]=val
                subset_slots+=1
        for J,u in local.items():
            remember(J,u)
            observed[n-len(J)]+=u
        for H in subsets(I):
            if len(H)<n-2:
                continue
            s=set(H)
            total=sum((val for K,val in local.items() if set(K)<=s),F(0))
            assert total==Z2(H)
            faces[tuple(sorted(H))].add(v)
            shared[n-len(H)]+=1
        assert sum(local.values(),F(0))==dot(z,rays[v])*dot(z,rays[v])/norms[v]
    Inc={a:F(0) for a in range(3)}
    face_total=F(0)
    for H,VF in faces.items():
        r=n-len(H)
        m=len(VF)
        W=Z2(H)
        Inc[r]+=W*m
        if r==2:
            face_total+=W
    assert shared=={0:41,1:328,2:1148}
    for j in range(3):
        assert Inc[j]==sum((mass*comb(a,j) for a,mass in observed.items()),F(0))
    lower=sum((mass*b(a) for a,mass in observed.items()),F(0))
    assert (face_total-lower).sign()>0
    return dict(vertices=len(V),shared_incidences=dict(shared),component_support_tests=subset_slots,
          weights=len(weights),rank_distribution={a:(x/Inc[0]).encoded() for a,x in observed.items()},
          face_mass=(face_total/Inc[0]).encoded(),lower=(lower/Inc[0]).encoded(),
          coarse_lower=((2*Inc[2]-Inc[1])/(8*Inc[0])).encoded())
