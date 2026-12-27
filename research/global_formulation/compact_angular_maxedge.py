"""One common projection on each edge, with arbitrary retaining diagrams."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

DESCRIPTION="research/global_formulation/compact_angular_maxedge.md"


def constants():
    u,v,w=Q("0.1123"),Q("0.1279"),Q("0.122")
    def q_inv(a):
        return 4*a*(1+a)
    def R_inv(a):
        return 4*a/(1-a)**2
    def g(c):
        return 1/(4*(c*c-1))
    assert q_inv(u)<Q(1,2) and 3*q_inv(v)**2<1
    assert Q(1,5)>v and (4*Q(".309")+1)**2<5
    assert 2*R_inv(v)**2<1
    assert u+7*v>1 and 2*u+6*v<1 and u+w+6*v>1
    c=Q(5,4)
    assert c*g(c)>Q(1,2)
    c=Q("1.195")
    assert 2*(c*g(c))**2<1 and g(c)>Q(".58")
    c=Q("1.16")
    assert 2*w<(1+c) and R_inv(2*w/(1+c))<Q(".58")
    assert g(c)>Q(".72")>R_inv(w)
    assert 9*u>1 and 7*u+Q(".309")>1
    assert 4*u+Q(4,6)>1
    c=Q("1.26")
    assert 1+2*(1-u)/7<c and 16*(c*g(c))**2>3
    assert 1-2*u-5*v<Q(".136")<Q(1,7)
    assert q_inv(Q(".136"))<Q(2,3)
    assert Q(3,4)-Q(1,2)<Q(1,2)
    return dict(prices=[u,v,w],edge_upper=Q(5,4),two_simple=u+w+6*v,
                one_simple=u+7*v,flag_cost=Q(4,6)+4*u)


def measured(fixture):
    F,data,dot,walls,G,V,P,norms,actual=fixture.example()
    zero,one=F(0),F(1)
    z0=[F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"]]
    idx={frozenset(A):p for p,A in enumerate(V)}
    assert len(idx)==len(V)==41
    @lru_cache(None)
    def face(S):
        return frozenset(p for A,p in idx.items() if S<=A)
    @lru_cache(None)
    def inv(S):
        a=tuple(sorted(S))
        return fixture.inverse([[G[i][j] for j in a] for i in a],F)
    @lru_cache(None)
    def corner(S,i,j):
        C=inv(S)
        x,y=([G[t][h] for t in sorted(S)] for h in (i,j))
        k=-G[i][j]+fixture.bilinear(x,C,y)
        r,s=(F(2)-fixture.bilinear(w,C,w) for w in (x,y))
        assert k.sign()>=0 and r.sign()>0 and s.sign()>0
        c=k*k/(r*s)
        assert (one-c).sign()>0
        return c
    E=sorted({A-{i} for A in idx for i in A},key=lambda e:tuple(sorted(e)))
    assert len(E)==164 and all(len(face(e))==2 for e in E)
    counts=Counter()
    totals=Counter()
    observed=set()
    def ge(a,b):
        return (a-b).sign()>=0
    for run,z in enumerate([z0]+[v[1] for _,v in sorted(actual.items())]):
        f=[-dot(z,w) for w in walls]
        delta=-dot(z,z)
        assert delta.sign()>0 and all(t.sign()>0 for t in f)
        @lru_cache(None)
        def height(S):
            v=[f[i] for i in sorted(S)]
            return delta+fixture.bilinear(v,inv(S),v)
        @lru_cache(None)
        def local(R):
            sides=[e for e in E if R<=e]
            m=len(sides)
            assert m==len(face(R))>=3
            H=height(sides[0])
            for e in sides:
                if ge(height(e),H):
                    H=height(e)
            return H,m
        M=height(E[0])
        for e in E:
            if ge(height(e),M):
                M=height(e)
        for S in E:
            Z=height(S)
            if Z==M:
                observed.add(S)
                counts["global_maxima"]+=1
                # Every projected point is checked against every other wall.
                C=inv(S)
                v=[f[i] for i in sorted(S)]
                b=[sum((c*t for c,t in zip(row,v,strict=True)),zero) for row in C]
                assert all(t.sign()>0 for t in b)
                Y=[w+sum((t*walls[i][j] for i,t in zip(sorted(S),b,strict=True)),zero)
                   for j,w in enumerate(z)]
                assert -dot(Y,Y)==Z
                assert all(dot(Y,w).sign()==(0 if i in S else -1) for i,w in enumerate(walls))
                for p in face(S):
                    j,=set(V[p])-S
                    assert sum(G[i][j].sign()<0 for i in S)<=2
                    for i in S:
                        assert ge(Z,height((S-{i})|{j}))
                        counts["exchanges"]+=1
            for r,i in enumerate(sorted(S)):
                R=S-{i}
                H,m=local(R)
                if Z!=H:
                    continue
                totals[m]+=1
                a=one-height(R)/Z
                assert a.sign()>0 and (one-a).sign()>0
                x=sum((t*f[j] for j,t in zip(sorted(S),inv(S)[r],strict=True)),zero)
                assert a*Z*inv(S)[r][r]==x*x
                if m>=5:
                    assert ge(a,F(-Q(1,4),Q(1,4)))
                    counts["five"]+=1
                elif m==4:
                    B=4*a*(one+a)
                    cos2=[corner(R,*sorted(set(V[p])-R)) for p in face(R)]
                    assert any(k.sign()>0 for k in cos2)
                    for k in cos2:
                        assert ge(B*B,k)
                        counts["single_corner"]+=1
                    for k,l in combinations(cos2,2):
                        # 2 arccos(a)+2 arccos((1+k)a-k)<=2 pi, k=min(k1,k2).
                        assert ge(4*a*a,(one-a)*(one-a)*(k if ge(l,k) else l))
                        counts["two_corners"]+=1
        print("centre",run,"maximal edges",counts["global_maxima"],"prices",dict(totals),flush=True)
    return dict(centres=1+len(actual),edges=len(E),distinct_maxima=len(observed),
                local_maxima=dict(totals),counts=dict(counts))
