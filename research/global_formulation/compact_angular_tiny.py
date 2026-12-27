"""Wall contacts of groups with at least one edge of tanh length at most 1/2.

Only sums on individual touched spherical components enter the test.
There is no designated forest or polygon list.
"""
from fractions import Fraction as Q
from math import factorial
from collections import Counter
from functools import lru_cache
from itertools import combinations
from . import compact_angular_affine as af,compact_angular_dual as trig
from .compact_angular_affine import am,alg,sh
from .compact_distances import root,O,Z
DESCRIPTION="research/global_formulation/compact_angular_tiny.md"


@lru_cache(None)
def bounds(x):
    a=b=Z
    for h,w in zip(alg.D,x[1:],strict=True):
        c,d=Q(w,x[0])*root(h),Q(w,x[0])*root(h,True)
        a+=min(c,d)
        b+=max(c,d)
    return a,b


@lru_cache(None)
def cosine(m):
    if m<=6:
        return bounds(alg.C[m])
    def approx(q,n):
        return sum(((-1)**j*q**(2*j)/factorial(2*j) for j in range(n+1)),Z)
    assert 7<=m<=10
    lo=trig.floor(approx(trig.PI1/m,9),10**12)
    hi=trig.ceil(approx(trig.PI0/m,8),10**12)
    assert Q(9,10)<lo<=hi<1 and (m!=10 or 9*lo*lo>8)
    return lo,hi


@lru_cache(None)
def height(T,i,m):
    """Two closed intervals for the full contribution and the part lost on deleting j."""
    B=alg.dual(sh.graph(T,5))
    a,b=cosine(m)
    if m in (3,4,6):
        u=v={3:Q(1,4),4:Q(1,2),6:Q(3,4)}[m]
    else:
        u,v=a*a,b*b
    x,y=bounds(B[i][i])
    marks=[]
    for j in range(T[1]):
        c,d=bounds(B[i][j])
        t,s=bounds(B[j][j])
        assert c>0 and s>=t>=1
        marks.append((u*c*c/s,v*d*d/t))
    return u*x,v*y,tuple(marks)


@lru_cache(None)
def placements(T):
    B=sh.graph(T,5)
    out=set()
    for f in sh.sym(T):
        assert sorted(f)==list(range(T[1]))
        assert all(B[i][j]==B[f[i]][f[j]] for i,j in combinations(range(T[1]),2))
        out.add(tuple(f))
    assert tuple(range(T[1])) in out
    return tuple(sorted(out))


def letters(n):
    types=tuple(D for D in am.data.finite_types() if D[1]<=n)
    assert set(types)=={(s,r) for s,a,b in (("A",1,n),("B",2,n),("D",4,n),("E",6,8),
                                           ("F",4,4),("H",3,4),("I",2,2)) for r in range(a,b+1)}
    for T in types:
        for i in range(T[1]):
            if min(f[i] for f in placements(T))!=i:
                continue
            for m in range(3,10):
                if height(T,i,m)[0]<=Q(4,3):
                    yield T,i,m


def solid(group):
    # Reject only an exactly singular principal submatrix in the known field.
    return not af.singular(tuple((T,5,0,((i,m),)) for T,i,m in group if m<=6))


def candidates(n,stats,limit):
    nodes=sorted(letters(n),key=lambda D:height(*D)[0])
    stats["letters"]=len(nodes)
    def step(pos,group,left,x,y):
        if y>1:
            g=max(Z,x-1)
            G=y-1
            pieces=[height(*q) for q in group]
            longest=max(a[1] for a in pieces)
            if min(a[1] for a in pieces)<=g or longest*limit<g:
                return
            stats["possible_norms"]+=1
            masks=[sum(1<<i for i,(a,b) in enumerate(z[2]) if a>G)
                   for z in pieces]
            # In addition every positive contact is a mark by the short edge lemma.
            masks=[u|(1<<i) for u,(T,i,m) in zip(masks,group,strict=True)]
            if sum(u.bit_count() for u in masks)>4:
                return
            if all(u.bit_count()==T[1] for u,(T,i,m) in zip(masks,group,strict=True)):
                return
            if solid(group):
                stats["first_walls"]+=1
                yield tuple((*D,u) for D,u in zip(group,masks,strict=True)),g,G,n-left
        if not left or len(group)>=4:
            return
        for j in range(pos,len(nodes)):
            D=nodes[j]
            r=D[0][1]
            a,b,_=height(*D)
            if x+a>Q(4,3):
                break
            if r<=left:
                yield from step(j,group+(D,),left-r,x+a,y+b)
    return tuple(step(0,(),n,Z,Z))


@lru_cache(None)
def links(h,w):
    T,i,m,u=h
    U,j,v,d=w
    if T!=U:
        return ()
    A=alg.dual(sh.graph(T,5))
    x,y=cosine(m)
    b,c=cosine(v)
    L=set()
    for f in placements(T):
        if any((d>>i1)&(u>>f[i1])&1 for i1 in range(T[1])):
            continue
        z,Z1=bounds(A[i][f[j]])
        L.add((x*b*z,y*c*Z1))
    return tuple(sorted(L))


def compatible(n,h,w):
    a,g,G,r=h
    b,q,Q1,s=w
    # Partial one-to-one matchings of touched occurrences.
    dp={(0,r+s,Z,Z)}
    for x in a:
        nxt=set(dp)
        for i,y in enumerate(b):
            for d,e in links(x,y):
                for mask,k,u,v in dp:
                    if mask>>i&1 or (u+d)**2>G*Q1:
                        continue
                    nxt.add((mask|1<<i,k-x[0][1],u+d,v+e))
        dp=nxt
    return sorted((k,u,v) for mask,k,u,v in dp if mask and k<=n and u*u<=G*Q1 and v*v>=g*q)


def search(n=10,limit=Q(1,4)):
    assert n in (9,10) and Z<limit<=Q(1,4)
    cosine(10)
    stats=Counter()
    cells=candidates(n,stats,limit)
    missing=[]
    for i,h in enumerate(cells):
        for j in range(i+1):
            c=compatible(n,h,cells[j])
            stats["pairs"]+=1
            if c:
                missing.append(dict(h=h,w=cells[j],matches=c))
    stats["pairs_left"]=len(missing)
    print("Two short marks",n,limit,dict(stats),missing[:2],flush=True)
    return dict(n=n,limit=limit,counts=dict(stats),open=missing)

def control(fixture):
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    counts=Counter()
    witnesses=[]
    for p,I in enumerate(V):
        ends=[]
        groups=Counter()
        for i in I:
            J=set(I)-{i}
            q,=(r for r,K in enumerate(V) if J<set(K) and r!=p)
            h,=set(V[q])-J
            a=dot(P[p],P[q])
            D=a*a/(d[p]*d[q])-1
            v=dot(P[p],walls[h])
            g=v*v/(2*d[p])
            assert g.sign()>0 and (g-D).sign()<=0
            ends.append((i,h,D,g))
            groups[h]+=1
            counts["edges"]+=1
        for i,h,D,g in ends:
            if (3*D-1).sign()>0:
                continue
            counts["short"]+=1
            for k in I:
                if G[h][k].sign()<0:
                    assert next(a for r,a,d0,q0 in ends if r==k)==h
            if groups[h]==1:
                counts["short_singletons"]+=1
                for j,w,A,t in ends:
                    if w!=h:
                        assert (4*A*D-1).sign()>=0
        for (i,h,D,g),(j,w,A,t) in combinations(ends,2):
            counts["corners"]+=1
            if h==w:
                continue
            counts["distinct"]+=1
            if (2*D-1).sign()<=0 and (2*A-1).sign()<=0:
                counts["both_to_half"]+=1
            if (3*D-1).sign()<=0 and (3*A-1).sign()<=0:
                counts["both_to_third"]+=1
                witnesses.append(dict(vertex=p,released=[i,j],walls=[h,w],
                                      squares=[D.encoded(),A.encoded()]))
    assert counts["corners"]==1148 and counts["edges"]==328
    return dict(counts=counts,opposite_groups=witnesses)


def prism():
    from check_arithmetic_dn_opposed_fork_models_20261019 import field
    F=field(3)
    x=F(-1,1)
    a=x/4
    b=F(1)/(4*x)
    assert (4*a-1).sign()<0 and (4*b-1).sign()>0 and 16*a*b==1
    m=a+Q(3,4)
    n=b+Q(3,4)
    assert m==F(Q(1,2),Q(1,4)) and (n-1).sign()>0
    assert (a/m+b/n-1).sign()<0
    assert ((a+b-Q(1,2))/n+4*a-1).sign()<0
    L=x/3
    R=F(1)/(3*x)
    assert (2*R-1).sign()<0 and (3*R-1).sign()>0 and (3*L-1).sign()<0
    assert 9*L*R==1
    return dict(label=12,edge_sinh_squares=[L.encoded(),R.encoded()],sharp_for_one_singleton=True)
