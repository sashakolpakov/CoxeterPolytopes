"""Maximal paths of positive corners with three remaining right angles.

The local shape is a path in a single spherical component with one
marked bond. A single squared speed must fit every crossing of the path.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_lambert as shape,compact_angular_model as am
from . import compact_angular_extension as ex,compact_angular_separators as path
from . import compact_angular_conjugates as alg,compact_angular_legs as leg
from . import compact_angular_prisms as prism
DESCRIPTION="research/global_formulation/compact_angular_rectangles.md"
M=1<<40


def divup(a,b):
    assert a>=0 and b>0
    return -(-a//b)


@lru_cache(None)
def corr(T,i,j):
    if i==j:
        return M,M
    a,b=shape.angle(T,i,j)
    x,y=a*M//1,min(M,-(-b*M//1))
    assert 0<x<=y<=M
    return x,y


def union(parts):
    out=[]
    for x,y in sorted(parts):
        if x>y:
            continue
        if out and out[-1][1]>=x:
            out[-1]=(out[-1][0],max(y,out[-1][1]))
        else:
            out.append((x,y))
    return tuple(out)


def intersect(L,R):
    i=j=0
    ans=[]
    while i<len(L) and j<len(R):
        a,b=L[i]
        c,d=R[j]
        if max(a,c)<=min(b,d):
            ans.append((max(a,c),min(b,d)))
        if b<=d:
            i+=1
        if b>=d:
            j+=1
    return tuple(ans)


@lru_cache(None)
def intervals(n,T,x,y):
    """Squared speeds on x for each actual direct label and rank allowance."""
    r=n-T[1]
    U=shape.UNIT
    k,K=corr(T,x,y)
    old,private=shape.attachments(T,x,y)
    if old:
        A=shape.spectrum(old,private,r)
    else:
        # Only the neighboring interface can leave an isolated x.
        # No private branch of x can be shared with its opposite.
        assert not private and am.paths(T)[x][y]==1
        A=[(0,0,None,0)]
        for R in shape.profile(r):
            s=sum(D[1] for D,v,m in R)
            a,b=shape.norm(R)
            for m in range(2,8):
                l=shape.cm.floor(shape.weight(m,False))
                h=shape.cm.ceil(shape.weight(m,True))
                if h*h-U*a<shape.GAP:
                    continue
                lo=max(0,(l*l-U*b)//b)
                hi=None if not a else divup(h*h-U*a,a)
                A.append((s,lo,hi,m))
    out=defaultdict(list)
    for h,a,b,m in A:
        low=(M*a+k*U)//(a+U)
        high=M if b is None else divup(M*b+K*U,b+U)
        assert k<=low<=high<=M
        out[m,h].append((low,high))
    return {v:union(L) for v,L in out.items()}


@lru_cache(65000)
def test(n,T,i,j,x,y,m,w):
    """The common speed at i as seen by the pair x,y."""
    a,A=corr(T,i,x)
    b,B=corr(T,j,y)
    k,K=corr(T,i,j)
    left={}
    right={}
    for (t,r),rows in intervals(n,T,x,y).items():
        if t==(m if x==i else 2):
            left[r]=union([(a*u//M,divup(A*v,M)) for u,v in rows])
    for (t,r),rows in intervals(n,T,y,x).items():
        if t==(w if y==j else 2):
            right[r]=union([(k*M*M//(B*v),min(M,divup(K*M*M,b*u))) for u,v in rows])
    return union([I for r,P in left.items() for s,D in right.items() if r+s<=n-T[1]
                  for I in intersect(P,D)])


@lru_cache(None)
def ranges(n,T,I,J):
    """Collect all label pairs and speed intervals on the two outer marks."""
    i,j=I[0],J[0]
    a=I[-1]
    b=J[-1]
    k,K=corr(T,i,j)
    low=k*M//corr(T,j,b)[1]
    high=corr(T,i,a)[1]
    if low>high:
        return ()
    out=[]
    for m,w in shape.possible(n,T,i,j):
        if (not m and len(I)>1) or (not w and len(J)>1):
            continue
        windows=((low,high),)
        for x in I:
            for y in J:
                if not windows:
                    break
                windows=intersect(windows,test(n,T,i,j,x,y,m,w))
        if windows:
            out.append((m,w,windows))
    return tuple(sorted(out))


@lru_cache(None)
def paths(n,T):
    candidates={}
    for i,j in combinations(range(T[1]),2):
        P=path.path(T,i,j)
        if len(P)<3 or len(P)>8:
            continue
        for r in range(max(1,len(P)-4),min(len(P),5)):
            I,J=P[:r],P[r:][::-1]
            candidates[I,J]=ranges(n,T,I,J)
    return candidates


def domain(n):
    count=Counter()
    shapes=Counter()
    for T in ex.components(n):
        if T[1]<3:
            continue
        for (I,J),data in paths(n,T).items():
            count["paths"]+=1
            count["with_outer_labels"]+=int(bool(shape.possible(n,T,I[0],J[0])))
            if not data:
                continue
            count["retained"]+=1
            count["label_pairs"]+=len(data)
            count["intervals"]+=sum(len(u) for a,b,u in data)
            a,b=sorted([len(I),len(J)])
            shapes[str(a)+"_"+str(b)]+=1
    return dict(dimension=n,counts=dict(count),types=dict(shapes))


def sample(fixture):
    """Extract all positive three-right-angle corners and their two groups."""
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    ts=ex.components(8)
    info=defaultdict(list)
    edge={}
    for p,I in enumerate(V):
        x=am.match_components(I,G,ts)
        loc={i:(d,T,E,k) for d,(T,E) in enumerate(x) for k,i in enumerate(E)}
        for i in I:
            q,=[q for q,J in enumerate(V) if q!=p and set(I)-{i}<=set(J)]
            h,=set(V[q])-set(I)
            y=dot(rays[p],rays[q])
            edge[p,i]=h,1-norms[p]*norms[q]/(y*y)
        for i,j in combinations(I,2):
            d,T,E,a=loc[i]
            f,_,_,b=loc[j]
            key=tuple(sorted(set(I)-{i,j}))
            info[key].append(None if d!=f else (p,T,tuple(E),len(x),a,b))
    rectangles=defaultdict(set)
    for R,L in info.items():
        if len(L)!=4 or L.count(None)!=3:
            continue
        (p,T,E,c,a,b),=[u for u in L if u is not None]
        h=edge[p,E[a]][0]
        w=edge[p,E[b]][0]
        if h>w:
            a,b,h,w=b,a,w,h
        rectangles[p,T,E,c,h,w].add((a,b))
    for (p,T,E,c,h,w),data in rectangles.items():
        I,J=map(set,zip(*data))
        assert data=={(x,y) for x in I for y in J}
        if len(data)<2:
            continue
        i,j=max(data,key=lambda ab:am.paths(T)[ab[0]][ab[1]])
        if i>j:
            I,J,i,j,h,w=J,I,j,i,w,h
        P=path.path(T,i,j)
        assert set(P[:len(I)])==I and set(P[len(I):])==J
        I,J=P[:len(I)],P[len(I):][::-1]
        def label(v,x):
            e=leg.to_field(-G[v][x]/2)
            if leg.compare(e,alg.ONE)>0:
                return 0
            m,=[m for m,y in alg.C.items() if y==e]
            return min(7,m)
        l=label(E[i],h)
        r=label(E[j],w)
        v=edge[p,E[i]][1]
        pairs=paths(8,T)[I,J]
        assert any((l,r)==(u,t) and any((M*v-z).sign()>=0 and (k-M*v).sign()>=0 for z,k in K)
                   for u,t,K in pairs),(p,T,I,J,l,r,pairs)
        for a in I:
            assert label(E[a],h)==(l if a==i else 2)
        for b in J:
            assert label(E[b],w)==(r if b==j else 2)
        for a in I:
            for b in J:
                k,K=corr(T,a,b)
                t=M*edge[p,E[a]][1]*edge[p,E[b]][1]
                assert (t-k).sign()>=0 and (K-t).sign()>=0
        S=set(V[p])-{E[x] for x in P}
        assert sum(S<=set(A) for A in V)==(1+len(I))*(1+len(J))
        H=dot(next(iter(actual.values()))[1],rays[p])
        yield p,T,E,c,I,J,l,r,H*H/norms[p]


def measured(fixture):
    count=Counter()
    area=Counter()
    for p,T,E,c,I,J,l,r,m in sample(fixture):
        a,b=sorted([len(I),len(J)])
        count["rectangles"]+=1
        count["cross_pairs"]+=a*b
        count["unbonded"]+=a*b-1
        count["product_faces"]+=1
        area[str(a)+"_"+str(b)]+=1
    assert count["unbonded"]==102
    return dict(counts=dict(count),types=dict(area))
