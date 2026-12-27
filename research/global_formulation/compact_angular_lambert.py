"""Opposite distances in a quadrilateral with one nonright corner."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from . import compact_angular_common as cm,compact_angular_strips as strip
from . import compact_angular_completion as comp,compact_angular_model as am
from . import compact_angular_branches as branch,compact_angular_groups as gr
from . import compact_angular_extension as ex,compact_angular_images as im
from . import compact_angular_sizes as kind,compact_endpoint_reach as core
from .compact_distances import O,Z,Row,root,HALF
from .compact_angular_model import join,down,up
DESCRIPTION="research/global_formulation/compact_angular_lambert.md"

# Products below have been enclosed before rounding to this grid.
UNIT=cm.UNIT
GAP=cm.GAP


@lru_cache(None)
def angle(T,i,j):
    assert T!=am.BIG and T[1]>=3
    L,R=cm.inverse(T,False),cm.inverse(T,True)
    return L[i][j]**2/(R[i][i]*R[j][j]),R[i][j]**2/(L[i][i]*L[j][j])


@lru_cache(None)
def attachments(T,i,j):
    """The old diagonal factor rests on all branches. Only private branches can overlap."""
    S=[]
    private=[]
    for D,links in branch.profiles(T,(0,1),(i,j)):
        for k,v,m in links:
            if k==0:
                q=(D,v,m)
                S.append(q)
                if len(links)==1:
                    private.append(q)
    return tuple(sorted(S)),tuple(sorted(private))


@lru_cache(None)
def norm(terms):
    """Interval for the square of the unnormalized projected normal."""
    def pay(D,v,m,high):
        if m==7 and not high:
            return Q(81,100)*cm.inverse(D,high)[v][v]
        return cm.weight(m,high)**2*cm.inverse(D,high)[v][v]
    l=O-sum((pay(*t,True) for t in terms),Z)
    h=O-sum((pay(*t,False) for t in terms),Z)
    assert Z<=l<=h and h>0
    return cm.floor(l),cm.ceil(h)


@lru_cache(None)
def profile(r):
    """Contact lists after deleting one marked node, with every large label retained."""
    keys=set()
    for T,tags in ex.representatives(r+1).items():
        if T[1]>r+1:
            continue
        for i in set(tags.values()):
            for v in ex.versions(T):
                keys.add(tuple(sorted((D,j,v if big else m) for D,j,m,big in
                                      strip.root_data((T,i))[3])))
    return tuple(sorted(keys))


def weight(m,high):
    return Q(9,10) if m==7 and not high else cm.weight(m,high)


@lru_cache(None)
def charges(X,Y):
    """Rank used outside the original component and the mixed Schur term."""
    if not Y:
        return ((0,0,0),)
    D,v,m=Y[0]
    ans={(s+D[1],l,h) for s,l,h in charges(X,Y[1:])}
    for b,(E,w,r) in enumerate(X):
        if D!=E:
            continue
        L,H=cm.inverse(D,False),cm.inverse(D,True)
        for j,_,_ in cm.placements(D,(v,m,False)):
            x=cm.floor(weight(m,False)*weight(r,False)*L[w][j])
            y=cm.ceil(weight(m,True)*weight(r,True)*H[w][j])
            for s,l,h in charges(X[:b]+X[b+1:],Y[1:]):
                ans.add((s,x+l,y+h))
    return tuple(sorted(ans))


@lru_cache(None)
def spectrum(old,private,r):
    """All possible sinh^2 distances across one pair of opposite sides."""
    l,h=norm(old)
    assert 0<l<=h<UNIT
    # Dotted pair. Dropping every contact from the other endpoint
    # and lowering the ambient separation to one decreases the answer.
    ans={(0,(UNIT-h)*UNIT//h,None,0)}
    rank=r+sum(D[1] for D,v,m in private)
    for Y in profile(rank):
        a,b=norm(Y)
        for outside,u,v in charges(private,Y):
            if outside>r:
                continue
            for m in range(2,8):
                w=u+cm.floor(weight(m,False))
                W=v+cm.ceil(weight(m,True))
                # For strictness use the enlarged data, including folded labels.
                if W*W-l*a<GAP:
                    continue
                lo=max(0,(w*w-h*b)*UNIT//(h*b))
                hi=None if not a else -((l*a-W*W)*UNIT//(l*a))
                assert hi is None or lo<=hi
                ans.add((outside,lo,hi,m))
    return tuple(sorted(ans,key=lambda t:(t[0],t[1],t[2] is None,t[2] or 0,t[3])))


def matches(U,V,r,k,K):
    """A pair meets the rank and determinant conditions. Return every feasible label class."""
    pairs=set()
    for x,a,b,m in U:
        for y,c,d,q in V:
            if x+y>r:
                break
            if (not m and not q) or a*c>K:
                continue
            if b is not None and d is not None and b*d<k:
                continue
            pairs.add((m,q))
    return tuple(sorted(pairs))


@lru_cache(None)
def possible(n,T,i,j):
    assert not comp.mark.labels(T)[i][j]>2
    r=n-T[1]
    k,K=angle(T,i,j)
    U=spectrum(*attachments(T,i,j),r)
    V=spectrum(*attachments(T,j,i),r)
    return matches(U,V,r,k*UNIT**2//1,-(-K*UNIT**2//1))





def shapes(n):
    """Per class of retained walls, least positive cosine and least three-right-angle cosine."""
    all_k=defaultdict(set)
    one=defaultdict(set)
    triples=Counter()
    tagged=Counter()
    for c,types in am.scope(n,False).items():
        for T in types:
            for i,j in combinations(range(T[1]),2):
                if am.paths(T)[i][j]<2:
                    continue
                key,k,K=kind.category(c,T,i,j)
                q=key[0]
                assert 1<=q<=n-2 and key[1]==2
                all_k[q].add(k)
                triples[q]+=1
                if possible(n,T,i,j):
                    one[q].add(k)
                    tagged[q]+=1
    rows={}
    for q,W in sorted(all_k.items()):
        a=min(W)
        b=min(one[q],default=O)
        # At least one contributing path of length at most seven on each quadrilateral.
        multiple=max(a,Q(1,8))+a
        f=max(Q(1,8),min(b,multiple,HALF))
        rows[q]=dict(minimum_positive=down(a),single_minimum=down(b) if one[q] else None,
                     lower=down(f),with_minimum_pairs=tagged[q],available=triples[q])
    return rows


def domain(n):
    t=Counter()
    count=Counter()
    for T in ex.components(n):
        for i,j in combinations(range(T[1]),2):
            if am.paths(T)[i][j]<2:
                continue
            opts=possible(n,T,i,j)
            t["unbonded"]+=1
            if opts:
                t["allowed"]+=1
                t["only_finite"]+=int(all(m and q for m,q in opts))
                t["only_one_finite"]+=int(all(not m or not q for m,q in opts))
                t["forced_heavy"]+=int(all(max(m,q)>=4 for m,q in opts))
                t["forced_five"]+=int(all(max(m,q)>=5 for m,q in opts))
                count[am.paths(T)[i][j]]+=1
    return dict(dimension=n,counts=dict(t),path_lengths=dict(count),by_retaining_count=shapes(n))


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    corners=defaultdict(list)
    ts=ex.components(8)
    for v,I in enumerate(V):
        chosen=am.match_components(I,G,ts)
        location={node:(k,T,i) for k,(T,L) in enumerate(chosen) for i,node in enumerate(L)}
        for i,j in combinations(I,2):
            key=tuple(sorted(set(I)-{i,j}))
            a,T,r=location[i]
            b,U,s=location[j]
            corners[key].append((v,i,j,T,r,s,a==b,G[i][j]!=0))
    bounds=shapes(8)
    stats=Counter()
    def exchange(v,i):
        w,=[J for J in V if v!=V.index(J) and set(V[v])-{i}<=set(J)]
        u,=set(w)-set(V[v])
        x=-G[i][u]
        if (x-2).sign()>0:
            return 0
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        assert x*x==1+x
        return 5
    for R,points in corners.items():
        if len(points)!=4:
            continue
        stats["quadrilaterals"]+=1
        if any(q[-1] for q in points):
            continue
        stats["silent"]+=1
        q=len(am.match_components(R,G,ts))
        active=[p for p in points if p[-2]]
        assert active
        estimate=sum((kind.category(1,T,i,j)[1] for v,a,b,T,i,j,*_ in active),Z)
        assert min(am.paths(T)[i][j] for v,a,b,T,i,j,*_ in active)<=7
        assert max(estimate,Q(1,8))>=bounds[q]["lower"] or any(
            am.paths(T)[i][j]<=7 and Q(1,8)+sum((kind.category(1,U,r,s)[1]
            for w,c,d,U,r,s,*_ in active if w!=v),Z)>=bounds[q]["lower"] for v,a,b,T,i,j,*_ in active)
        if len(active)!=1:
            continue
        stats["lambert"]+=1
        v,a,b,T,i,j,*_=active[0]
        labels=(exchange(v,a),exchange(v,b))
        assert labels in possible(8,T,i,j),(v,a,b,T,i,j,labels)
    assert stats["quadrilaterals"]==168
    # Path A3 through one retained node, projected cosine 1/3.
    # Label eight on one pair gives A^2=(2+sqrt(2))/3.
    # The equation gives ambient mu^2=(4+sqrt(2))/4>1 on the other.
    # Label six instead has A^2=1 and must fail.
    tests=possible(3,("A",3),0,2)
    assert (7,0) in tests and (0,7) in tests and not any(6 in q for q in tests),tests
    stats["large_label_positive_and_equality_controls"]=3
    return dict(stats)
