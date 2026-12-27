"""Two partitions on the same perpendicular section with at least three active indices.

All labels and membership tests below concern at most five spherical deletions.
An absent large class can leave arbitrary singletons and pairs.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict,Counter
from itertools import combinations,product
from . import compact_angular_section as sec,compact_angular_returns as ret
from . import compact_angular_prisms as prism,compact_angular_alignment as align
from . import compact_angular_slots as slot,compact_angular_legs as leg
from . import compact_angular_shared as sh,compact_angular_conjugates as alg
from . import compact_angular_completion as comp
from .compact_angular_legs import compare
from .compact_angular_conjugates import ONE,ZERO,sub,add,prod,div
from .compact_distances import root,Z,O,HALF
from .compact_angular_model import down,up

DESCRIPTION="research/global_formulation/compact_angular_pairs.md"


@lru_cache(25000)
def size(A):
    return sum(bool(d) for d in A)


@lru_cache(None)
def tables(n):
    """For each metric and choice of large class list all views of one leg."""
    reps=defaultdict(lambda:defaultdict(lambda:defaultdict(set)))
    mass=defaultdict(Counter)
    for s in sh.catalog(n):
        if not slot.eligible(s):
            continue
        for k,j,w in sec.positions(n,s):
            (M,A),orb=sec.info(s,k,j)
            B,L=align.view(s,k,j) if k>=0 else (leg.observation(s)[0],())
            h=leg.bound(n,B)[1]
            for i in orb:
                reps[M][A][i].add((B,L,h))
            mass[M,A][orb,s]+=w
    data={}
    for M,acts in reps.items():
        data[M]={A:tuple(tuple(sorted(v[i])) for i in range(len(M))) for A,v in acts.items()}
    return data,dict(mass)


@lru_cache(200000)
def mates(n,R,S,want):
    """Each overlap must realize the same number of common exterior marks."""
    options=set()
    for (B,L,h),(D,Y,k) in product(R,S):
        if B!=D or not (L or Y):
            continue
        if not (L and Y):
            # The zero leg fills all deletions. Hence the other
            # class meets it in every one of its active positions.
            options.update(prism.zero(n,B,L or Y))
        else:
            options.update((m,c) for m,c,l in align.labels(n,B,L,Y) if l==want)
    return tuple(sorted(options))


@lru_cache(None)
def symmetries(M):
    N,perms=sec.order(M)
    assert N==M
    return perms


def paired(n,M,A,B,views):
    """Relabel B once, across the whole class. Require simultaneous eligibility."""
    J=range(len(M))
    seen=set()
    for perm in symmetries(M):
        Y=tuple(B[j] for j in perm)
        if Y in seen:
            continue
        seen.add(Y)
        shared=[i for i in J if Y[i] and A[i]]
        assert shared
        cols={}
        for i in shared:
            W=mates(n,views[A][i],views[B][perm[i]],len(shared)-1)
            if not W:
                break
            cols[i]=W
        else:
            yield perm,Y,cols


@lru_cache(None)
def blocks(m,mask):
    """All choices of singles and pairs outside one prescribed class."""
    U=[i for i in range(m) if not mask>>i&1]
    return tuple(tuple(-1 if i not in U else r[U.index(i)] for i in range(m))
           for r in ret.partitions(len(U)) if max(Counter(r).values(),default=0)<=2)


@lru_cache(150000)
def threshold(t):
    return leg.enclosure(t)[0]


@lru_cache(150000)
def bound(d,e):
    """Squared speed rounded down."""
    u,v=(root(threshold(t)) for t in (d,e))
    return down(((u+v)/(1+u*v))**2)


def stronger(a,b):
    return a if compare(a,b)>=0 else b


def completions(M,X,esc):
    """Lower bound on each unknown length using all known and distinct classes."""
    m=len(M)
    K=range(m)
    for color in blocks(m,sum(1<<i for i,x in enumerate(X) if x)):
        low=[]
        for i,x in enumerate(X):
            if x:
                low.append(x)
                continue
            y=esc[i]
            for j,z in enumerate(X):
                if color[i]==color[j]:
                    continue
                k=M[i][j][1]
                if z:
                    if compare(k,z)>=0:
                        y=ONE
                        break
                    k=div(k,z)
                y=stronger(y,k)
            if compare(y,ONE)>=0:
                break
            low.append(y)
        else:
            yield color,tuple(low)


def limits(A,R):
    return tuple(min((h for B,L,h in R[i]),key=ret.cmp_to_key(compare),default=ZERO)
                 if d else ZERO for i,d in enumerate(A))


def fixed(M,A,Y,esc):
    """All possible residual partitions, with a speed floor, and any forced long corners."""
    I=[i for i,x in enumerate(A) if x]
    for color,low in completions(M,Y,esc):
        flags=[]
        for i in I:
            q=sum(color[i]==color[j] for j in I if i!=j)
            flags.append((i,bound(A[i],low[i]),q,len(I)-1-q))
        yield color,tuple(flags)


def transfer(M,A,B,perm,views):
    """Read both sides with coordinates numbered in the first ordering."""
    n=len(M)
    inv=tuple(perm.index(i) for i in range(n))
    for J,K,V,pi in ((A,B,views[A],perm),(B,A,views[B],inv)):
        target=tuple(K[i] for i in pi)
        yield tuple(fixed(M,J,target,limits(J,V)))


def pairs(n,M,views):
    """Class, possible opposite, and all two-sided choices. A single view never suffices."""
    for A,V in sorted(views.items()):
        opts=tuple(fixed(M,A,((),)*len(M),limits(A,V)))
        yield A,(),(),opts,(),{}
        for B in sorted(views):
            if B<A or ZERO in A and ZERO in B:
                continue
            for perm,Y,cols in paired(n,M,A,B,views):
                left,right=transfer(M,A,B,perm,views)
                if left and right:
                    yield A,B,perm,left,right,cols


def charge(flags):
    return sum(((q+l)*u for i,u,q,l in flags),Z)


def group_options(n,M,views):
    result={A:dict() for A in views}
    for A,B,perm,left,right,cols in pairs(n,M,views):
        if not B:
            result[A][B]=left
        else:
            result[A][B]=(*result[A].get(B,()),*left)
            result[B][A]=(*result[B].get(A,()),*right)
    return result


def domain(n):
    catalog,_=tables(n)
    stats=Counter()
    for M,views in catalog.items():
        stats["sections"]+=1
        stats["classes"]+=len(views)
        stats["raw_two_sided"]+=len(views)**2
        options=group_options(n,M,views)
        for A,D in options.items():
            assert D.get(())
            single=D[()]
            paired=[flags for B,items in D.items() if B for _,flags in items]
            stats["two_sided"]+=len(D)-1
            stats["unpaired_only"]+=not paired
            stats["strict_partial"]+=bool(paired) and all(any(l for i,u,q,l in f) for f in paired)
            k=size(A)
            f=min(sum(l for i,u,q,l in flag) for W in D.values() for c,flag in W)
            assert not f%2
            if f:
                stats["positive_deficit"]+=1
            stats["possible_flags"]+=k*(k-1)
            stats["minimum_long_flags"]+=f
            escape=min(charge(flags) for c,flags in single)
            opt=min([escape,*(charge(flags) for flags in paired)])
            stats["forcing_a_cost"]+=escape-opt>Q(1,2)
    return dict(dimension=n,counts=dict(stats))


def measured(fixture):
    """Match each actual large class and both partitions, allowing the one symmetry of the full metric."""
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    catalog,_=tables(8)
    counts=Counter()
    for K,pts in sec.enumerate_bases(V).items():
        J=range(len(K))
        N=fixture.inverse([[G[i][j]/2 for j in K] for i in K],F)
        idx=tuple(i for i in J if N[i][i].sign()<0)
        m=len(idx)
        if m==2:
            continue
        A=range(m)
        def pair(i,j):
            if i==j:
                return (1,leg.to_field(-F(1)/N[i][i]))
            b=leg.to_field(-G[K[i]][K[j]]/2)
            r,=[r for r,y in alg.C.items() if b==y]
            v=N[i][i]*N[j][j]/(N[i][j]*N[i][j])
            return r,leg.to_field(v)
        M=tuple(tuple(pair(i,j) for j in idx) for i in idx)
        def residual(w,i):
            return sum((N[i][j]*G[w][K[j]]/2 for j in J),F(0))
        def common(w,x):
            return G[w][x]/2-sum((residual(w,i)*G[x][K[i]]/2 for i in J),F(0))
        ref=None
        endpoints=defaultdict(dict)
        for a,i in enumerate(idx):
            h=K[i]
            ends=[(p,next(iter(set(I)-set(K)))) for p,I in enumerate(V) if set(K)-{h}<=set(I)]
            for p,w in ends:
                if ref is None:
                    ref=w
                side=common(ref,w).sign()
                u=dot(rays[p],walls[h])
                g=u*u/(2*norms[p])
                d=leg.to_field(1+F(1)/(N[i][i]*g))
                endpoints[side][a]=(p,w,d)
        def side_info(row):
            cls=Counter(w for p,w,d in row.values())
            single=tuple(d if cls[w]>=3 else () for i,(p,w,d) in sorted(row.items()))
            if not size(single):
                return (),()
            B,perms=sec.order(M)
            Y=min(tuple(single[i] for i in r) for r in perms)
            return Y,[r for r in perms if tuple(single[i] for i in r)==Y]
        S=sec.order(M)[0]
        for side,row in endpoints.items():
            X,rx=side_info(row)
            if not X:
                continue
            col=endpoints[-side]
            Y,ry=side_info(col)
            views=catalog[S]
            assert X in views and (not Y or Y in views)
            if Y:
                h={tuple(ry0.index(j) for j in rx0) for rx0 in rx for ry0 in ry}
                ok=next((p for p,P,labels in paired(8,S,X,Y,views) if p in h),None)
                assert ok is not None
                pi=next(r for r in rx if tuple(r[ok.index(j)] for j in A) in ry)
                Y=tuple(Y[i] for i in ok)
                counts["paired"]+=1
            else:
                pi=rx[0]
                Y=((),)*m
                counts["single"]+=1
            def applies(colors):
                return all((colors[i]==colors[j])==(col[pi[i]][1]==col[pi[j]][1]) for i,j in combinations(A,2))
            f=next((f for c,f in fixed(S,X,Y,limits(X,views[X])) if applies(c)),None)
            assert f
            for i,u,q,l in f:
                v=pi[i]
                p=row[v][0]
                t=col[v][0]
                T=dot(rays[p],rays[t])
                actual=1-norms[p]*norms[t]/(T*T)
                assert (actual-u).sign()>=0
                a=K[idx[v]]
                others=[K[idx[pi[j]]] for j in A if X[j] and i!=j]
                assert q==sum(pts[tuple(sorted((a,b)))]==4 for b in others)
                assert l==sum(pts[tuple(sorted((a,b)))]>4 for b in others)
                counts['directed_observations']+=1
                counts["long_flags"]+=l
                counts["quad_flags"]+=q
        counts["sections"]+=1
    assert counts["directed_observations"]==360
    return dict(counts)
