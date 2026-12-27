"""A uniform bound on displacements at an arbitrary vertex of a compact chamber.

Only minimal empty intersections enter the enumeration. Old induced
subsets can have arbitrary neighbors and the incident rank is unrestricted
in the transfer argument. All calculations below use rational bounds.
"""
from collections import defaultdict, Counter
from functools import cache
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import isqrt

from .compact_distances import O,Z,Row,root
from .compact_wall_flow import out

DESCRIPTION="research/global_formulation/compact_endpoint_reach.md"
NORM=3840**3
UNIT=1<<80
DOT=0
# An integer code of 7 on an old bond represents the whole tail >=7.
# A code of zero is only used for a new disjoint wall.
def sqrt_interval(n):
    t=isqrt(n*UNIT**2)
    return t,t+1


def twice(m,side=0):
    """Numerator of 2 cos(pi/m) on a fixed dyadic grid for m=2,...,6."""
    if m==2:
        return 0
    if m==3:
        return UNIT
    if m in (4,6):
        return sqrt_interval(m//2)[side]
    assert m==5
    return (UNIT+sqrt_interval(5)[side]+side)//2


def weight(m,side=False):
    if m==DOT:
        return O
    if m==7:
        return O if side else Q(9,10)
    return Q(twice(m,side),2*UNIT)


def sub(A,S):
    return tuple(tuple(A[i][j] for j in S) for i in S)


def omit(A,j):
    return sub(A,[k for k in range(len(A)) if k!=j])


@cache
def det_sign(A):
    """Sign of det(2G). Used only with labels 2,3,4,5 and order at most five."""
    n=len(A)
    assert 0<n<=5 and all(2<=A[i][j]<=5 for i,j in combinations(range(n),2))
    low=high=0
    for p in permutations(range(n)):
        s=sum(p[i]>p[j] for i,j in combinations(range(n),2))
        u=v=1
        for i,j in enumerate(p):
            if i==j:
                u*=2*UNIT
                v*=2*UNIT
            elif A[i][j]==2:
                u=v=0
                break
            else:
                u*=twice(A[i][j])
                v*=twice(A[i][j],1)
                s+=1
        low,high=(low-v,high-u) if s%2 else (low+u,high+v)
    if low>0:
        return 1
    if high<0:
        return -1
    # Nonzero algebraic integer in Q(sqrt(2),sqrt(5)). Each of its
    # other conjugates has absolute value at most 5! 2^5.
    assert (high-low)*NORM<UNIT**n
    return 0


@cache
def positive(A):
    return len(A)<=2 or (positive(tuple(r[:-1] for r in A[:-1])) and det_sign(A)>0)


def skeleton(n):
    """Connected trees and chordless cycles, up to relabelling."""
    pairs=list(combinations(range(n),2))
    seen=set()
    for size in (n-1,n):
        for E in combinations(pairs,size):
            if size==n and any(sum(i in e for e in E)!=2 for i in range(n)):
                continue
            S={0}
            for _ in range(n):
                S.update(j for e in E if S.intersection(e) for j in e)
            if len(S)<n:
                continue
            def key(p):
                return tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E))
            k=min(map(key,permutations(range(n))))
            if k not in seen:
                seen.add(k)
                yield k


def cores():
    """Every minimal indefinite core including the marked singleton opening."""
    yield ((1,DOT),(DOT,1))
    for n in range(3,6):
        seen=set()
        for E in skeleton(n):
            for labels in product(range(3,8 if n==3 else 6),repeat=len(E)):
                if n==3 and sum((O/j for j in labels),Z)+Q(3-len(E),2)>=1:
                    continue
                A=[[1 if i==j else 2 for j in range(n)] for i in range(n)]
                for (i,j),g in zip(E,labels,strict=True):
                    A[i][j]=A[j][i]=g
                A=tuple(map(tuple,A))
                if n>3 and (not all(positive(omit(A,j)) for j in range(n)) or det_sign(A)>=0):
                    continue
                key=min(sub(A,p) for p in permutations(range(n)))
                if key in seen:
                    continue
                seen.add(key)
                yield key


@cache
def inverse(A,high=False):
    """Monotone inverse of a positive definite incident matrix."""
    I=range(len(A))
    M=[[O if i==j else -weight(A[i][j],high) for j in I]+[Q(i==j) for j in I] for i in I]
    for j in I:
        a=M[j][j]
        assert a>0,(A,high)
        M[j]=[v/a for v in M[j]]
        for i in I:
            if i==j or not M[i][j]:
                continue
            q=M[i][j]
            M[i]=[u-q*v for u,v in zip(M[i],M[j],strict=True)]
    return tuple(tuple(r[len(A):]) for r in M)


@cache
def energy(A,B):
    """The truncated contribution of a core. Every entry is rounded down."""
    C=inverse(A)
    w=[weight(m) for m in B]
    return sum((a*b*C[i][j] for i,a in enumerate(w) for j,b in enumerate(w) if a and b),Z)


@cache
def catalog():
    """Keyed by the labelled old intersection W. No list of ambient frames is used."""
    costs=defaultdict(set)
    counts=Counter()
    for L in cores():
        m=len(L)
        counts[m]+=1
        for mark in range(m):
            A=omit(L,mark)
            b=L[mark][:mark]+L[mark][mark+1:]
            s=energy(A,b)-1
            q=[energy(omit(A,i),b[:i]+b[i+1:]) for i in range(m-1)]
            assert (s>0 or (s==0 and m==2)) and all(0<=x<1 for x in q)
            for size in range(1,m):
                for W in permutations(range(m-1),size):
                    B=sub(A,W)
                    beta=tuple(b[j] for j in W)
                    base=s-energy(B,beta)
                    rest=tuple(q[j]-energy(omit(B,i),beta[:i]+beta[i+1:]) for i,j in enumerate(W))
                    assert base>=-1 and min(rest)>=0
                    costs[B].add((beta,base,rest))
    assert set(counts)=={2,3,4,5}
    return dict(costs),dict(counts)


@cache
def correlate(A):
    """Lower bounds on dual correlations by eliminating every other node."""
    C=inverse(A)
    return tuple(tuple(O if i==j else out(root(a*a/(C[i][i]*C[j][j])),False)
                       for j,a in enumerate(row)) for i,row in enumerate(C))


def subsets(X):
    for m in range(1,len(X)+1):
        yield from combinations(X,m)


def evaluate(A):
    """A lower bound on max tanh^2 L over each collection using a single wall."""
    parts,counts=catalog()
    I=tuple(range(len(A)))
    table={}
    means=0
    possible=0
    for dim in range(1,min(len(A),4)+1):
        for W in combinations(I,dim):
            records=parts.get(sub(A,W),())
            for beta,base,rest in sorted(records):
                means+=1
                B=[2]*len(A)
                for i,j in enumerate(W):
                    B[j]=beta[i]
                b=tuple(B)
                s=base+energy(A,b)
                assert s>=0
                usable={}
                for i,j in enumerate(W):
                    q=rest[i]+energy(omit(A,j),b[:j]+b[j+1:])
                    assert q>=0
                    if q<1:
                        usable[j]=out(s/(s+1-q),False)
                if not usable:
                    continue
                possible+=1
                for T in subsets(tuple(usable)):
                    t=max(usable[i] for i in T)
                    if T not in table or table[T]>t:
                        table[T]=t
    return table,dict(examined=means,possible=possible,cores=counts)


def linkage(K,T):
    """The largest guaranteed minimum edge over trees on T."""
    S={T[0]}
    remaining=set(T)-S
    best=O
    while remaining:
        w,i=max((K[i][j],i) for i in remaining for j in S)
        best=min(w,best)
        remaining.remove(i)
        S.add(i)
    return best


@cache
def displacements(A):
    K=correlate(A)
    common,stats=evaluate(A)
    outrows={}
    for T in subsets(tuple(range(len(A)))):
        c=common.get(T,O)
        k=linkage(K,T)
        t2=min(c,2*k/(1+k))
        t=out(root(t2),False)
        if t>0:
            outrows[T]=(t,out(root(1-t*t,True),True))
    return outrows,common,stats


def diagram(D,label2=None):
    """Complete component schema. The finite Coxeter numbering is the parent numbering."""
    from . import data
    name=D[0]
    r=int(D[1:])
    G=data.graph(name,r)
    def label(i,j):
        if i==j:
            return 1
        if j not in G[i]:
            return 2
        if name=="I":
            assert label2 is not None and label2>=5
            return min(7,label2)
        if name=="H" and max(i,j)==1:
            return 5
        if (name=="B" and max(i,j)==r-1) or (name=="F" and max(i,j)==2):
            return 4
        return 3
    return tuple(tuple(label(i,j) for j in range(r)) for i in range(r))


def chunks(A,S):
    rest=set(S)
    while rest:
        block={min(rest)}
        while True:
            more={j for j in rest-block if any(A[i][j]>2 for i in block)}
            if not more:
                break
            block|=more
        rest-=block
        yield tuple(sorted(block))


def selectors(A):
    """The same tests on each original component and each surviving component."""
    I=tuple(range(len(A)))
    for block in chunks(A,I):
        yield block
        for j in block:
            yield from chunks(A,tuple(i for i in block if i!=j))


def controls(fixture):
    """Measured wall words, including acute disjoint openings at both ends."""
    F,fixture_data,dot,walls,G,vertices,rays,norms,star=fixture.radius(fixture.example())
    links=fixture_data["coxeter_relations"]
    result=Counter()
    reach=Counter()
    for a,V in enumerate(vertices):
        I=tuple(range(len(V)))
        L=tuple(tuple(1 if i==j else min(7,links[V[i]][V[j]]) for j in I) for i in I)
        opposite={}
        lengths={}
        for i in I:
            j,=[h for h,y in enumerate(vertices) if a!=h and set(V)-{V[i]}<set(y)]
            opposite[i],=set(vertices[j])-set(V)
            prod=dot(rays[a],rays[j])
            lengths[i]=1-norms[a]*norms[j]/(prod*prod)
        for B in sorted(set(selectors(L))):
            A=sub(L,B)
            rows,ties,stats=displacements(A)
            for S in subsets(tuple(range(len(B)))):
                T=tuple(B[i] for i in S)
                if len({opposite[i] for i in T})>1:
                    continue
                assert S in ties
                assert any((lengths[i]-ties[S]).sign()>=0 for i in T)
                result[len(T)]+=1
                if ties[S]>0:
                    reach[len(T)]+=1
    assert sum(result.values())>=328
    return dict(measured_ties=dict(result),positive=dict(reach),vertices=len(vertices))


@cache
def essential(A):
    """Keep only a new (strictly larger) guaranteed step for each span."""
    rows,_,_=displacements(A)
    seen={}
    selected={}
    for S in subsets(tuple(range(len(A)))):
        previous=max((seen[S[:j]+S[j+1:]] for j in range(len(S))),default=Z) if len(S)>1 else Z
        t=rows.get(S,(Z,O))[0]
        seen[S]=max(t,previous)
        if t>previous:
            selected[S]=rows[S]
    return selected


@cache
def projection(A,T):
    """Upper coefficients in P = C - G_{complement}^(-1) and its square roots."""
    I=tuple(range(len(A)))
    S=tuple(i for i in I if i not in T)
    C=inverse(A,True)
    C0=inverse(sub(A,S),True)
    M=[[C[i][j]-(C0[S.index(i)][S.index(j)] if i in S and j in S else Z) for j in I] for i in I]
    assert min(min(r) for r in M)>=0
    P=tuple(tuple(out(x,True) for x in r) for r in M)
    U=tuple(out(root(M[i][i],True),True) for i in I)
    return P,U


def combinations_at(A):
    """Same original axes and all components retained on releasing one axis."""
    I=tuple(range(len(A)))
    for i in (None,*I):
        for B in chunks(A,tuple(j for j in I if j!=i)):
            R=sub(A,B)
            for T,(t,r) in essential(R).items():
                P,U=projection(R,T)
                yield i,B,T,t,r,P,U


def endpoint_groups(A):
    """Share the mean endpoint and return contribution of each retained component."""
    I=tuple(range(len(A)))
    for i in I:
        for B in chunks(A,tuple(j for j in I if j!=i)):
            if len(B)>1:
                yield i,B

def register_endpoints(collection,D,i,tag,terms,domain):
    """Charge a reverse height only if the closing wall may tilt towards the component."""
    if not eligible(D):
        return
    A=diagram(D)
    t,length,k,x,z,fc,*dots=domain
    mass,J,end=terms[0],terms[-3],terms[-1]
    gamma=out(root(1-k[0]**2,True),True)
    collection[D,i,"end"]+=end
    for j,B in endpoint_groups(A):
        if i!=j:
            continue
        if any(dots[a][1] for a in B):
            collection[D,i,"charge",B]+=gamma*J


def eligible(D):
    return D[0] in "ABDE" and int(D[1:])>=3


def apply_component(p,D,m,f,Q0,ends,psd,values,actual=None):
    """Return the same height to every test at the neighboring vertex."""
    A=diagram(D)
    def new(tag,s):
        key="reach_"+D+"_"+tag
        if actual is not None:
            from . import conic
            values[key]=conic.value(s,values)
        else:
            values[key]=Z
        u=p.var(key)
        p.zero(key+"_identity",u-s)
        return u
    H={}
    C={}
    for i,B in endpoint_groups(A):
        if i not in H:
            H[i]=new(f"end_{i}",ends[D,i,"end"])
        code="_".join(map(str,B))
        C[i,B]=new(f"turn_{i}_{code}",ends[D,i,"charge",B])
    counts=Counter()
    for a,(i,B,T,t,r,P,U) in enumerate(combinations_at(A)):
        k=f"reach_{D}_{a}"
        g=sum((U[j]*f[h] for j,h in enumerate(B)),Row())
        e=sum((P[j][l]*Q0[h][d] for j,h in enumerate(B) for l,d in enumerate(B)),Row())
        price=(1-r)/t
        if i is None:
            p.ge(k+"_first",g-price*m)
            p.ge(k+"_second",e-price**2*m)
            counts["original"]+=1
            continue
        mean=(H[i]-r*m)/t-C[i,B]
        p.ge(k+"_first",g-mean)
        for b,v in enumerate((price/2,price)):
            p.ge(k+f"_second_{b}",e+v*v*m-2*v*mean)
        if psd:
            from . import conic
            label=k+"_length"
            values[label]=max(Z,conic.value(mean,values)) if actual is not None else Z
            u=p.var(label)
            p.ge(k+"_short",u-mean)
            p.psd(k+"_norm",[[m,u],[u,e]])
        counts["endpoint"]+=1
    return dict(counts)


def attach(p,source,ends,psd,values):
    from .compact_wall_flow import components
    types=defaultdict(list)
    for name in source:
        for D,order in components(name):
            if eligible(D):
                label="flow_"+name.replace(":","_")+"_"
                types[D].append((label,{j:i for i,j in order}))
    stats={}
    for D,info in sorted(types.items()):
        I=range(int(D[1:]))
        v=p.V
        def read(label):
            return sum((v[k+label(perm)] for k,perm in info),Row())
        m=read(lambda s:"mass")
        f=[read(lambda s:f"height_{s[i]}") for i in I]
        P=[[read(lambda s:f"square_{min(s[i],s[j])}_{max(s[i],s[j])}") for j in I] for i in I]
        stats[D]=apply_component(p,D,m,f,P,ends,psd,values)
    return stats
