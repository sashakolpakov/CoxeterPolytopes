"""Simultaneous spherical extensions of every marked minimal empty intersection.

No vertex forest is enumerated. Only the single component carrying the
edge and the small obstruction are retained.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,permutations,product
from . import data,compact_endpoint_reach as core,compact_angular_incidence as mark
from . import compact_angular_groups as gr,compact_angular_model as am,compact_angular_dual as cert
from .compact_distances import O,Z,HALF,Row,root
from .compact_angular_model import join,down,up
DESCRIPTION="research/global_formulation/compact_angular_extension.md"


def cparts(A,omit=()):
    rest=set(range(len(A)))-set(omit)
    while rest:
        J={min(rest)}
        while True:
            H=J|{i for j in J for i in rest if A[i][j]!=2}
            if J==H:
                break
            J=H
        yield tuple(sorted(J))
        rest-=J


@lru_cache(None)
def tree(A,i=None):
    """An isomorphism test for a connected labelled diagram with optional root."""
    I=range(len(A))
    if sum(A[j][h]!=2 for j,h in combinations(I,2))!=len(A)-1:
        return None
    def at(j,prev):
        return tuple(sorted((A[j][h],at(h,j)) for h in I if h!=j and h!=prev and A[j][h]!=2))
    return at(i,-1) if i is not None else min(at(j,-1) for j in I)


def versions(T):
    return (5,6,7) if T==am.BIG else (5,)


@lru_cache(None)
def components(n):
    return tuple(sorted(T for T in data.finite_types() if T[1]<=n))


@lru_cache(None)
def finite_keys(n):
    return {tree(mark.labels(T,b)) for T in components(n) for b in versions(T)}


@lru_cache(None)
def spherical(A):
    keys=finite_keys(len(A))
    for S in cparts(A):
        if tree(core.sub(A,S)) not in keys:
            return False
    return True


@lru_cache(None)
def representatives(n):
    """Collapse root orbits of a single potential carrier."""
    return {T:{i:min(j for j in range(T[1]) if tree(mark.labels(T),j)==tree(mark.labels(T),i))
                for i in range(T[1])} for T in components(n)}


@lru_cache(None)
def rooted_key(a,A,h,i):
    side=set(range(a+1))-{h,i}
    B=tuple(range(a+1,len(A)))
    return (a,min(core.sub(A,(h,i)+s+r) for s in permutations(side) for r in permutations(B)))


@lru_cache(None)
def template_list():
    items=defaultdict(list)
    for g,(a,A) in enumerate(gr.catalog()):
        for h in range(a+1):
            for i in range(a+1):
                if i!=h:
                    items[rooted_key(a,A,h,i)].append((g,h,i))
    return dict(sorted(items.items()))


def joins(D,A,n):
    """D is a component, A is rooted with h=0 and i=1."""
    pools=list(cparts(A,(0,)))
    assert 1 in pools[0]
    for flags in product((0,1),repeat=len(pools)-1):
        W=pools[0]+tuple(j for bit,J in zip(flags,pools[1:],strict=True) if bit for j in J)
        if len(W)>len(D) or len(D)+len(A)-1-len(W)>n:
            continue
        yield W


@lru_cache(None)
def embeddings(D,B,i):
    """Return all induced labelled embeddings into D, first vertex mapped to i."""
    assert B[0][0]==1
    def extend(E):
        if len(E)==len(B):
            yield E
            return
        j=len(E)
        for b in range(len(D)):
            if b not in E and all(D[b][k]==B[j][u] for u,k in enumerate(E)):
                yield from extend(E+(b,))
    return tuple(extend((i,)))


def glue(D,A,W,E):
    m=len(D)+len(A)-len(W)
    H=[[1 if i==j else 2 for j in range(m)] for i in range(m)]
    for i in range(len(A)):
        H[i][:len(A)]=A[i]
    mapping=dict(zip(E,W,strict=True))
    extra=iter(range(len(A),m))
    J=[mapping[i] if i in mapping else next(extra) for i in range(len(D))]
    for i,j in combinations(range(len(D)),2):
        H[J[i]][J[j]]=H[J[j]][J[i]]=D[i][j]
    return tuple(map(tuple,H))


def supports(a,G):
    # Deleting node zero is valid by the gluing itself.
    return all(spherical(core.omit(G,t)) for t in range(1,a+1))


@lru_cache(None)
def metric(G):
    """Directed lower bounds on cosh L, tanh L and the two inverse diagonals."""
    q,c0=gr.contact(G,0,1)
    _,c1=gr.contact(G,1,0)
    u=q*q*c0*c1
    assert u>=1
    return down(root(u)),down(root((u-1)/u)),down(c0),down(c1),down(q)


def extensions(n,a,A):
    choices={}
    for T,orbits in representatives(n).items():
        for b in versions(T):
            D=mark.labels(T,b)
            for W in joins(D,A,n):
                B=core.sub(A,W)
                for i in sorted(set(orbits.values())):
                    for E in embeddings(D,B,i):
                        G=glue(D,A,W,E)
                        if supports(a,G):
                            key=T,i
                            f=metric(G)
                            if key in choices:
                                f=tuple(map(min,choices[key],f))
                            choices[key]=f
    assert choices,(n,a,A)
    return choices


@lru_cache(None)
def occupations(n):
    return {k:extensions(n,*k) for k in template_list()}


def sample_templates(G,V):
    """Use precisely the ordering and occurrence choices in the parent lift."""
    def label(i,j):
        if i==j:
            return 1
        x=-G[i][j]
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
    titles={t:j for j,t in enumerate(gr.catalog())}
    def core_key(S,R):
        a=len(S)-1
        for k in range(5-a):
            for K in combinations(R,k):
                nodes=(*S,*K)
                A=tuple(tuple(label(i,j) for i in nodes) for j in nodes)
                B,perm=gr.choose_key(A,tuple(range(a+1)))
                if (a,B) in titles:
                    return titles[a,B],tuple(nodes[j] for j in perm[:a+1])
        raise ValueError((S,R))
    faces=defaultdict(set)
    for v,I in enumerate(V):
        J=set(I)
        blocks=defaultdict(list)
        for i in I:
            B,=[set(B) for B in V if B!=I and J-{i}<=set(B)]
            h,=B-J
            blocks[h].append(i)
        for h,L in blocks.items():
            assert 1<=len(L)<=4
            S=tuple(sorted([*L,h]))
            R=tuple(sorted(J-set(L)))
            faces[S,R].add(v)

    for (T,R),vertices in faces.items():
        g,S=core_key(T,R)
        a,A=gr.catalog()[g]
        assert len(vertices)==a+1
        for v in sorted(vertices):
            h,=[h for h,j in enumerate(S) if j not in V[v]]
            for i,node in enumerate(S):
                if i==h:
                    continue
                w,=[w for w in vertices if node not in V[w]]
                yield v,node,w,rooted_key(a,A,h,i)


def measurement(sample,fixture,n=8):
    F,_,dot,walls,G,V,rays,norms,actual=sample
    z=next(iter(actual.values()))[1]
    f=[-dot(z,y) for y in walls]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    oracle=occupations(n)
    types=components(n)
    orbits=representatives(n)
    values={}
    for v,I in enumerate(V):
        for T,L in am.match_components(I,G,types):
            C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
            for i,s in enumerate(L):
                q=sum((C[i][j]*f[u] for j,u in enumerate(L)),F(0))
                x=q*q/(2*C[i][i])
                values[v,s]=((T,orbits[T][i]),x,C[i][i])
    occurred=set()
    for v,j,w,k in sample_templates(G,V):
        old,x,c=values[v,j]
        l,t,a,b,q=oracle[k][old]
        h=H[v]-x
        y=H[w]-h
        assert (c-a).sign()>=0 and (x+y-h*(l-1)).sign()>=0
        assert y.sign()>0 and h.sign()>0
        assert (v,j) not in occurred
        occurred.add((v,j))
        yield k,old,h,x,y
    assert occurred==set(values) and len(occurred)==328


def report(n):
    matched=occupations(n)
    dist=Counter((a,len(v)) for (a,A),v in matched.items())
    aggregate=Counter()
    for (a,b),c in dist.items():
        aggregate[a]+=b*c
    stats=dict(dimension=n,rooted_templates=len(matched),
          carrier_orbits=sum(len(set(d.values())) for d in representatives(n).values()),
          distinct_possible_matches=sum(aggregate.values()),by_group_size=dict(aggregate),
          template_histogram={str(a)+"x"+str(b):c for (a,b),c in dist.items()})
    return stats
