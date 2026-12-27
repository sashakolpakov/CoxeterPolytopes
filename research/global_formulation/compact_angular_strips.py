"""Distances on edges not contained in any triangle, from matched retaining components."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter,defaultdict
from functools import lru_cache
from . import compact_angular_groups as gr,compact_angular_model as am
from . import compact_angular_extension as ex,compact_angular_matching as mat
from . import compact_endpoint_reach as core,compact_angular_incidence as mark
from . import compact_angular_branches as branch,compact_angular_dual as cert
from .compact_distances import Z,O,Row,root
from .compact_angular_model import join,down,up
DESCRIPTION="research/global_formulation/compact_angular_strips.md"


@lru_cache(None)
def root_data(t):
    """Inverse diagonal interval, least cosh squared forced by one angle, branches."""
    T,i=t
    if T==am.BIG:
        c=O/(1-core.weight(5)**2)
        C=None
        k=core.weight(5)
    else:
        lo,hi=cert.Cpair(T)
        c,C=lo[i][i],hi[i][i]
        K=cert.data_at(T)[2]
        k=max((K[i][j] for j in range(T[1]) if j!=i),default=Z)
    B=[]
    for D,L in branch.profiles(T,(0,),(i,)):
        (_,v,m),=L
        B.append((D,v,m,T==am.BIG))
    assert sum(D[1] for D,*_ in B)==T[1]-1
    return c,C,O/(1-k*k),tuple(B)


@lru_cache(None)
def contacts(x,y):
    """All placements of the two contacts on one common component."""
    D,v,m,tail=x
    E,w,j,big=y
    if D!=E:
        return ()
    H=mark.labels(D)
    C=core.inverse(H)
    U=core.inverse(H,True)
    records=set()
    for h in sorted({p[w] for p in branch.isos(H)[1]}):
        a,b=core.weight(m),core.weight(j)
        lo=a*b*C[v][h]
        hi=(O if tail else core.weight(m,True))*(O if big else core.weight(j,True))*U[v][h]
        # At each retaining wall store the two squared sinh(artanh k)
        # contributions before multiplying by the inverse diagonals.
        angles=tuple(sorted({((a*C[v][r])**2/U[r][r],(b*C[h][r])**2/U[r][r]) for r in range(D[1])}))
        records.add((D[1],lo,hi,angles))
    return tuple(sorted(records))


@lru_cache(None)
def overlaps(A,B):
    """Saving rank by a partial matching. Keep only its observable sums."""
    if not A or not B:
        return ((0,Z,Z,()),)
    x=A[0]
    results=set(overlaps(A[1:],B))
    for j,y in enumerate(B):
        for r,l,h,c in contacts(x,y):
            for s,a,b,d in overlaps(A[1:],B[:j]+B[j+1:]):
                results.add((s+r,l+a,h+b,tuple(sorted(set(c+d)))))
    return tuple(sorted(results))


@lru_cache(16384)
def shared_floor(a,b):
    """Lower bound on cosh^2(artanh k_1 + artanh k_2)."""
    return (root((1+a)*(1+b))+root(a*b))**2


@lru_cache(131072)
def spectrum(n,t,u):
    if t>u:
        return spectrum(n,u,t)
    a,A,h,T=root_data(t)
    b,B,k,U=root_data(u)
    vals=set()
    for rank,l,r,angles in overlaps(T,U):
        if t[0][1]+u[0][1]-2-rank>n-1:
            continue
        price=max([h,k]+[shared_floor(a*x,b*y) for x,y in angles])
        vals.add((l,r,price))
    return tuple(sorted(vals))


@lru_cache(150000)
def interval(n,m,t,u):
    """Enclose cosh^2 L on a possible match. None for the upper end means infinity."""
    if t>u:
        return interval(n,m,u,t)
    a,A,*_=root_data(t)
    b,B,*_=root_data(u)
    lo=None
    hi=Z if m and A is not None and B is not None else None
    for l,r,price in spectrum(n,t,u):
        v=max(price,(core.weight(m)+l)**2*a*b)
        if hi is not None:
            w=(core.weight(m,True)+r)**2*A*B
            if w<=price:
                # Actual nonconsecutive supporting lines are strictly disjoint.
                continue
            if w<v:
                continue
            hi=max(w,hi)
        lo=min(lo,v) if lo is not None else v
    if lo is None:
        return None
    return down(lo),None if hi is None else up(hi)


def condense(n,k,t,u,left,right):
    row=interval(n,k[1][0][1],t,u)
    if row is None:
        return None
    lo,hi=row
    l,a,b,c,d=left
    v,e,f,h,g=right
    need=max(lo,l*l,v*v,max(b,h)*max(c,f)*max(d,g)**2)
    if hi is not None and hi<need:
        return None
    return down(need),hi


def partner_graph(n,k,indices):
    """A bipartite relation on the actual old margin types."""
    assert k[0]==1
    r=mat.reverse(k)
    left={t:mat.entry(n,k,t) for t in indices[k]}
    right={u:mat.entry(n,r,u) for u in indices[r]}
    return {t:{u:I for u,w in right.items() if (I:=condense(n,k,t,u,v,w)) is not None}
            for t,v in left.items()}


def nonempty(graph):
    return {k:row for k,row in graph.items() if row}


def table(n):
    indices=mat.indices(n)
    for k in indices:
        if k[0]!=1 or k[1][0][1]==0:
            continue
        yield k,partner_graph(n,k,indices)


def domain(n):
    keys,edges,cells=0,0,0
    zero=Counter()
    unique=Counter()
    increased=Counter()
    maxima=Counter()
    examples={}
    for k,graph in table(n):
        m=k[1][0][1]
        keys+=1
        for t,row in graph.items():
            cells+=1
            edges+=len(row)
            if not row:
                zero[m]+=1
            else:
                if len(row)==1:
                    unique[m]+=1
                lo=min(z[0] for z in row.values())
                if down(root(lo))>mat.entry(n,k,t)[0]+Q(1,10**5):
                    increased[m]+=1
                if all(z[1] is not None for z in row.values()):
                    maxima[m]+=1
        for g,h,i in ex.template_list()[k]:
            if g==116:
                examples[str(h)]=dict(source=len(graph),targets=sum(map(len,graph.values())),
                    active=[join(*t) for t,row in graph.items() if row],
                    from_singleton=[join(*t) for t in graph.get((("A",1),0),{})])
    return dict(dimension=n,oriented_markings=keys,endpoint_cells=cells,compatible_pairs=edges,
           zero=sum(zero.values()),unique=sum(unique.values()),improved=sum(increased.values()),
           finite_caps=sum(maxima.values()),by_label=dict(zero),illustration=examples)


def measured(fixture):
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    n=8
    measured=list(ex.measurement(sample,fixture))
    seq=list(ex.sample_templates(G,V))
    assert len(seq)==len(measured)==328
    old={(p,q):(k,t,z,x,y) for (p,i,q,j),(k,t,z,x,y) in zip(seq,measured,strict=True)}
    assert len(old)==328
    keys=mat.indices(8)
    tested=0
    finite=0
    singleton_vertices=set()
    for (p,q),(k,t,z,x,y) in old.items():
        if k[0]!=1:
            continue
        r,u,a,b,c=old[q,p]
        assert mat.reverse(k)==r and (z,x,y)==(a,c,b)
        I=condense(n,k,t,u,mat.entry(n,k,t),mat.entry(n,r,u))
        assert I is not None,(k,t,u)
        l,h=I
        r0=(dot(rays[p],rays[q])*dot(rays[p],rays[q]))/(norms[p]*norms[q])
        assert (r0-l).sign()>=0 and (h is None or (h-r0).sign()>=0)
        assert (x+y-(root(l)-1)*z).sign()>=0
        if h is not None:
            assert ((h-1)*z-x-y).sign()>=0
            finite+=1
        tested+=1
        singleton_vertices.add(p)
    assert tested==32
    return dict(orientations=tested,finite_upper_bounds=finite,starting_vertices=len(singleton_vertices))
