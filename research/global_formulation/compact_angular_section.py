"""The two endpoint partitions on the same transversal to a simplex.

Only the wall products, directions of edges, and heights on the common
section for at most five marked nodes are needed.  All other components
contribute by their total rank, with arbitrary type and multiplicity.
"""
from functools import lru_cache
from collections import Counter,defaultdict
from itertools import combinations,permutations
from fractions import Fraction as Q
from . import compact_angular_returns as ret,compact_angular_legs as leg
from . import compact_angular_shared as sh,compact_angular_conjugates as alg
from . import compact_angular_branches as branch,compact_angular_extension as ex
from . import compact_angular_model as am,compact_angular_completion as comp
from . import compact_endpoint_reach as core
from .compact_angular_conjugates import ONE,ZERO,add,sub,div,prod,scale,sign,C
from .compact_angular_legs import compare,square
DESCRIPTION="research/global_formulation/compact_angular_section.md"


@lru_cache(None)
def recover(cell,j):
    """A contact base after removing j, and the positions still marked there."""
    T,b,m,ties=cell
    if j<0:
        return ((cell,tuple(range(T[1]))),)
    assert not (m>>j)&1
    A=sh.graph(T,b)
    out=[]
    for L in ex.cparts(A,(j,)):
        contact=[(L.index(v),w) for v,w in ties if v in L]
        if not contact:
            assert not any(m>>v&1 for v in L)
            continue
        U,rots=branch.isos(core.sub(A,L))
        r=rots[0]
        old=tuple(L[r.index(i)] for i in range(U[1]))
        mask=sum(1<<i for i,v in enumerate(old) if m>>v&1)
        new=U,5,mask,tuple(sorted((r[v],w) for v,w in contact))
        out.append((new,old))
    return tuple(out)


@lru_cache(20000)
def profile(cells):
    """Intrinsic section metric on all spherical deletions and their direct labels.

    Distinguished index 0 is the entering wall. No vertex diagrams are stored.
    """
    G,V=leg.profile(cells)
    assert sign(G)>0
    ids=[(-1,-1)]
    diag=[G]
    for k,cell in enumerate(cells):
        D=alg.dual(sh.graph(*cell[:2]))
        for i,v in enumerate(leg.differences(cell)[1]):
            if compare(v,G)>0:
                ids.append((k,i))
                diag.append(div(G,prod(D[i][i],sub(v,G))))
    assert len(ids)==len(V)+1 and 3<=len(ids)<=5
    def entry(r,s):
        if s<r:
            return entry(s,r)
        if r==s:
            return 1,diag[r]
        k,i=ids[r]
        l,j=ids[s]
        y=sh.weights(cells[l])[j]
        if not r:
            a=div(y,G)
            m=dict(cells[l][3]).get(j,2)
        else:
            x=sh.weights(cells[k])[i]
            a=div(prod(x,y),G)
            if k==l:
                A=sh.graph(*cells[k][:2])
                a=sub(a,alg.dual(A)[i][j])
                m=A[i][j]
            else:
                m=2
        assert sign(a)>0
        v=alg.recip(prod(prod(diag[r],diag[s]),square(a)))
        assert sign(v)>0 and compare(v,ONE)<0
        return m,v
    J=range(len(ids))
    M=tuple(tuple(entry(i,j) for j in J) for i in J)
    return tuple(ids),M


@lru_cache(25000)
def order(M):
    m=len(M)
    def renumber(r):
        return tuple(tuple(M[i][j] for j in r) for i in r)
    choices=list(permutations(range(m)))
    # Full rows start with the diagonal at index zero. Candidates with a
    # larger first diagonal cannot be the lexicographic minimum.
    best=min(M[i][i] for i in range(m))
    candidates=[(renumber(r),r) for r in choices if M[r[0]][r[0]]==best]
    low=min(u for u,_ in candidates)
    opts=tuple(r for u,r in candidates if u==low)
    return low,opts


def decorate(M,data):
    B,perms=order(M)
    least=min(tuple(data[i] for i in r) for r in perms)
    maps=tuple(r for r in perms if tuple(data[i] for i in r)==least)
    # The full orbit of the designated deletion zero.
    root=tuple(sorted({r.index(0) for r in maps}))
    return (B,least),root


@lru_cache(50000)
def info(s,k,j):
    """Decorate a base with the class on one side. Empty entries are outside the class."""
    assert (k<0)==(j<0)
    cells=leg.label(s)
    a,g,_=s
    D=[]
    for l,cell in enumerate(cells):
        D.extend((c,l,p) for c,p in recover(cell,j if k==l else -1))
    I,M=profile(tuple(c for c,l,p in D))
    data=[]
    for b,(e,x) in enumerate(I):
        if not b:
            z=g
        else:
            c,l,r=D[e]
            if not (c[2]>>x)&1:
                data.append(())
                continue
            old=cells[l]
            i=r[x]
            v=leg.differences(old)[1][i]
            d=alg.dual(sh.graph(*old[:2]))[i][i]
            z=div(g,prod(d,sub(v,g)))
        G=M[b][b][1]
        d=sub(ONE,div(G,z))
        assert sign(d)>=0 and compare(d,ONE)<0
        data.append(d)
    assert sum(bool(x) for x in data)==a+1
    assert all((d==ZERO)==(k<0) for d in data if d)
    for i,d in enumerate(data):
        if not d:
            continue
        for h,y in enumerate(data):
            if h==i:
                continue
            v=M[i][h][1]
            if y:
                assert compare(d,prod(v,y))>=0
            else:
                assert compare(d,v)>=0
    tag,root=decorate(M,tuple(data))
    return tag,root


def positions(n,s):
    if not leg.observation(s):
        return
    cells=leg.label(s)
    free=n-sum(T[1] for T,b,m,L in cells)
    if free:
        yield -1,-1,free
    for k,(T,b,m,links) in enumerate(cells):
        for j in range(T[1]):
            if not (m>>j)&1:
                yield k,j,1


@lru_cache(None)
def tags(n):
    result=defaultdict(Counter)
    for s in sh.catalog(n):
        for k,j,count in positions(n,s):
            t,orbit=info(s,k,j)
            result[t][orbit,s]+=count
    return dict(result)

def marginals(tag):
    """Orbits of the marked nodes under decorated isometries."""
    M,X=tag
    return sorted({tuple(sorted({p.index(i) for p in order(M)[1]
                          if all(X[d]==X[p[d]] for d in range(len(X)))}))
                   for i,x in enumerate(X) if x})


def domain(n):
    stats=Counter()
    data=tags(n)
    pools=defaultdict(Counter)
    for t,records in data.items():
        B,A=t
        size=sum(bool(a) for a in A)
        zero=ZERO in A
        assert not zero or size==len(A)
        key=str(len(A))+"_"+str(size)
        stats["ordered_"+key]+=sum(records.values())
        stats["classes_"+key]+=1
        pools[B][size,zero]+=1
        expected=set(marginals(t))
        seen={o for o,s in records}
        assert seen<=expected
        stats["incomplete"]+=int(seen!=expected)
        stats["orbit_identities"]+=len(expected)-1
    stats["sections"]=len(pools)
    stats["paired_options"]=sum((sum(v.values())**2-v[len(M),True]**2) for M,v in pools.items())
    stats["only_zero"]=sum(len(v)==1 and (len(M),True) in v for M,v in pools.items())
    stats["having_zero"]=sum((len(M),True) in v for M,v in pools.items())
    return dict(dimension=n,decorated_records=len(data),counts=dict(stats))


def enumerate_bases(V):
    """Control only. Read every unordered nonadjacent pair of sides of each measured polygon."""
    corner=defaultdict(list)
    for v,I in enumerate(V):
        for x,y in combinations(I,2):
            corner[tuple(sorted(set(I)-{x,y}))].append((v,x,y))
    result=defaultdict(dict)
    for R,row in corner.items():
        ends=defaultdict(set)
        for v,x,y in row:
            ends[x].add(v)
            ends[y].add(v)
        assert all(len(t)==2 for t in ends.values())
        for h,i in combinations(sorted(ends),2):
            if ends[h]&ends[i]:
                continue
            K=tuple(sorted((*R,h,i)))
            result[K][h,i]=len(row)
    return dict(result)


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    tables={(g,U):P for g,U,P in comp.completions(8)}
    lookup={}
    for g,U,S,R in comp.measured_sides(G,V):
        P=tables[g,U]
        for h,star in sh.projected_group(8,g,U,P):
            v,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{S[h]}]
            lookup[v,S[h]]=sh.signature(g,U,h,star)
    expected=Counter()
    for s in lookup.values():
        for k,j,count in positions(8,s):
            expected[info(s,k,j)]+=count
    counts=Counter()
    seen=Counter()
    z=next(iter(actual.values()))[1]
    sections=enumerate_bases(V)
    for K,pairs in sections.items():
        J=range(len(K))
        N=fixture.inverse([[G[i][j]/2 for j in K] for i in K],F)
        idx=tuple(i for i in J if N[i][i].sign()<0)
        assert 2<=len(idx)<=5
        assert set(pairs)==set(combinations([K[i] for i in idx],2))
        m=len(idx)
        counts["sections_"+str(m)]+=1
        A=range(m)
        def pair(i,j):
            if i==j:
                return (1,leg.to_field(-F(1)/N[i][i]))
            b=leg.to_field(-G[K[i]][K[j]]/2)
            r=[r for r,y in C.items() if b==y]
            if m>=3:
                assert len(r)==1
            v=N[i][i]*N[j][j]/(N[i][j]*N[i][j])
            assert v.sign()>0 and (1-v).sign()>0
            return (r[0] if r else 0,leg.to_field(v))
        M=tuple(tuple(pair(i,j) for j in idx) for i in idx)
        def residual(w,i):
            return sum((N[i][j]*G[w][K[j]]/2 for j in J),F(0))
        def common(w,x):
            return G[w][x]/2-sum((residual(w,i)*G[x][K[i]]/2 for i in J),F(0))
        ref=None
        pivot=None
        base=None
        endpoints=defaultdict(dict)
        for a,i in enumerate(idx):
            h=K[i]
            ends=[(p,next(iter(set(I)-set(K)))) for p,I in enumerate(V) if set(K)-{h}<=set(I)]
            assert len(ends)==2
            for p,w in ends:
                if ref is None:
                    ref=w
                    base=common(w,w)
                    assert base.sign()>0
                t=common(ref,w)
                side=t.sign()
                assert side and t*t==base*common(w,w) and a not in endpoints[side]
                # Height of the fixed centre on the common spacelike perpendicular.
                y=dot(z,walls[w])-sum((residual(w,j)*dot(z,walls[K[j]]) for j in J),F(0))
                y2=y*y/(2*common(w,w))
                if pivot is None:
                    pivot=y2
                assert pivot==y2
                u=dot(rays[p],walls[h])
                g=u*u/(2*norms[p])
                d=leg.to_field(1+F(1)/(N[i][i]*g))
                assert sign(d)>=0 and compare(d,ONE)<0
                endpoints[side][a]=(p,w,d)
        for side in (-1,1):
            row=endpoints[side]
            assert len(row)==m
            for i in A:
                p,w,d=row[i]
                values=tuple(row[j][2] if row[j][1]==w else () for j in A)
                count=sum(bool(x) for x in values)
                if count>=3:
                    # Designate i as root by moving it to position zero first.
                    b=(i,*(j for j in A if j!=i))
                    matrix=tuple(tuple(M[v][t] for t in b) for v in b)
                    tag,orbit=decorate(matrix,tuple(values[v] for v in b))
                    h=K[idx[i]]
                    s=lookup[p,h]
                    assert (orbit,s) in tags(8)[tag] and count==s[0]+1
                    seen[tag,orbit]+=1
                    counts["large_incidence"]+=1
                for j in A:
                    v=row[j][2]
                    if i==j:
                        continue
                    k=M[i][j][1]
                    assert compare(d,prod(v,k))>=0
                    if row[j][1]!=w:
                        assert compare(prod(d,v),k)>=0
                        counts["separated_lengths"]+=1
        for i,j in combinations(A,2):
            a,b=K[idx[i]],K[idx[j]]
            size=pairs[a,b]
            same=sum(endpoints[k][i][1]==endpoints[k][j][1] for k in (-1,1))
            assert (size==4)==(same==2) and (size>=6 or same)
            counts["common_"+str(same)]+=1
        for i in A:
            assert any(endpoints[k][i][2]!=ZERO for k in (-1,1))
    assert expected==seen and sum(seen.values())==360
    assert counts["common_2"]==2*168
    return dict(counts)
