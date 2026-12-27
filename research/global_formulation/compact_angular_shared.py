"""Match two entering walls on the same old spherical components.

Each mark and its contacts use a single irreducible component.
Only sums of ranks and mixed inverse contributions survive the matching.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as Q
from . import compact_angular_conjugates as alg,compact_angular_branches as branch
from . import compact_angular_extension as ex,compact_angular_groups as gr
from . import compact_angular_incidence as mark,compact_angular_completion as comp
from . import compact_angular_model as am,compact_endpoint_reach as core
from .compact_angular_conjugates import ZERO,ONE,C,add,sub,prod,sign,div,scale

DESCRIPTION="research/global_formulation/compact_angular_shared.md"


def sumk(entries):
    s=ZERO
    for x in entries:
        s=add(s,x)
    return s


@lru_cache(None)
def graph(T,m):
    return mark.labels(T,m)


@lru_cache(None)
def sym(T):
    return branch.isos(graph(T,5))[1]


def code(T,b,marks,ties):
    """One component, marks and contacts of an entering normal in its coordinates."""
    assert b==5 or (b==6 and T==am.BIG)
    assert marks or ties
    assert len(ties)==len(set(i for i,m in ties))
    return min((T,b,sum(1<<f[j] for j in marks),tuple(sorted((f[j],m) for j,m in ties)))
               for f in sym(T))


@lru_cache(None)
def weights(cell):
    T,b,_,ties=cell
    D=alg.dual(graph(T,b))
    return tuple(sumk(prod(row[j],C[m]) for j,m in ties) for row in D)


@lru_cache(None)
def branches(diagonal):
    """The components met by the missing side after removing every other side."""
    def strip(label):
        return tuple(sorted((m,strip(t)) for m,t in label[1]))
    return tuple(sorted((m,strip(t)) for m,t in diagonal[1][1]))


@lru_cache(None)
def hidden(item):
    m,tree=item
    size=lambda t:1+sum(size(r) for b,r in t)
    n=size(tree)
    cells=set()
    for T in ex.components(n):
        if T[1]!=n:
            continue
        for v in range(n):
            if ex.tree(graph(T,5),v)==tree:
                cells.add(code(T,5,(),((v,m),)))
    c,=cells
    return c


@lru_cache(15000)
def contacts(A,L,B):
    """Delete all marks inside the one proposed component and place the missing bonds."""
    opts=[]
    for J in ex.cparts(A,L):
        D=core.sub(A,J)
        allowed=set()
        for r,v in enumerate(J):
            label=ex.tree(D,r)
            for k,(m,Y) in enumerate(B):
                if Y==label:
                    allowed.add((v,m,k))
        if allowed:
            opts.append(sorted(allowed))
    assignments=[((),0)]
    for choices in opts:
        prior=list(assignments)
        for v,m,j in choices:
            for ties,mask in prior:
                if not (mask>>j)&1:
                    assignments.append((ties+((v,m),),mask|(1<<j)))
    return tuple(assignments)


@lru_cache(60000)
def offer(T,b,L,direct,values,B):
    """Match the known entries (C u)_i simultaneously at every mark."""
    A=graph(T,b)
    D=alg.dual(A)
    initial=tuple((r,m) for r,m in zip(L,direct,strict=True) if m!=2)
    opts=set()
    for tail,mask in contacts(A,L,B):
        all_links=initial+tail
        if not all_links:
            continue
        if all(sumk(prod(D[r][s],C[m]) for s,m in all_links)==q
               for r,q in zip(L,values,strict=True)):
            opts.add((code(T,b,L,all_links),mask))
    return tuple(sorted(opts))


def margins(n,parts,B):
    """Possible local sections for each marked part, and the hidden components."""
    @lru_cache(None)
    def completion(slot,rank,mask):
        if rank<0:
            return ()
        if slot==len(parts):
            R=tuple(hidden(x) for j,x in enumerate(B) if not (mask>>j)&1)
            if sum(t[0][1] for t in R)>rank:
                return ()
            return (tuple(sorted(R)),)
        answer=set()
        for cell,k in parts[slot]:
            if not k&mask:
                possible=completion(slot+1,rank-cell[0][1],mask|k)
                if possible:
                    projected[slot].add(cell)
                    answer.update(possible)
        return tuple(sorted(answer))
    projected=[set() for options in parts]
    invisible=completion(0,n,0)
    completion.cache_clear()
    if not invisible:
        return None
    slots=[tuple(sorted(x)) for x in projected]
    assert all(slots)
    # Sort by canonical component and pad with the zero option.
    for j in range(max(map(len,invisible))):
        slots.append(tuple(sorted({row[j] if j<len(row) else () for row in invisible})))
    return tuple(sorted(slots))


def support(n,g,U,P,h):
    H=alg.projected(U)
    assert H
    a,A=gr.catalog()[g]
    B=branches(U[h][h])
    assert len(B)<=3 and all(3<=m<=5 for m,t in B)
    parts=[]
    for J,pool in P[h]:
        direct=tuple(A[h][i] for i in J)
        values=tuple(div(H[h][i],H[h][h]) for i in J)
        opts=set()
        for T,L in pool:
            b=A[J[0]][J[1]] if T==am.BIG and len(J)==2 else 5
            opts.update(offer(T,b,L,direct,values,B))
        parts.append(tuple(sorted(opts)))
    return margins(n,tuple(parts),B)


def projected_group(n,g,U,P):
    for h,height in enumerate(alg.group_heights(U)):
        if height is not None:
            yield h,(height,support(n,g,U,P,h))


@lru_cache(10000)
def paths(A,i,j):
    if i==j:
        return (i,)
    def extend(v,last):
        if v==j:
            return (v,)
        for k,b in enumerate(A[v]):
            if k==v or k==last or b==2:
                continue
            tail=extend(k,v)
            if tail:
                return (v,)+tail
    return extend(i,-1)


@lru_cache(8192)
def banned(A,s,t):
    """Bit m excludes label m by a parabolic subset through the indicated path."""
    D=alg.dual(A)
    a=sub(ONE,prod(alg.C2[s],D[0][0]))
    b=sub(ONE,prod(alg.C2[t],D[-1][-1]))
    if sign(a)<=0 or sign(b)<=0:
        return 0
    z=prod(prod(C[s],C[t]),D[0][-1])
    q=prod(a,b)
    return sum(1<<m for m,k in C.items() if prod(add(k,z),add(k,z))==q)


@lru_cache(120000)
def links(x,y):
    """Get mixed products on a joint realization of a single old component."""
    if y<x:
        return links(y,x)
    if not x or not y or x[:2]!=y[:2]:
        return ()
    T,b,s,U=x
    _,_,t,V=y
    f=weights(x)
    A=graph(T,b)
    combos=set()
    for rot in sym(T):
        if any(t>>i&1 and s>>r&1 for i,r in enumerate(rot)):
            continue
        W=tuple((rot[i],m) for i,m in V)
        z=sumk(prod(f[r],C[m]) for r,m in W)
        assert sign(z)>0
        ban=0
        for i,m in U:
            for j,r in W:
                way=paths(A,i,j)
                if (sum(j0 in way for j0,w in U)==1 and sum(j0 in way for j0,w in W)==1):
                    ban|=banned(core.sub(A,way),m,r)
        combos.add((z,ban))
    return tuple(sorted(combos))


def bounds(slots):
    return sum(min(x[0][1] if x else 0 for x in pool) for pool in slots)


@lru_cache(100000)
def joint(X,Y):
    """Product support and minimum required rank via a partial matching."""
    if not X:
        return ((ZERO,0,bounds(Y)),)
    if not Y:
        return ((ZERO,0,bounds(X)),)
    if Y<X:
        return joint(Y,X)
    L=X[1:]
    store={}
    def emit(v,b,r):
        if (v,b) not in store or store[v,b]>r:
            store[v,b]=r
    for t,b,r in joint(L,Y):
        emit(t,b,r+bounds(X[:1]))
    for j,W in enumerate(Y):
        for x in X[0]:
            for y in W:
                for z,ban in links(x,y):
                    for t,b,r in joint(L,Y[:j]+Y[j+1:]):
                        emit(add(z,t),b|ban,r+x[0][1])
    return tuple((z,b,r) for (z,b),r in sorted(store.items()))


@lru_cache(200000)
def labels(P):
    meet=alg.pair_product(P)
    if not meet:
        return ()
    rt=alg.square_root(P)
    if rt is None:
        assert all(not overlap for m,overlap in meet)
        return ((ZERO,sum(1<<m for m,t in meet)),)
    return tuple((sub(rt,C[m]),1<<m) for m,_ in meet)


@lru_cache(180000)
def options(n,a,b):
    """Bit zero permits disjointness, other bits indicate possible meeting labels."""
    u,X=a
    v,Y=b
    value=prod(u,v)
    meet=labels(value)
    dotted=sign(sub(value,ONE))>0
    if not meet and not dotted:
        return 0
    if dotted and not meet and bounds(X)+bounds(Y)<=n:
        return 1
    result=0
    for t,ban,r in joint(X,Y):
        if r>n:
            continue
        if dotted and not result&1:
            w=add(ONE,t)
            if sign(sub(value,prod(w,w)))>0:
                result|=1
        for z,key in meet:
            if z==t:
                result|=key&~ban
    return result


def signature(g,U,h,star):
    """Use only the rank, size, height and touched components of one group."""
    return len(U)-1,*star


@lru_cache(None)
def catalog(n):
    table=defaultdict(list)
    for k,(g,U,P) in enumerate(comp.completions(n)):
        for h,star in projected_group(n,g,U,P):
            table[signature(g,U,h,star)].append((k,h))
    return {k:tuple(v) for k,v in table.items()}


def accepts(n,s,t):
    a,u,X=s
    b,v,Y=t
    if a+b>n or not X or not Y:
        return False
    if bounds(X)+bounds(Y)<=n and sign(sub(prod(u,v),ONE))>0:
        return True
    return bool(options(n,(u,X),(v,Y)))


def diagnostics(n):
    C0=catalog(n)
    stats=Counter()
    stats["data"]=sum(map(len,C0.values()))
    stats["signatures"]=len(C0)
    stats["removed_signatures"]=sum(X is None for a,v,X in C0)
    stats["removed_entries"]=sum(len(K) for (a,v,X),K in C0.items() if X is None)
    active=sorted(k for k in C0 if k[-1] is not None)
    stats["unambiguous"]=sum(all(len(row)==1 for row in X) for a,v,X in active)
    stats["height_count"]=len(set(v for a,v,X in active))
    stats["nearby"]=sum(alg.rational(v,1)<=0 for a,v,X in active)
    large=[s for s in active if s[0]>=3]
    stats["large_groups"]=len(large)
    for j,s in enumerate(large):
        for t in large[j:]:
            stats["large_comparisons"]+=1
            if accepts(n,s,t):
                stats["large_compatible"]+=1
    sizes=defaultdict(Counter)
    for k,(a,u,X) in enumerate(active):
        for b,v,Y in active[k:]:
            if a+b>n:
                continue
            p=prod(u,v)
            if sign(sub(p,ONE))>0:
                continue
            s=sizes[a,b]
            s["tested"]+=1
            if labels(p):
                s["field"]+=1
                L=options(n,(u,X),(v,Y))
                if L:
                    s["allowed"]+=1
                    if L&(L-1)==0:
                        s["single_label"]+=1
                    if L==4:
                        s["orthogonal"]+=1
    return dict(dimension=n,counts=dict(stats),pair_counts={str(k):dict(v) for k,v in sorted(sizes.items())})


def assigned(pools,actual):
    if not pools:
        return not actual
    return any(assigned(pools[1:],actual[:j]+actual[j+1:])
               for j,c in enumerate(actual) if c in pools[0]) or (() in pools[0] and assigned(pools[1:],actual))


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    table={(g,U):P for g,U,P in comp.completions(8)}
    W=defaultdict(dict)
    counts=Counter()
    def label(a,b):
        x=-G[a][b]
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        if (x-2).sign()>0:
            return 0
        assert x*x==1+x and (x-1).sign()>0
        return 5
    for g,U,S,R in comp.measured_sides(G,V):
        for h,c in projected_group(8,g,U,table[g,U]):
            w=S[h]
            p,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{w}]
            observed=[]
            for T,L in am.match_components(V[p],G,ex.components(8)):
                marks=tuple(i for i,r in enumerate(L) if r in S)
                ties=tuple((i,label(w,r)) for i,r in enumerate(L) if label(w,r)!=2)
                if marks or ties:
                    assert ties and all(m in C for i,m in ties)
                    observed.append(code(T,5,marks,ties))
                    counts["component_slots"]+=1
            assert c[1] and assigned(c[1],observed),(p,h,w,c,observed)
            W[p][w]=c
            counts["groups"]+=1
    for v,S in W.items():
        for i,j in combinations(S,2):
            m=label(i,j)
            choices=options(8,S[i],S[j])
            assert choices&(1<<m),(v,i,j,m,S[i],S[j],choices)
            assert choices==options(8,S[j],S[i])
            counts["pairs"]+=1
            counts["meeting" if m else "disjoint"]+=1
            if choices==1<<m:
                counts["unique"]+=1
    assert counts["groups"]==82 and counts["pairs"]>0
    return dict(counts)


def symbolic():
    # Equal-height groups with a contact 1/2 on different isolated old
    # components have no mixed product. Sharing the component changes the
    # product by 1/4, but cannot identify two marked roots.
    isolated=code(("A",1),5,(0,),((0,3),))
    free=code(("A",1),5,(),((0,3),))
    assert not links(isolated,isolated)
    d,=links(isolated,free)
    assert d[0]==alg.vec(Q(1,4)) and d[1]&(1<<3)
    assert not options(1,(C[3],((isolated,),)),(C[3],((isolated,),)))
    assert options(2,(C[3],((isolated,),)),(C[3],((isolated,),)))==1<<3
    assert not options(2,(alg.vec(Q(3,4)),((isolated,),)),(alg.vec(Q(3,4)),((free,),)))
    return dict(marked_rank_checks=2,parabolic_checks=2)
