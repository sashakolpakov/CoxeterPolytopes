"""An obstruction to compactness from one wall and any subset of its contacts.

Use a recurrence for the inverse cost attainable on an old component.
Do not select a vertex forest. Subsets of a single spherical component
are bounded by its rank and shared across every group using it.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_shared as sh,compact_angular_legs as leg
from . import compact_angular_common as cm,compact_angular_conjugates as alg
from . import compact_angular_extension as ex,compact_angular_model as am
from . import compact_angular_completion as comp,compact_angular_matching as mat
from . import compact_endpoint_reach as core
from .compact_angular_conjugates import add,sub,prod,div,sign,ZERO,ONE,C
DESCRIPTION="research/global_formulation/compact_angular_affine.md"


@lru_cache(100000)
def cost(A,links):
    if not links:
        return ZERO
    D=alg.dual(A)
    return sh.sumk(prod(prod(C[p],C[q]),D[i][j]) for i,p in links for j,q in links)


@lru_cache(None)
def spectrum(T,b,contacts):
    """All values up to one on any subset of this touched component."""
    A=sh.graph(T,b)
    n=len(A)
    values=set()
    for subset in range(1<<n):
        L=tuple(i for i in range(n) if subset>>i&1)
        J={x:k for k,x in enumerate(L)}
        links=tuple((J[i],m) for i,m in contacts if i in J)
        x=cost(core.sub(A,L),links)
        if alg.rational(x,1)<=0:
            values.add(x)
    assert ZERO in values
    return tuple(sorted(values))


@lru_cache(30000)
def singular(B):
    """The marks play no role in testing a principal subset."""
    V={ZERO}
    for T,b,mask,ties in B:
        W=set()
        for d in spectrum(T,b,ties):
            for c in V:
                x=add(c,d)
                if x==ONE:
                    return True
                if alg.rational(x,1)<0:
                    W.add(x)
        V=W
    return False


def forbidden(s):
    if not s[2]:
        return True
    assert all(len(row)==1 and row[0] for row in s[2])
    return singular(leg.erase(tuple(row[0] for row in s[2])))


@lru_cache(None)
def branches(u):
    return tuple(sorted((m,ex.tree(sh.graph(D,5),v))
                        for D,v,m,big in alg.strip.root_data(u)[3]))


@lru_cache(80000)
def marks(n,t,u,m,g):
    """All simple contact options at the marked component. No retained forest."""
    T,i=t
    a,b=alg.diagonal(t),alg.diagonal(u)
    B=branches(u)
    value=prod(a,add(g,alg.recip(b)))
    y=alg.square_root(value)
    assert y is not None and sign(y)>0
    seen=set()
    for cell,mask in sh.offer(T,5,(i,),(m,),(y,),B):
        cells=tuple(sorted([cell]+[sh.hidden(x) for j,x in enumerate(B) if not (mask>>j)&1]))
        if sum(x[0][1] for x in cells)>n:
            continue
        s=1,g,tuple((x,) for x in cells)
        h,V=leg.profile(leg.erase(cells))
        assert h==g
        if len(V)==1 and not forbidden(s) and leg.label(s):
            seen.add(s)
    return tuple(sorted(seen))


@lru_cache(100000)
def pairs(n,k,t,u,l,h):
    """None means the untested tail. Empty means no candidate is possible."""
    m=k[1][0][1]
    if m not in C or am.BIG in (t[0],u[0]):
        return None
    a,b=alg.diagonal(t),alg.diagonal(u)
    allowed=alg.single_heights(n,k,t,u)
    assert allowed is not None
    D=[]
    for g in allowed:
        w=add(ONE,prod(g,b))
        if alg.rational(w,l)<0 or (h is not None and alg.rational(w,h)>0):
            continue
        j=div(prod(g,b),a)
        left=marks(n,t,u,m,g)
        right=marks(n,u,t,m,j)
        if left and right:
            D.append((w,left,right))
    return tuple(D)


def filtered(n,k,t,u,entry):
    l,h,left,right=entry
    W=pairs(n,k,t,u,l,h)
    if W is None:
        return entry
    if not W:
        return None
    assert h
    return max(l,min(leg.enclosure(w)[0] for w,a,b in W)),min(h,max(leg.enclosure(w)[1] for w,a,b in W)),left,right


def graphs(n):
    """Refine the common graph symmetrically, with unlimited cases retained."""
    for k,r,A,B,S in cm.graph(n):
        L={t:{} for t in A}
        R=L if k==r else {u:{} for u in B}
        for t,D in A.items():
            for u,entry in D.items():
                if k==r and u<t:
                    continue
                val=filtered(n,k,t,u,entry)
                if val:
                    a,b,x,y=val
                    L[t][u]=val
                    R[u][t]=a,b,y,x
        yield k,r,L,R,S


def domain(n):
    removed=set()
    leg_fail=set(leg.states(n)[1])
    stats=Counter()
    completions=defaultdict(list)
    for s,data in sh.catalog(n).items():
        bad=forbidden(s)
        stats['multiple']+=1
        if bad:
            removed.add(s)
            stats['multiple_affine']+=1
            stats['multiple_new']+=int(s not in leg_fail)
        for k,h in data:
            completions[k].append(bad)
    stats['known_simplexes']=len(completions)
    stats['simplexes_removed']=sum(any(B) for B in completions.values())
    supports=set()
    for k,r,A,B,C0 in graphs(n):
        stats['pairs_before']+=C0['kept']
        for entry,M in ([(k,A),(r,B)] if k!=r else [(k,A)]):
            for t,D in M.items():
                stats['singleton_rows']+=1
                if not D:
                    stats['rows_empty']+=1
                    continue
                union=set()
                for u,(l,h,x,y) in D.items():
                    stats['pairs_after']+=1
                    W=pairs(n,entry,t,u,l,h)
                    if W is None:
                        stats['tail_preserved']+=1
                        union.add(None)
                        continue
                    assert W
                    stats['exact_pairs']+=1
                    stats['distinct_lengths']+=len(W)
                    stats['distinct_profiles']+=sum(len(a) for w,a,b in W)
                    stats['pair_one_profile']+=int(sum(len(a) for w,a,b in W)==1)
                    for w,a,b in W:
                        union.update(a)
                        supports.update(a)
                if None not in union:
                    stats['exact_rows']+=1
                    stats['row_one_profile']+=int(len(union)==1)
                    stats['row_small']+=int(all(alg.rational(s[1],1)<=0 for s in union))
    assert stats['pairs_before']>=stats['pairs_after']
    stats['singleton_profiles']=len(supports)
    stats['singleton_near']=sum(alg.rational(s[1],1)<=0 for s in supports)
    return dict(dimension=n,counts=dict(stats))


def measured(fixture):
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    def label(i,j):
        x=-G[i][j]
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        if (x-2).sign()>0:
            return 0
        assert x*x==x+1
        return 5
    def get(p,h,marks):
        rows=[]
        for T,L in am.match_components(V[p],G,ex.components(8)):
            ties=tuple((j,label(i,h)) for j,i in enumerate(L) if G[i][h]!=0)
            marked=tuple(j for j,i in enumerate(L) if i in marks)
            if ties:
                rows.append((sh.code(T,5,marked,ties),))
        x=dot(rays[p],walls[h])
        g=leg.to_field(x*x/(2*norms[p]))
        s=len(marks),g,tuple(sorted(rows))
        assert leg.label(s) and not forbidden(s)
        return s
    known={(g,U):P for g,U,P in comp.completions(8)}
    count=Counter()
    for g,U,S,R in comp.measured_sides(G,V):
        for j,star in sh.projected_group(8,g,U,known[g,U]):
            h=S[j]
            p,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{h}]
            s=sh.signature(g,U,j,star)
            assert s==get(p,h,set(S)-{h})
            count['multiple']+=1
    keys=list(ex.sample_templates(G,V))
    rows=list(ex.measurement(sample,fixture))
    measured={(p,q):(i,k,t) for (p,i,q,_),(k,t,z,x,y) in zip(keys,rows,strict=True)}
    choices={}
    for k,r,L,R,S in graphs(8):
        choices[k],choices[r]=L,R
    for (p,q),(i,k,t) in measured.items():
        if k[0]!=1:
            continue
        h,r,u=measured[q,p]
        if not k[1][0][1]:
            count['dotted']+=1
            continue
        s,d=get(p,h,{i}),get(q,i,{h})
        l,b,*_=choices[k][t][u]
        W=pairs(8,k,t,u,l,b)
        if W is None:
            count['tail']+=1
            continue
        z=dot(rays[p],rays[q])
        L=leg.to_field(z*z/(norms[p]*norms[q]))
        assert any(w==L and s in a and d in c for w,a,c in W)
        count['singleton']+=1
    assert count['multiple']==82 and count['dotted']==32
    return dict(count)


def symbolic():
    A=('A',1)
    s=sh.code(A,5,(),((0,3),))
    d=sh.code(A,5,(),((0,4),))
    v=sh.code(A,5,(),((0,5),))
    assert singular((s,s,s,s)) and not singular((s,s,s))
    assert singular((d,d)) and not singular((d,v))
    # Three old nodes in a simply laced chain. The outer contacts
    # make a 4-cycle with the entering wall. One end alone is finite.
    C3=sh.code(('A',3),5,(),((0,3),(2,3)))
    assert singular((C3,))
    assert not singular((sh.code(('A',3),5,(),((0,3),)),))
    return dict(subset_controls=6)
