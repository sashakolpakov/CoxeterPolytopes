"""Retain one code for both orientations of a single edge with finite contacts."""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_affine as ab,compact_angular_shared as sh
from . import compact_angular_extension as ex,compact_angular_branches as branch
from . import compact_angular_model as am,compact_angular_common as cm
from . import compact_angular_legs as leg,compact_angular_conjugates as alg
from . import compact_angular_matching as mat,compact_endpoint_reach as core
from .compact_angular_conjugates import ONE,ZERO,add,sub,sign,div,prod,C

DESCRIPTION="research/global_formulation/compact_angular_reversal.md"


@lru_cache(None)
def key(D,x,y):
    def rotate(v,perm):
        return () if not v else (perm[v[0]],v[1],False)
    assert x or y
    return min((D,rotate(x,p),rotate(y,p)) for p in sh.sym(D))


@lru_cache(None)
def edge(s):
    """The two contacts on each branch, simultaneous up to one symmetry."""
    a,g,X=s
    assert a==1
    out=[]
    direct=[]
    for slot in X:
        (T,b,mask,ties),=slot
        assert b==5
        if not mask:
            (y,)=ties
            out.append(key(T,(),y))
            continue
        A=sh.graph(T,b)
        i=mask.bit_length()-1
        assert 1<<i==mask
        direct.append(dict(ties).get(i,2))
        for J in ex.cparts(A,(i,)):
            D,perms=branch.isos(core.sub(A,J))
            p=perms[0]
            (x,)=[(p[r],A[i][j]) for r,j in enumerate(J) if A[i][j]!=2]
            opt=[(p[J.index(j)],m) for j,m in ties if j in J]
            assert len(opt)<=1
            out.append(key(D,x,opt[0] if opt else ()))
    m,=direct
    return m,tuple(sorted(out))


@lru_cache(None)
def reverse(E):
    m,B=E
    return m,tuple(sorted(key(D,y,x) for D,x,y in B))


@lru_cache(140000)
def carries(E,k):
    m,B=E
    assert k[0]==1 and k[1][0][1]==m
    K=k[1]
    available=1
    for D,x,y in B:
        available=cm.merge(available,cm.masks(K,D,x,y))
    return bool(available&(1<<((1<<(len(K)-2))-1)))


def roots(E):
    m,B=E
    def code(Y):
        return tuple(sorted((x[1],ex.tree(sh.graph(D,5),x[0])) for D,x,y in Y if x))
    return code(B),code(reverse(E)[1])


@lru_cache(None)
def H(E):
    """Return the squared length cosine and the two squared heights."""
    m,B=E
    a=b=ONE
    q=C[m]
    for D,x,y in B:
        L=alg.dual(sh.graph(D,5))
        if x:
            a=sub(a,prod(alg.C2[x[1]],L[x[0]][x[0]]))
        if y:
            b=sub(b,prod(alg.C2[y[1]],L[y[0]][y[0]]))
        if x and y:
            q=add(q,prod(prod(C[x[1]],C[y[1]]),L[x[0]][y[0]]))
    assert sign(a)>0 and sign(b)>0
    w=div(prod(q,q),prod(a,b))
    v=sub(w,ONE)
    assert sign(v)>0
    return w,prod(b,v),prod(a,v)


def oriented(n,k,t,u,entry):
    L=ab.pairs(n,k,t,u,*entry[:2])
    if L is None:
        return None
    out={}
    for w,A,B in L:
        ys={reverse(edge(y)):y for y in B}
        for x in A:
            E=edge(x)
            if E not in ys or not carries(E,k):
                continue
            y=ys[E]
            assert reverse(reverse(E))==E
            assert carries(reverse(E),mat.reverse(k))
            assert H(E)==(w,x[1],y[1])
            assert roots(E)==(ab.branches(t),ab.branches(u))
            out[E]=x,y
    return out


def records(n):
    for k,r,A,B,_ in ab.graphs(n):
        for t,D in A.items():
            for u,entry in D.items():
                if k==r and u<t:
                    continue
                yield k,t,r,u,entry,oriented(n,k,t,u,entry)


def domain(n):
    stats=Counter()
    profiles={}
    templates=defaultdict(set)
    for k,t,r,u,entry,D in records(n):
        count=1 if (k,t)==(r,u) else 2
        stats['before']+=count
        if D is None:
            stats['preserved_tail']+=count
            continue
        if not D:
            stats['removed']+=count
            continue
        stats['known_pairs']+=count
        stats['known_orientations']+=count*len(D)
        stats['forced_pairs']+=count*int(len(D)==1)
        for E,(x,y) in D.items():
            for B,q,lhs,s in ((E,k,t,x),(reverse(E),r,u,y)):
                assert profiles.setdefault(B,(lhs,s))==(lhs,s)
                templates[B].add(q)
    close=lambda s:alg.rational(s[1],1)<=0
    stats['records']=len(profiles)
    stats['unoriented']=len({min(E,reverse(E)) for E in profiles})
    stats['symmetric']=sum(E==reverse(E) for E in profiles)
    stats['small']=sum(close(s) for t,s in profiles.values())
    stats['small_pairs']=len({min(E,reverse(E)) for E,(t,s) in profiles.items() if close(s)})
    stats['one_template']=sum(len(v)==1 for v in templates.values())
    stats['max_choices']=max(map(len,templates.values()))
    stats['total_template_choices']=sum(map(len,templates.values()))
    for E,(t,s) in profiles.items():
        assert reverse(E) in profiles
        if E==reverse(E):
            assert H(E)[1]==H(E)[2]
    assert stats['before']==stats['preserved_tail']+stats['known_pairs']+stats['removed']
    return dict(dimension=n,counts=dict(stats))


def measured(fixture):
    # The example has only dotted singleton exchanges. Test every
    # small-field edge as a pair of contacts, before requiring that
    # the corresponding singleton obstruction exists.
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    def label(i,h):
        x=-G[i][h]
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
    def read(p,i,h):
        rows=[]
        for T,L in am.match_components(V[p],G,ex.components(8)):
            ties=tuple((j,label(s,h)) for j,s in enumerate(L) if G[s][h]!=0)
            if i in L:
                if T==am.BIG:
                    return None
                marks=(L.index(i),)
            elif ties:
                marks=()
            else:
                continue
            rows.append((sh.code(T,5,marks,ties),))
        z=dot(rays[p],walls[h])
        s=1,leg.to_field(z*z/(2*norms[p])),tuple(sorted(rows))
        return s
    counts=Counter()
    for p,i,q,k in ex.sample_templates(G,V):
        h,=set(V[q])-set(V[p])
        if not label(i,h):
            counts['dotted']+=1
            continue
        x,y=read(p,i,h),read(q,h,i)
        if not x or not y:
            counts['unresolved_pool']+=1
            continue
        E=edge(x)
        assert edge(y)==reverse(E)
        z=dot(rays[p],rays[q])
        assert H(E)==(leg.to_field(z*z/(norms[p]*norms[q])),x[1],y[1])
        # With several marks the core has more than two sides.
        # Here just erase all extra marking information.
        assert carries(E,(1,k[1]))
        counts['checked']+=1
        if E==reverse(E):
            counts['symmetric']+=1
    assert counts['checked'] and counts['checked']+counts['unresolved_pool']+counts['dotted']==328
    return dict(counts)


def symbolic():
    t,u=(('A',1),0),(('A',7),3)
    w=alg.scale(alg.C2[5],4)
    g=sub(alg.C2[5],alg.vec(Q(1,4)))
    x,=ab.marks(9,t,u,5,g)
    y,=ab.marks(9,u,t,5,alg.scale(g,4))
    E=edge(x)
    assert E!=reverse(E) and reverse(E)==edge(y)
    assert H(E)==(w,g,alg.scale(g,4))
    A=((1,5,3,2,2),(5,1,2,2,2),(3,2,1,3,2),(2,2,3,1,3),(2,2,2,3,1))
    assert carries(E,(1,A))
    assert not carries(reverse(E),(1,A))
    return dict(reversal_controls=4)
