"""Price groups using a single occurrence of an old component.

Each record occupies some of its nodes and some of the complement.
The two budgets and the pair test are imposed simultaneously.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict,Counter
from itertools import combinations
from . import compact_angular_affine as ab,compact_angular_shared as sh
from . import compact_angular_network as net,compact_angular_legs as leg
from . import compact_angular_completion as comp,compact_angular_model as am
from . import compact_angular_extension as ex,compact_angular_conjugates as alg
from .compact_angular_conjugates import ONE,ZERO,prod,add,sub,sign
from .compact_distances import O,Z

DESCRIPTION="research/global_formulation/compact_angular_slots.md"


def slots(s):
    assert all(len(v)==1 and v[0] for v in s[2])
    return tuple(v[0] for v in s[2])


def remainder(s,x):
    v=list(s[2])
    v.remove((x,))
    return tuple(v)


@lru_cache(165000)
def possible(n,s,x,t,y):
    """Force the indicated pair of contacts to be in the same occurrence."""
    T,b,i,_=x
    if y[:2]!=(T,b):
        return False
    u,v=i.bit_count(),y[2].bit_count()
    if u+v>T[1] or s[0]-u+t[0]-v>n-T[1]:
        return False
    W=sh.links(x,y)
    if not W:
        return False
    P=prod(s[1],t[1])
    dotted=sign(sub(P,ONE))>0
    if dotted and sh.bounds(s[2])+sh.bounds(t[2])-T[1]<=n:
        for z,h in W:
            c=add(ONE,z)
            if sign(sub(P,prod(c,c)))>0:
                return True
    meet=sh.labels(P)
    if not meet and not dotted:
        return False
    B=sh.joint(remainder(s,x),remainder(t,y))
    for r,ban,k in B:
        if k+T[1]>n:
            continue
        for z,h in W:
            v=add(z,r)
            if dotted:
                c=add(ONE,v)
                if sign(sub(P,prod(c,c)))>0:
                    return True
            if any(d==v and key&~(ban|h) for d,key in meet):
                return True
    return False


def neighborhood(n,X):
    K=[0]*len(X)
    for i,(s,x) in enumerate(X):
        for j in range(i,len(X)):
            t,y=X[j]
            if possible(n,s,x,t,y):
                K[i]|=1<<j
                K[j]|=1<<i
    return tuple(K)


def reduced(n,X):
    """Identify rows with identical neighbors and costs."""
    K=neighborhood(n,X)
    kinds=defaultdict(list)
    for j,(s,x) in enumerate(X):
        a=x[2].bit_count()
        kinds[a,s[0]-a,K[j]].append(j)
    J=sorted(kinds,key=lambda k:(k[2].bit_count(),k))
    reps=[kinds[k][0] for k in J]
    Y=[(a,b) for a,b,q in J]
    R=[sum(1<<r for r,v in enumerate(reps) if (K[i]>>v)&1) for i in reps]
    index={X[j]:i for i,k in enumerate(J) for j in kinds[k]}
    assert len(index)==len(X)
    return tuple(Y),tuple(R),index


def charge(n,r,Y,K,pay):
    """Maximum sum conditional on the presence of one letter."""
    @lru_cache(None)
    def best(a,b,S):
        gain=0
        for j in net.active_bits(S):
            if not pay[j]:
                continue
            u,v=Y[j]
            if u<=a and v<=b:
                q=pay[j]+best(a-u,b-v,S&K[j]&(-1<<j))
                if q>gain:
                    gain=q
        return gain
    result=tuple(Q(pay[j],pay[j]+best(r-u,n-r-v,K[j])) if pay[j] else Z
                 for j,(u,v) in enumerate(Y))
    best.cache_clear()
    return result


def prices(n,T,X):
    Y,K,index=reduced(n,X)
    r=T[1]
    assert all(u<=r and v<=n-r and u+v>=2 for u,v in Y)
    pay=sorted({tuple(f(a,b) for a,b in Y) for f in
                (lambda a,b:1,lambda a,b:a+b,lambda a,b:a,
                 lambda a,b:b,lambda a,b:(a+b)*(a+b-1)//2,
                 lambda a,b:int(a>0),lambda a,b:int(a==0))})
    V=sorted({charge(n,r,Y,K,z) for z in pay if any(z)})
    V=[v for v in V if not any(u!=v and all(a>=b for a,b in zip(u,v,strict=True)) for u in V)]
    return index,tuple(V),len(Y),sum(i.bit_count() for i in K)


def eligible(s):
    return bool(s[2]) and not ab.forbidden(s) and leg.observation(s) is not None


@lru_cache(None)
def books(n):
    ledger=defaultdict(list)
    full=defaultdict(list)
    for s in sh.catalog(n):
        if not eligible(s):
            continue
        for y in sorted(set(slots(s))):
            T=y[0]
            assert s[0]-y[2].bit_count()<=n-T[1]
            if alg.rational(s[1],1)<=0:
                ledger[T,alg.fingerprint(s[1])].append((s,y))
            if s[0]>=3:
                ledger[T,()].append((s,y))
            full[T].append((s,y))
    D=[]
    for (T,f),X in sorted(ledger.items()):
        if X:
            D.append((T,f,*prices(n,T,sorted(X))))
    # Every occurrence admits the ordinary rank prices including heights above one.
    for T,X in sorted(full.items()):
        r=T[1]
        X=sorted(X)
        d={a:j for j,a in enumerate(X)}
        L=[tuple(Q(s[0],n) for s,x in X),tuple(Q(x[2].bit_count(),r) for s,x in X)]
        if r<n:
            L.append(tuple(Q(s[0]-x[2].bit_count(),n-r) for s,x in X))
        D.append((T,None,d,tuple(sorted(set(L))),0,0))
    return tuple(D)


def domain(n):
    c=Counter()
    per=defaultdict(Counter)
    for T,f,index,V,k,q in books(n):
        if f is None:
            c['all_slots']+=len(index)
            c['all_rank_prices']+=len(V)
            continue
        r=per['small' if f else 'large']
        r['classes']+=1
        r['slots']+=len(index)
        r['reduced']+=k
        r['priced_rows']+=len(V)
        r['compatible_ordered_reduced_pairs']+=q
        z=sum(sum(row[i]==1 for row in V)>0 for i in set(index.values()))
        r['with_unit_cost']+=z
        r['largest_class']=max(len(index),r['largest_class'])
    return dict(dimension=n,common=dict(c),limits={k:dict(v) for k,v in per.items()})


def read_slots(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    data=defaultdict(list)
    def label(i,j):
        x=-G[i][j]
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        assert x*x==1+x
        return 5
    known={(g,U):P for g,U,P in comp.completions(8)}
    for g,U,S,R in comp.measured_sides(G,V):
        for j,star in sh.projected_group(8,g,U,known[g,U]):
            h=S[j]
            p,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{h}]
            s=sh.signature(g,U,j,star)
            assert eligible(s)
            found=[]
            for T,L in am.match_components(V[p],G,ex.components(8)):
                ties=tuple((b,label(h,i)) for b,i in enumerate(L) if G[h][i]!=0)
                if not ties:
                    continue
                marks=tuple(b for b,i in enumerate(L) if i in S)
                slot=sh.code(T,5,marks,ties)
                data[p,T,tuple(sorted(L))].append((s,slot))
                found.append(slot)
            assert slots(s)==tuple(sorted(found))
    return data


def measured(fixture):
    data=read_slots(fixture)
    c=Counter(occurrences=len(data))
    for (p,D,L),items in data.items():
        c['contacts']+=len(items)
        for (s,x),(t,y) in combinations(items,2):
            assert possible(8,s,x,t,y) and possible(8,t,y,s,x)
            c['compatible_pairs']+=1
        for T,f,index,V,k,q in books(8):
            if T!=D:
                continue
            W=[index[i] for i in items if i in index]
            if not W:
                continue
            assert all(sum(row[i] for i in W)<=1 for row in V)
            c['price_controls']+=len(V)
            if len(W)>1 and f is not None:
                c['multi_controls']+=len(V)
    assert c['occurrences'] and c['compatible_pairs'] and c['price_controls']
    return dict(c)


def symbolic():
    # Each occurrence uses 3 internal and 5 external nodes in total.
    d=((1,2),(2,0),(0,3))
    K=(7,7,3)
    a=charge(8,3,d,K,(3,2,3))
    assert a==(Q(3,8),Q(2,8),Q(3,8))
    b=charge(8,3,d,(3,3,0),(1,1,1))
    assert b==(Q(1,2),Q(1,2),O)
    # An isolated mark exchanges with the middle of A7 through label 5.
    # This is a local endpoint calculation, with no global realization claim.
    t,u=(('A',1),0),(('A',7),3)
    assert alg.diagonal(t)==ONE and alg.diagonal(u)==alg.vec(4)
    g=sub(alg.C2[5],alg.vec(Q(1,4)))
    s,=ab.marks(9,t,u,5,g)
    z,=ab.marks(9,u,t,5,alg.scale(g,4))
    assert sorted(y[0][1] for y in slots(s))==[1,3,3]
    assert len(slots(z))==1 and slots(z)[0][0]==('A',7)
    # With A5 in place of A7 a neighbor may be released as well.
    v=(('A',5),2)
    assert not ab.marks(9,t,v,5,sub(alg.C2[5],alg.vec(Q(1,3))))
    return dict(two_budget_controls=2,singleton_contact_controls=3)
