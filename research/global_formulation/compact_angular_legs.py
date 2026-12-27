"""Follow a fixed entering wall over an edge it does not close."""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from functools import lru_cache,cmp_to_key
from . import compact_angular_shared as sh,compact_angular_conjugates as alg
from . import compact_angular_branches as branch,compact_angular_groups as gr
from . import compact_angular_model as am,compact_angular_completion as comp
from . import compact_angular_directions as dr,compact_angular_extension as ex
from . import compact_endpoint_reach as core
from .compact_angular_conjugates import ZERO,ONE,prod,add,sub,scale,sign,div,C
from .compact_distances import O,Z,Row,root
from .compact_angular_model import down,up,join
DESCRIPTION="research/global_formulation/compact_angular_legs.md"


def compare(x,y):
    return sign(sub(x,y))


def square(x):
    return prod(x,x)


@lru_cache(30000)
def enclosure(x):
    """Rational lower and upper estimates on a nonnegative field element."""
    assert sign(x)>=0
    if x==ZERO:
        return Z,Z
    if not any(x[2:]):
        return (Q(x[1],x[0]),)*2
    d=1<<96
    a=b=0
    from math import isqrt
    for j,v in enumerate(x[1:]):
        z=isqrt(alg.D[j]*d*d)
        a+=z*v+min(0,v)
        b+=z*v+max(0,v)
    return max(Z,Q(a,d*x[0])),Q(b,d*x[0])


@lru_cache(None)
def omit(cell,j):
    """The remaining components on which this wall has a positive contact."""
    T,b,mask,ties=cell
    A=sh.graph(T,b)
    if j<0:
        return (sh.code(T,b,(),ties),)
    parts=[]
    for I in ex.cparts(A,(j,)):
        links=[(I.index(r),m) for r,m in ties if r in I]
        if links:
            D,perms=branch.isos(core.sub(A,I))
            perm=perms[0]
            parts.append(sh.code(D,5,(),tuple((perm[r],m) for r,m in links)))
    return tuple(sorted(parts))


def erase(rows,i=-1,j=-1):
    return tuple(sorted(z for k,x in enumerate(rows) for z in omit(x,j if i==k else -1)))


@lru_cache(None)
def differences(cell):
    T,b,mask,ties=cell
    A=sh.graph(T,b)
    D=alg.dual(A)
    X=sh.weights(cell)
    weight=sh.sumk(prod(C[m],X[i]) for i,m in ties)
    drops=tuple(div(square(k),row[i]) for i,(k,row) in enumerate(zip(X,D,strict=True)))
    assert all(sign(x)>0 for x in drops)
    return weight,drops


@lru_cache(None)
def profile(B):
    """Squared height and inverse-diagonal drops at the marked nodes."""
    g=sub(sh.sumk(differences(x)[0] for x in B),ONE)
    values=[]
    for x in B:
        for u in differences(x)[1]:
            if compare(u,g)>0:
                values.append(u)
    return g,tuple(sorted(values,key=cmp_to_key(compare),reverse=True))


@lru_cache(None)
def minimum(B):
    """Minimum squared leg numerator if the leg is nonzero."""
    P=alg.vec(Q(1,4))
    for cell in B:
        T,b,mask,links=cell
        E=alg.dual(sh.graph(T,b))
        for i,x in enumerate(sh.weights(cell)):
            d=sub(alg.vec(4),E[i][i])
            if sign(d)>0:
                t=div(square(x),d)
                if compare(t,P)<0:
                    P=t
    assert sign(P)>0
    return P


def label(s):
    a,g,X=s
    if X is None:
        return None
    # All these occurrences have one determined answer for each touched
    # component. Never turn an unproved uniqueness assumption into a cut.
    assert all(len(r)==1 and r[0] for r in X)
    cells=tuple(r[0] for r in X)
    B=erase(cells)
    G,V=profile(B)
    assert G==g and sum(x[2].bit_count() for x in cells)==a
    if len(V)!=a:
        return None
    for cell in cells:
        k=cell[2]
        for j,u in enumerate(differences(cell)[1]):
            if compare(u,g)==0 or bool((k>>j)&1)!=(compare(u,g)>0):
                return None
    return cells


@lru_cache(30000)
def observation(s):
    cells=label(s)
    if not cells:
        return None
    a,g,X=s
    marked=[]
    exterior=[]
    for i,cell in enumerate(cells):
        T,b,mask,ties=cell
        for j,u in enumerate(differences(cell)[1]):
            if (mask>>j)&1:
                marked.append((T,j,div(g,u)))
                continue
            B=erase(cells,i,j)
            G,V=profile(B)
            if sign(G)<=0 or not a<=len(V)<=4:
                return None
            if any(w==G for y in B for w in differences(y)[1]):
                return None
            assert add(G,u)==g and compare(u,minimum(B))>=0
            exterior.append((T,j,B))
    return erase(cells),tuple(marked),tuple(exterior)


@lru_cache(None)
def states(n):
    records=defaultdict(list)
    absent=[]
    for s in sh.catalog(n):
        A=observation(s)
        if A is None:
            absent.append(s)
            continue
        B,M,I=A
        assert len(M)+len(I)<=n
        for T,j,D in I:
            records[D].append(s)
    return {k:tuple(v) for k,v in records.items()},tuple(absent)


@lru_cache(10000)
def gap(B):
    """A positive return from an untouched component, or disappearance from the table."""
    g,V=profile(B)
    assert sign(g)>0 and 2<=len(V)<=4
    mandatory=sub(V[1],g)
    least=minimum(B)
    return mandatory if compare(mandatory,least)>0 else least


@lru_cache(20000)
def bound(n,B):
    """Minimum squared tangent for a starting zero leg, and the escape threshold."""
    g,V=profile(B)
    d=gap(B)
    best=d
    for a,h,X in states(n)[0].get(B,()):
        y=sub(h,g)
        assert sign(y)>0
        if compare(y,best)<0:
            best=y
    return div(best,add(g,best)),div(d,add(g,d))


def to_field(x):
    return add(alg.vec(x.a),scale(alg.pack([0,0,0,0,1,0,0,0]),x.b.numerator,x.b.denominator))


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    tables={(g,U):P for g,U,P in comp.completions(8)}
    info={}
    for g,U,S,R in comp.measured_sides(G,V):
        for h,star in sh.projected_group(8,g,U,tables[g,U]):
            w=S[h]
            p,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{w}]
            key=sh.signature(g,U,h,star)
            assert observation(key)
            info[p,w]=key
    counts=Counter()
    ts=ex.components(8)
    def contacts(I,h):
        def label(i):
            x=-G[h][i]
            if x==0:
                return 2
            if x==1:
                return 3
            if x*x==2:
                return 4
            assert x*x==1+x and (x-1).sign()>0
            return 5
        L=[]
        for T,S in am.match_components(I,G,ts):
            entries=tuple((r,label(i)) for r,i in enumerate(S) if G[h][i]!=0)
            if entries:
                L.append(sh.code(T,5,(),entries))
        return tuple(sorted(L))
    def height(p,h):
        t=dot(rays[p],walls[h])
        return to_field(t*t/(2*norms[p]))
    table=states(8)[0]
    for (p,h),key in info.items():
        a,g,X=key
        origin,M,E=observation(key)
        assert origin==contacts(V[p],h)
        assert height(p,h)==g
        expected=Counter(B for T,r,B in E)
        expected[origin]+=8-a-len(E)
        for i in V[p]:
            R=tuple(j for j in V[p] if j!=i)
            q,=[q for q,I in enumerate(V) if p!=q and set(R)<=set(I)]
            w,=set(V[q])-set(V[p])
            if h==w:
                continue
            B=contacts(R,h)
            expected[B]-=1
            base,marks=profile(B)
            v=height(q,h)
            x,y=sub(g,base),sub(v,base)
            assert sign(x)>=0 and sign(y)>=0 and (x!=ZERO or y!=ZERO)
            if x!=ZERO:
                assert compare(x,minimum(B))>=0
            if y!=ZERO:
                assert compare(y,minimum(B))>=0
            length=dot(rays[p],rays[q])
            t2=to_field(1-norms[p]*norms[q]/(length*length))
            # Check the squared addition law for the two lengths.
            lhs=prod(square(base),div(ONE,sub(ONE,t2)))
            A=prod(g,v)
            D=prod(x,y)
            left=sub(lhs,add(A,D))
            assert sign(left)>=0 and square(left)==scale(prod(A,D),4)
            counts["oriented_exterior"]+=1
            if x==ZERO:
                counts["zero_ends"]+=1
                low,escape=bound(8,B)
                assert compare(t2,low)>=0
                if compare(t2,escape)<0:
                    counts["below_escape"]+=1
                    assert (q,h) in info
            if compare(y,gap(B))<0:
                assert (q,h) in info
                counts["forced_group"]+=1
            if (q,h) in info:
                target=info[q,h]
                if y==ZERO:
                    assert observation(target)[0]==B
                else:
                    assert target in table[B]
                counts["retained"]+=1
            else:
                counts["departure"]+=1
        assert not any(expected.values())
    assert counts["oriented_exterior"]==360
    return dict(counts)


def domain(n):
    states0,absent=states(n)
    count=Counter()
    obs=sh.catalog(n)
    for s in obs:
        if observation(s) is None:
            continue
        B,M,E=observation(s)
        if len(M)+len(E)==n:
            continue
        low,escape=bound(n,B)
        count["outside_records"]+=1
        count["restricted_return"]+=int(low!=escape)
        count["needs_speed_at_least_one_half"]+=int(alg.rational(low,Q(1,2))>=0)
        count["needs_speed_at_least_one_third"]+=int(alg.rational(low,Q(1,3))>=0)
        count["must_return_or_half"]+=int(alg.rational(escape,Q(1,2))>=0)
        count["only_marks_in_support"]+=int(not E)
    return dict(dimension=n,letters=len(obs),excluded=len(absent),bases=len(states0),
                positive_legs=sum(map(len,states0.values())),counts=dict(count))


def symbolic():
    # Two bonds four give g=0 on two isolated
    # old roots. The minimum on a new contact is 1/6.
    T=("A",1)
    z=sh.code(T,5,(),((0,4),))
    B=(z,z)
    g,V=profile(B)
    assert g==ZERO and minimum(B)==alg.vec(Q(1,6))
    # A second example has a strictly positive base and two compulsory marks.
    y=sh.code(T,5,(),((0,5),))
    B=(z,y)
    g,V=profile(B)
    assert sign(g)>0 and len(V)==2
    assert gap(B)==sub(V[1],g) and compare(gap(B),minimum(B))>0
    return dict(strict_gap_controls=2)
