"""A shared speed across the unmarked axes of two entering groups.

Clear the n-1 retained walls once. Use outward intervals in the same
two variables for both side contacts and the wall at the other end.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from itertools import product
from . import compact_angular_squares as tw,compact_angular_legs as leg
from . import compact_angular_shared as sh,compact_angular_conjugates as alg
from .compact_angular_conjugates import C,C2,ONE,ZERO,add,sub,div,prod,sign,vec

DESCRIPTION="research/global_formulation/compact_angular_slope.md"
S=10**8


def ceiling(x,y):
    return -((-x)//y)


@lru_cache(400000)
def enclosure(u,square_root=False):
    a,b=leg.enclosure(u)
    if not square_root:
        return a*S//1,-(-b*S//1)
    x=isqrt(a*S*S//1)
    y=isqrt(b*S*S//1)
    return x,y+int(y*y<b*S*S)


def cost(A,U,i):
    V=alg.dual(A)
    return sh.sumk(prod(C[m],V[j][i]) for j,m in U)


@lru_cache(70000)
def branch(A,x,y,z):
    V=alg.dual(A)
    out=set()
    for i in range(len(A)):
        w=[cost(A,L,i) for L in (x,y,z)]
        for m in range(3,7):
            b=prod(C2[m],V[i][i])
            if alg.rational(b,1)>=0:
                continue
            out.add((b,*(prod(C[m],v) for v in w),False))
        if len(A)==1:
            out.add((vec(Q(81,100)),*(prod(vec(Q(9,10)),v) for v in w),True))
    return tuple(sorted(out))


@lru_cache(28000)
def combinations_of_contacts(parts):
    if not parts:
        return ((ZERO,ZERO,ZERO,ZERO,False),)
    old=combinations_of_contacts(parts[1:])
    new=set(old)
    for a,b,c,d,e in branch(*parts[0]):
        for x,y,z,h,k in old:
            v=add(a,x)
            if alg.rational(v,1)<0:
                new.add((v,add(b,y),add(c,z),add(d,h),e or k))
    return tuple(sorted(new))


def extra_costs(n):
    """A list of rank and retained cost pairs for a nonzero extra contact."""
    choices=set()
    for T in tw.ex.components(n):
        for s in ((5,6) if T==tw.am.BIG else (5,)):
            D=alg.dual(sh.graph(T,s))
            for i in range(len(D)):
                for l in range(3,7):
                    x=prod(D[i][i],C2[l])
                    if alg.rational(x,1)<0:
                        choices.add((len(D),x))
    return choices


@lru_cache(None)
def spare(n):
    if not n:
        return (ZERO,)
    base=extra_costs(n)
    states={0:{ZERO}}
    for k in range(n):
        for a,b in base:
            if k+a<=n:
                item=states.setdefault(k+a,set())
                for v in states.get(k,()):
                    x=add(v,b)
                    if alg.rational(x,1)<0:
                        item.add(x)
    return tuple(sorted(set.union(*states.values())))


@lru_cache(40000)
def range_b(x,extra,tail):
    lo,hi=enclosure(sub(ONE,x))
    # If the visible list is empty, an isolated extra node can have
    # arbitrarily high label. No lower bound is needed in that case.
    if tail or (x==ZERO and extra):
        return 0,hi
    other=max((a for a in spare(extra) if alg.rational(add(x,a),1)<0),
              key=lambda z:leg.enclosure(z)[1])
    a=enclosure(other)[1]
    return max(0,lo-a),hi


# All intervals have a closed lower endpoint. None is positive infinity.
@lru_cache(60000)
def slopes(c,g,tail):
    """Enclose (c+mu)/sqrt(g), including every label >6 and all dotted values."""
    if tail and c!=ZERO:
        return ((enclosure(div(leg.square(c),g),True)[0],None),)
    q=[enclosure(div(leg.square(add(c,C[m])),g),True) for m in range(2,7)]
    last=add(c,vec(Q(9,10)))
    q.append((enclosure(div(leg.square(last),g),True)[0],None))
    return tuple(q)


@lru_cache(150000)
def lower(a,p,b):
    """Lower bound on positive root for (a+p*rho)^2+b*rho^2=1."""
    if p is None or a>=S:
        return 0
    z=S*S-a*a
    x=S*S*p*p+b*S*z
    y=isqrt(x)
    k=a*p+y+int(y*y<x)
    assert k>0
    return (S*z)//k


@lru_cache(150000)
def upper(a,p,b):
    if a>=S:
        return 0
    z=S*S-a*a
    d=a*p+isqrt(S*S*p*p+b*S*z)
    return ceiling(S*z,d) if d else None


def cap(v,w):
    return w if v is None else v if w is None else min(v,w)


def merge(v,L,R):
    """Feasible rho interval for one more affine comparison p*rho <= q."""
    p,q=v
    if p>0:
        R=cap(R,q*S//p)
    elif p<0:
        L=max(L,ceiling(q*S,p))
    elif q<0:
        return -1,-1
    return L,R


@lru_cache(60000)
def wall(j,c,tail):
    if not j:
        return ((0,None),)
    return tuple((S*S//v if v is not None else 0,
                  ceiling(S*S,u) if u else None)
                 for u,v in reversed(slopes(c,alg.recip(j),tail)) if v!=0)


def price(A,P,B,U):
    """A bounds the old leg, P the contact coefficient, U the current best speed."""
    a,b=A
    u,v=P
    if v==0 and b==0:
        return None
    L=lower(b,v,B[1])
    floor=a+(u*max(L,lower(a,u,B[1])))//S
    if floor>=U:
        return None
    R=upper(a,u,B[0])
    if R is not None and L>R:
        return None
    return u,v,L,R,floor


def best_bound(views,wall_scale,parts,extra):
    # Each view is (squared entering height, interval for old leg tangent).
    best=S
    g,A=views[0]
    U,V=A
    if len(views)==2:
        h,D=views[1]
        X,Y=D
    for cost0,c,d,e,tail in combinations_of_contacts(parts):
        B=range_b(cost0,extra,tail)
        W=wall(wall_scale,d,tail)
        options=[t for P in slopes(c,g,tail) if (t:=price(A,P,B,best)) is not None]
        if not options:
            continue
        if len(views)==1:
            other=[(0,None,0,None,0)]
            X,Y=0,0
        else:
            other=[t for P in slopes(e,h,tail) if (t:=price(D,P,B,best)) is not None]
        for (u,v,l,r,uy),(p,q,m,w,py) in product(options,other):
            a,b=max(l,m),cap(r,w)
            if b is not None and b<a:
                continue
            if q is not None:
                a,b=merge((u-q,Y-U),a,b)
                if a<0:
                    continue
            if v is not None and len(views)==2:
                a,b=merge((p-v,V-X),a,b)
                if a<0:
                    continue
            if b is not None and b<a:
                continue
            for small,big in W:
                rho=max(a,small)
                if (b is not None and rho>b) or (big is not None and rho>big):
                    continue
                best=min(best,max(uy,py,U+(rho*u)//S,X+(rho*p)//S))
    assert 0<=best<=S
    return best


@lru_cache(170000)
def estimate(n,rows,ids,j):
    k,i=j
    extra=n-sum(T[1] for T,b,U,V in rows)-int(k<0)
    assert extra>=0
    parts=tuple(sorted(tw.reduced(rows,j)))
    diag=None
    views=[]
    for ix,g in enumerate(ids):
        d=ZERO
        if k>=0:
            T,b,U,V=rows[k]
            L=(U,V)[ix]
            if L:
                d=leg.differences((T,b,0,L))[1][i]
            diag=alg.dual(sh.graph(T,b))[i][i]
        assert leg.compare(d,g)<0
        views.append((g,enclosure(div(d,g),True)))
    return best_bound(views,diag,parts,extra)


def residual(n,record):
    s,t,rows,m=record
    X=set(tw.markings(rows,0,s[1]))
    if t:
        X.update(tw.markings(rows,1,t[1]))
    assert len(X)==s[0]+(t[0] if t else 0)
    for k,(T,b,U,V) in enumerate(rows):
        for j in range(T[1]):
            if (k,j) not in X:
                yield (k,j),1
    r=n-sum(T[1] for T,b,U,V in rows)
    assert r>=0
    if r:
        yield (-1,-1),r


def single(s):
    rows=tuple((T,b,U,()) for T,b,marks,U in leg.label(s))
    return s,(),rows,0


def facts(n,r):
    s,t,R,m=r
    ids=(s[1],t[1]) if t else (s[1],)
    for j,k in residual(n,r):
        z=estimate(n,R,ids,j)
        initial=0
        for a,g in enumerate(ids):
            v=ZERO
            if j[0]>=0 and (B:=R[j[0]][2+a]):
                T,b=R[j[0]][:2]
                v=leg.differences((T,b,0,B))[1][j[1]]
            initial=max(initial,enclosure(div(v,g),True)[0])
        assert z>=initial
        yield j,k,z,initial


def domain(n):
    counts={}
    for name in ("near","three"):
        items,pairs,report=tw.profiles(n,name)
        for role,records in (("one",map(single,items)),("two",pairs)):
            data=Counter()
            for r in records:
                data["records"]+=1
                failed=False
                for j,k,v,u in facts(n,r):
                    data["axes"]+=k
                    data["improved"]+=k*(v>u)
                    data["large_gain"]+=k*(v-u>S//5)
                    data["speed_at_least_half"]+=k*(v>=S//2)
                    data["sum_scaled"]+=v*k
                    failed|=v==S
                data["incompatible"]+=failed
            counts[name+"_"+role]=dict(data)
    return dict(dimension=n,counts=counts)


def measured(fixture):
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    class Replay:
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    _,controls=tw.measured(Replay)
    def label(i,j):
        if i<0 or j<0:
            return 2
        x=leg.to_field(-G[i][j]/2)
        if leg.compare(x,ONE)>0:
            return 0
        m,=[h for h,y in C.items() if x==y]
        return m
    stats=Counter()
    for p,h,w,record in controls:
        I=V[p]
        chosen=tw.am.match_components(I,G,tw.ex.components(8))
        for a,b in ((h,-1),(w,-1),(h,w)):
            R=[]
            match={}
            for T,indices in chosen:
                x,y=[tuple((i,label(j,r)) for i,j in enumerate(indices) if label(j,r)!=2) for r in (a,b)]
                if x or y:
                    for i,j in enumerate(indices):
                        match[len(R),i]=[j]
                    old=label(*indices) if T==tw.am.BIG else 5
                    R.append((T,old,x,y))
            match[-1,-1]=sorted(set(I)-{v[0] for v in match.values()})
            s=tw.identify(R,0)
            t=tw.identify(R,1) if b>=0 else ()
            raw=s,t,tuple(R),label(a,b)
            W=record if b>=0 else single(s)
            assert sorted((k,u) for j,k,u,x in facts(8,W))==sorted((k,u) for j,k,u,x in facts(8,raw))
            for j,k,u,base in facts(8,raw):
                assert len(match[j])==k
                for axis in match[j]:
                    q,=[q for q,J in enumerate(V) if q!=p and set(I)-{axis}<=set(J)]
                    r,=set(V[q])-set(I)
                    assert r not in (a,b)
                    v=dot(rays[p],rays[q])
                    y=1-norms[p]*norms[q]/(v*v)
                    assert (y-Q(u*u,S*S)).sign()>=0
                    stats["single" if b<0 else "pair"]+=1
                    stats["positive_price"]+=u>0
                    stats["extra_price"]+=u>base
                    stats["outside"]+=j==(-1,-1)
    assert stats["single"]==360 and stats["pair"]==32
    return dict(stats)


def symbolic():
    for a,p,b in ((0,0,S),(S//4,S//2,0),(0,S//2,S//2),(S//3,3*S,S)):
        l=lower(a,p,b)
        r=upper(a,p,b)
        assert l<=r
        assert (a*S+p*l)**2+b*S*l*l<=S**4<= (a*S+p*r)**2+b*S*r*r
    # With zero old leg, a unit slope and unit b, the positive solution
    # has speed 1/sqrt(2). The greater label tail only increases the speed.
    assert lower(0,S,S)==isqrt(S*S//2)
    assert wall(ONE,ZERO,False)[-1]==(2*S,2*S)
    a=best_bound(((ONE,(0,0)),),None,(),0)
    assert a==isqrt(S*S//5)
    # If the two old legs coincide and their contact lattices have no
    # common small value, at least one of the two new labels is in the tail.
    b=best_bound(((ONE,(0,0)),(vec(Q(7,8)),(0,0))),None,(),0)
    assert b>S*3//5
    return {"extra_checks":8}
