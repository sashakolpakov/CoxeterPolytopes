"""Group velocity prices with a pairwise product recurrence.

The active threshold is tanh^2 L < 1/3 or < 2/5. The primary
contact cost is a continuous variable whenever needed.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from collections import Counter,defaultdict
from typing import NamedTuple
from . import compact_angular_tiny as tiny,compact_angular_close as close
from .compact_angular_tiny import alg,am,sh,af
from .compact_distances import O,Z,HALF,root

DESCRIPTION="research/global_formulation/compact_angular_low.md"
K7=("I7",2)
TAIL=11
DOT=0
DUAL=-4
LOW=Q(1,3)
HIGH=Q(2,5)
GRID=10**10


def ceil(x):
    return Q(-(-x*GRID//1),GRID)


def floor(x):
    return Q(x*GRID//1,GRID)


class Piece(NamedTuple):
    label:tuple
    mask:int
    lo:Q
    hi:Q
    forced:tuple


class Group(NamedTuple):
    parts:tuple
    g:Q
    G:Q
    r:int
    marks:int
    near:bool
    touched:tuple
    outside:Q


@lru_cache(None)
def inverse(T,i,j):
    if T==K7:
        a,b=tiny.cosine(7)
        x,y=(a,b) if i!=j else (O,O)
        return x/(1-a*a),y/(1-b*b)
    return tiny.bounds(alg.dual(sh.graph(T,5))[i][j])


def perms(T):
    if T==K7:
        return ((0,1),(1,0))
    return tiny.placements(T)


@lru_cache(None)
def vectors(letter):
    T,i,m=letter
    d,D=inverse(T,i,i)
    if m==DUAL:
        # A2 with a simple and a double contact. Node 0 takes label 4.
        assert T==("A",2) and i==0
        heads=((0,*tiny.cosine(4)),(1,HALF,HALF))
        r,s=root(2),root(2,True)
        cost=O+r/3,O+s/3
    elif m in (DOT,TAIL):
        heads=((i,O,O),)
        cost=d if m==DOT else d*Q(11,12),D*(Q(5,3) if m==DOT else O)
    else:
        a,b=tiny.cosine(m)
        heads=((i,a,b),)
        x,y,_=tiny.height(T,i,m) if T!=K7 else (d*a*a,D*b*b,None)
        cost=x,y
    terms=[]
    for j in range(T[1]):
        x=sum((a*inverse(T,k,j)[0] for k,a,b in heads),Z)
        y=sum((b*inverse(T,k,j)[1] for k,a,b in heads),Z)
        c,C=inverse(T,j,j)
        terms.append((x,y,c,C))
    return cost,heads,tuple(terms)


@lru_cache(None)
def letters(n,T0):
    out=[]
    for T in (*am.data.finite_types(),K7):
        if T[1]>n:
            continue
        for i in range(T[1]):
            if min(p[i] for p in perms(T))!=i:
                continue
            for m in ((3,) if T==K7 else (*range(3,TAIL+1),DOT)):
                L=T,i,m
                if vectors(L)[0][0]*(1-T0)<1:
                    out.append(L)
    if T0>LOW:
        out.append((("A",2),0,DUAL))
    return tuple(sorted(out,key=lambda L:vectors(L)[0][0]))


def singular(L):
    return af.singular(tuple((T,5,0,((i,m),)) for T,i,m in L if T!=K7 and 3<=m<=6))


def choices(n,T0):
    """A cheap edge has a largest contacted component with b*(T0)>g."""
    data=letters(n,T0)
    def recurse(left,start,L,x,y):
        if L and 1<y:
            high=max(vectors(t)[0][1] for t in L)
            if x-1>=T0*high:
                return
            if not singular(L):
                yield L
        if left<=0 or len(L)>=3:
            return
        for j in range(start,len(data)):
            r,i,m=data[j]
            a,b=vectors(data[j])[0]
            if (x+a)*(1-T0)>=1:
                break
            if r[1]>left:
                continue
            if L and (m==DUAL or L[0][-1]==DUAL):
                continue
            if m in (DOT,TAIL) and any(t[-1] in (DOT,TAIL) for t in L):
                continue
            yield from recurse(left-r[1],j,L+(data[j],),x+a,y+b)
    return recurse(n,0,(),Z,Z)


def intervals(L,T0,pieces):
    h=next((i for i,x in enumerate(L) if x[-1] in (TAIL,DOT)),None)
    if h is None:
        yield (None,Z,Z)
        return
    # b is the continuous cost of the largest branch. A second one would
    # already exceed the total cost. Clip it before interval rounding.
    rem=[vectors(t)[0] for i,t in enumerate(L) if i!=h]
    c=sum((x for x,y in rem),Z)
    C=sum((y for x,y in rem),Z)
    a,b=vectors(L[h])[0]
    lo=max(a,1-C)
    hi=min(b,(1-c)/(1-T0))
    if lo>=hi:
        return
    pts={lo+(hi-lo)*j/pieces for j in range(pieces+1)}
    # Split where g, or the shortest speed, meets the close threshold.
    for x in (Q(5,4)-c,4*(1-c)/3):
        if lo<x<hi:
            pts.add(x)
    vals=sorted(pts)
    for a,b in zip(vals,vals[1:]):
        yield h,a,b


def profile(group,window,T0):
    k,a,b=window
    x,y=Z,Z
    data=[]
    P=Q(1,4)
    for j,L in enumerate(group):
        (u,v),heads,terms=vectors(L)
        m,M=O,O
        if j==k:
            u,v=a,b
            c,C=terms[L[1]][2:]
            m,M=root(u/C),root(v/c,True)
        data.append((L,m,M,u,v,terms))
        x+=u
        y+=v
    g=max(Z,x-1)
    G=y-1
    high=max(row[4] for row in data)
    sure=max(row[3] for row in data)
    if G<=0 or g>=T0*high:
        return None
    near=G<=Q(1,4) or G<=sure/4
    marks=used=0
    parts=[]
    exterior=[]
    for L,m,M,u,v,terms in data:
        mask=0
        speeds=[]
        T=L[0]
        used+=T[1]
        for j,(d,D,c,C) in enumerate(terms):
            w=m*m*d*d/C
            W=M*M*D*D/c
            if j==L[1] and L[-1]!=DUAL:
                w,W=u,v
            if c<4:
                P=min(P,m*m*d*d/(4-c))
            if w==W==g==G:
                return None
            # If w>=g and equality alone would give a parabolic set,
            # the mark is compulsory. Ambiguities are never discarded.
            if w>=G or (near and any(q==j for q,*_ in vectors(L)[1])):
                mask|=1<<j
                marks+=1
                speeds.append((min(O,floor(g/W)),True))
            elif W>g:
                speeds.append((min(O,floor(g/W)),False))
            else:
                exterior.append(min(O,floor(w/G)))
        parts.append(Piece(L,mask,m,M,tuple(speeds)))
    if marks>4:
        return None
    return Group(tuple(parts),g,G,used,max(1,marks),near,tuple(exterior),floor(P/(P+G)))

def build(n,T0,pieces):
    assert n in (9,10) and T0 in (LOW,HIGH)
    out=[]
    count=0
    for L in choices(n,T0):
        count+=1
        for w in intervals(L,T0,pieces):
            h=profile(L,w,T0)
            if h is not None:
                out.append(h)
    return tuple(out),count


@lru_cache(250000)
def moves(left,right):
    T=left.label[0]
    if T!=right.label[0]:
        return ()
    cols=vectors(left.label)[1]
    rows=vectors(right.label)[1]
    L=set()
    for s in perms(T):
        if any((left.mask>>s[k])&(right.mask>>k)&1 for k in range(T[1])):
            continue
        u=v=Z
        for x,a,b in cols:
            for y,c,d in rows:
                r,t=inverse(T,x,s[y])
                u+=a*c*r
                v+=b*d*t
        L.add((left.lo*right.lo*u,left.hi*right.hi*v))
    return tuple(sorted(L))


def compatibility(n,A,B,T0):
    """Bits 1 and 2 admit normal products 0 and -1/2 respectively."""
    if A.near and B.near or A.marks+B.marks>n:
        return 0
    g,G=A.g*B.g,A.G*B.G
    dp={(0,A.r+B.r,Z,Z)}
    for a in A.parts:
        nxt=set(dp)
        for j,b in enumerate(B.parts):
            if a.label[0]!=b.label[0]:
                continue
            for m,M in moves(a,b):
                for mask,r,u,v in dp:
                    if mask>>j&1 or (u+m)**2>G:
                        continue
                    nxt.add((mask|1<<j,r-a.label[0][1],u+m,v+M))
        dp=nxt
    flags=0
    for mask,r,u,v in dp:
        if r>n:
            continue
        if mask and u*u<=G and v*v>=g:
            flags|=1
        if T0>LOW and (u+HALF)**2<=G and (v+HALF)**2>=g:
            flags|=2
    return flags


def graph(n,items,T0):
    count=Counter()
    can=[]
    bond=[]
    known=[]
    for j,A in enumerate(items):
        neighbors=required=0
        for i in range(j+1):
            v=compatibility(n,items[i],A,T0)
            if not v:
                continue
            neighbors|=1<<i
            if v==2:
                required|=1<<i
            count[v]+=1
            if i==j:
                count['repeat']+=1
            if len(known)<6:
                known.append((i,j,v))
        can.append(neighbors)
        bond.append(required)
    return can,bond,dict(pairs=sum(count[i] for i in (1,2,3)),zero=count[1],linked=count[2],
                         either=count[3],diagonal=count['repeat'],first=known)


@lru_cache(None)
def lower(f,u):
    if f=="count":
        return 0
    assert 0<=u<=1
    if f=="speed":
        return floor(u)*GRID//1
    if f=="turn":
        return floor(root(u))*GRID//1
    if f=="half":
        k=root(1-u,True)
        return floor((1-k)/(1+k))*GRID//1
    raise ValueError(f)


def quote(n,t,A,f,x):
    """Pay a signed amount on marks up to squared threshold x, plus guaranteed excess."""
    if f=="count":
        return 1,0
    y=lower(f,t)+1
    fee=0
    gain=0
    def extra(r):
        return max(0,lower(f,r)-lower(f,x)-1)
    for part in A.parts:
        for r,m in part.forced:
            a=y-lower(f,min(x,r))
            fee+=a if m else max(0,a)
            gain+=extra(r) if m else 0
    for u in A.touched:
        gain+=extra(u)
    gain+=(n-A.r)*extra(A.outside)
    return fee,gain


def best(n,t,items,can,bond,f,x):
    """Weighted clique recurrence with repetitions and no forced affine triangle."""
    price=[quote(n,t,A,f,x) for A in items]
    dp={}
    full=0
    for i,(a,b) in enumerate(price):
        if a>0:
            full|=1<<i
    def rec(r,K,U):
        if r==0 or not K:
            return 0,()
        key=r,K,U
        if key in dp:
            return dp[key]
        M=0
        where=()
        while K:
            i=K.bit_length()-1
            b=1<<i
            a,s=price[i]
            r1=r-items[i].marks
            if r1>=0:
                J=can[i]&K
                for j in U:
                    # j lists the smaller vertices forced to meet its origin by a simple bond.
                    if j&b:
                        J&=~(bond[i]&j)
                C=tuple(sorted({w&J for w in U+(bond[i],) if w&J}))
                v,seq=rec(r1,J,C)
                if a+v>M:
                    M=a+v
                    where=(i,)+seq
            K^=b
        dp[key]=M,where
        return M,where
    # Each realized collection pays at least the largest individual gain.
    # Fix an upper threshold for this largest gain before optimizing the fee.
    by=defaultdict(int)
    for i,(a,b) in enumerate(price):
        if a>0:
            by[b]|=1<<i
    largest=0
    choice=()
    K=0
    for m,B in sorted(by.items()):
        K|=B
        v,seq=rec(n,K,())
        if v-m>largest:
            choice=seq
            largest=v-m
    total=None if f=="count" else Q(n*lower(f,t)-largest,GRID)
    return dict(f=f,clip=x,lower=total,max_cost=largest,example=choice,terms=len(dp),priced=full.bit_count())


def run(n,t,pieces):
    assert t in (LOW,HIGH)
    items,m=build(n,t,pieces)
    can,bond,summary=graph(n,items,t)
    print("Cost supports",n,t,m,len(items),summary,flush=True)
    exams=[best(n,t,items,can,bond,"count",t)]
    for f in ("turn","speed","half"):
        tests=[best(n,t,items,can,bond,f,x) for x in (t,Q(2,5),Q(9,20),HALF,O) if x>=t]
        tests.sort(key=lambda p:p["lower"],reverse=True)
        print(n,t,f,round(float(tests[0]['lower']),7),"loss",tests[0]['max_cost'],
              "at",tests[0]["example"],flush=True)
        exams.extend(tests)
    print("Max groups",exams[0]["max_cost"],flush=True)
    return dict(n=n,threshold=t,pieces=pieces,stops=m,profiles=len(items),graph=summary,tests=exams,
                records=[dict(group=A,neighbors=can[i],required=bond[i]) for i,A in enumerate(items)])


def control(fixture):
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    report=[]
    for t in (LOW,HIGH):
        count=Counter()
        peak=0
        for p,I in enumerate(V):
            groups=defaultdict(set)
            for i in I:
                J=set(I)-{i}
                q,=(q for q,K in enumerate(V) if J<set(K) and q!=p)
                h,=set(V[q])-J
                a=dot(P[p],P[q])
                U=1-d[p]*d[q]/(a*a)
                if (U-t).sign()<0:
                    groups[h].add(i)
                    count["cheap"]+=1
            peak=max(peak,len(groups))
            count["groups"]+=len(groups)
            for h in groups:
                A=dot(P[p],walls[h])
                g=A*A/(2*d[p])
                assert (g-t/(1-t)).sign()<0
            for h,w in combinations(groups,2):
                assert G[h][w]==0 or t>LOW and G[h][w]==-1
                count["pairs"]+=1
        report.append(dict(threshold=t,counts=dict(count),maximum=peak))
    return report
