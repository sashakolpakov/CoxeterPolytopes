"""Exact product test on a shared tree when the mixed product has one summand."""
from fractions import Fraction as Q
from functools import lru_cache
from typing import NamedTuple
from collections import Counter
from . import compact_angular_low as low
from .compact_angular_low import O,Z,HALF,root,Group,inverse,sh,LOW,HIGH,TAIL,DOT,DUAL,K7

DESCRIPTION="research/global_formulation/compact_angular_separation.md"


class Slot(NamedTuple):
    label:tuple
    mask:int
    lo:Q
    hi:Q
    forced:tuple
    possible:int


def tighten(L,window,T0):
    base=low.profile(L,window,T0)
    if not base:
        return
    k,x,y=window
    intervals=[(x,y) if k==j else low.vectors(a)[0] for j,a in enumerate(L)]
    pieces=[]
    ext=[]
    marks=0
    near=base.G<=Q(1,4)
    cheap=False
    for j,a in enumerate(base.parts):
        tag=a.label
        T,i,m=tag
        u,v=intervals[j]
        c=sum((r for h,(r,s) in enumerate(intervals) if h!=j),Z)
        C=sum((s for h,(r,s) in enumerate(intervals) if h!=j),Z)
        table=low.vectors(tag)[2]
        mask=maybe=0
        speeds=[]
        for h,(p,P,q,H) in enumerate(table):
            if m==DUAL:
                # The two drops of a simple/double cycle differ by exactly 1/4.
                r=u-(Q(1,4) if i==h else HALF)
                R=v-(Q(1,4) if i==h else HALF)
                a0=r/v
                a1=min(O,R/u)
                fixed=r>=base.G
                possible=R>base.g
                lo=base.g/R
                hi=base.G/r
                outside=r/base.G
            else:
                b,B=inverse(T,i,h)
                d,D=inverse(T,i,i)
                a0,a1=(O,O) if i==h else (b*b/(H*D),min(O,B*B/(q*d)))
                assert 0<a0<=a1<=1
                f=C+(1-a0)*v
                F=c+(1-a1)*u
                if f==F==1:
                    return
                fixed=f<=1
                possible=F<1
                lo=max(Z,(1-(1-c)/u)/a1) if c<1 else O
                hi=(1-(1-C)/v)/a0 if C<1 else O
                outside=max(a0*u/base.G,1/hi if C<1 else Z)
            fixed|=bool(a.mask>>h&1)
            if fixed and not possible:
                return
            if possible:
                maybe|=1<<h
                if fixed:
                    mask|=1<<h
                    marks+=1
                    near|=hi<=Q(1,4)
                speeds.append((min(O,low.floor(lo)),fixed))
                cheap|=lo<T0
            else:
                ext.append(min(O,low.floor(outside)))
        pieces.append(Slot(tag,mask,a.lo,a.hi,tuple(speeds),maybe))
    if not cheap or marks>4:
        return
    if near:
        for a in pieces:
            if any(not a.possible>>i&1 for i,_,_ in low.vectors(a.label)[1]):
                return
    return Group(tuple(pieces),base.g,base.G,base.r,max(1,marks),near,tuple(ext),base.outside)


def build(n,t,pieces):
    out=[]
    count=0
    for L in low.choices(n,t):
        count+=1
        for w in low.intervals(L,t,pieces):
            g=tighten(L,w,t)
            if g is not None:
                out.append(g)
    return tuple(out),count


@lru_cache(300000)
def moves(left,right):
    T=left.label[0]
    if T!=right.label[0]:
        return ()
    P=low.vectors(left.label)[1]
    Q1=low.vectors(right.label)[1]
    E=sh.graph(T,5) if T!=K7 else ((1,7),(7,1))
    options=set()
    for s in low.perms(T):
        def swap(mask):
            return sum(1<<s[i] for i in range(T[1]) if mask>>i&1)
        if left.mask&swap(right.mask):
            continue
        u=v=Z
        for i,a,b in P:
            for j,c,d in Q1:
                z,w=inverse(T,i,s[j])
                u+=a*c*z
                v+=b*d*w
        chain=True
        if len(P)==len(Q1)==1:
            path=sh.paths(E,P[0][0],s[Q1[0][0]])
            available=left.possible|swap(right.possible)
            chain=all((available>>i)&1 for i in path)
        options.add((left.lo*right.lo*u,left.hi*right.hi*v,chain))
    return tuple(sorted(options))


def compatibility(n,A,B,T0):
    if A.near and B.near or A.marks+B.marks>n:
        return 0
    g,G=A.g*B.g,A.G*B.G
    dp={(0,A.r+B.r,Z,Z,False)}
    for a in A.parts:
        nxt=set(dp)
        for j,b in enumerate(B.parts):
            if a.label[0]!=b.label[0]:
                continue
            for m,M,chain in moves(a,b):
                for mask,r,u,v,ok in dp:
                    if mask>>j&1 or (u+m)**2>G:
                        continue
                    nxt.add((mask|1<<j,r-a.label[0][1],u+m,v+M,chain or mask!=0))
        dp=nxt
    flags=0
    for mask,r,u,v,chain in dp:
        if r>n:
            continue
        if mask and chain and u*u<=G and v*v>=g:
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


def run(n,t,pieces):
    assert t in (LOW,HIGH)
    items,m=build(n,t,pieces)
    can,bond,summary=graph(n,items,t)
    print("Cost supports",n,t,m,len(items),summary,flush=True)
    exams=[low.best(n,t,items,can,bond,"count",t)]
    for f in ("turn","speed","half"):
        tests=[low.best(n,t,items,can,bond,f,x) for x in (t,Q(2,5),Q(9,20),HALF,O) if x>=t]
        tests.sort(key=lambda p:p["lower"],reverse=True)
        print(n,t,f,round(float(tests[0]['lower']),7),"loss",tests[0]['max_cost'],
              "at",tests[0]["example"],flush=True)
        exams.extend(tests)
    print("Max groups",exams[0]["max_cost"],flush=True)
    return dict(n=n,threshold=t,pieces=pieces,stops=m,profiles=len(items),graph=summary,tests=exams,
                records=[dict(group=A,neighbors=can[i],required=bond[i]) for i,A in enumerate(items)])



def control(fixture):
    return low.control(fixture)
