"""Contact costs for tanh^2 below one half. Work one connected occurrence at a time."""
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product,combinations
from math import factorial
from . import compact_angular_order as order
from .compact_distances import O,Z,HALF,root
from .compact_angular_low import tiny,af,sh,am,perms,Group,GRID,TAIL,DOT,floor,ceil,K7
from .compact_angular_separation import Slot
DESCRIPTION="research/global_formulation/compact_angular_half.md"
K8=("I8",2)
AUX=(K7,K8)
D=10**10
SCALE=10**8


def transformations(T):
    return ((0,1),(1,0)) if T in AUX else perms(T)


def graph(T):
    if T in AUX:
        k=7 if T==K7 else 8
        return ((1,k),(k,1))
    return sh.graph(T,5)


@lru_cache(None)
def entry(T,i,j):
    if T in AUX:
        a,b=tiny.cosine(7 if T==K7 else 8)
        x,y=(a,b) if i!=j else (O,O)
        return x/(1-a*a),y/(1-b*b)
    return tiny.bounds(sh.alg.dual(sh.graph(T,5))[i][j])


@lru_cache(None)
def support(tag):
    T,marks=tag
    if len(marks)==1:
        (i,m),=marks
        a,b=entry(T,i,i)
        if m==TAIL:
            return (a*Q(11,12),b),((i,O,O),)
        if m==DOT:
            return (a,min(Q(2),2*b)),((i,O,O),)
        h,H=tiny.cosine(m)
        if m in (3,4,6):
            s={3:Q(1,4),4:HALF,6:Q(3,4)}[m]
            return (a*s,b*s),((i,h,H),)
        return (a*h*h,b*H*H),((i,h,H),)
    assert len(marks)==2
    heads=tuple((i,*tiny.cosine(m)) for i,m in marks)
    (i,a,b),(j,c,d)=heads
    t=entry(T,i,i)
    h=entry(T,i,j)
    v=entry(T,j,j)
    return (a*a*t[0]+2*a*c*h[0]+c*c*v[0],b*b*t[1]+2*b*d*h[1]+d*d*v[1]),heads


def varying(tag):
    return len(tag[1])==1 and tag[1][0][1] in (TAIL,DOT)


@lru_cache(None)
def atoms(n):
    L=[]
    P=[]
    for T in (*sh.ex.components(n),*AUX):
        d=T[1]
        for i in range(d):
            if any(s[i]<i for s in transformations(T)):
                continue
            for m in ((3,) if T in AUX else (*range(3,TAIL+1),DOT)):
                tag=T,((i,m),)
                if support(tag)[0][0]<2:
                    L.append(tag)
        if T in AUX:
            continue
        for i,j in combinations(range(d),2):
            for a,b in product(range(3,7),repeat=2):
                marks=((i,a),(j,b))
                if any(tuple(sorted((s[k],m) for k,m in marks))<marks for s in transformations(T)):
                    continue
                tag=T,marks
                if support(tag)[0][0]<Q(7,4):
                    P.append(tag)
    return tuple(sorted(L,key=lambda k:support(k)[0][0])),tuple(P)


def affine(group):
    return af.singular(tuple((T,5,0,tuple((i,m) for i,m in ties if 3<=m<=6))
                                  for T,ties in group if T not in AUX and any(3<=m<=6 for i,m in ties)))


def groups(n):
    singles,pairs=atoms(n)
    for tag in pairs:
        if not affine((tag,)):
            yield (tag,)
    def extend(start,R,A,l,h,e,top):
        if A and l-1>=top/2:
            return
        if A and h>1 and not affine(A):
            yield A
        if R==0 or len(A)>=3:
            return
        for j in range(start,len(singles)):
            tag=singles[j]
            a,b=support(tag)[0]
            if l+a>=2:
                break
            if R<tag[0][1] or e and varying(tag):
                continue
            yield from extend(j,R-tag[0][1],A+(tag,),l+a,h+b,e or varying(tag),max(b,top))
    yield from extend(0,n,(),Z,Z,False,Z)


def bins(group,pieces):
    m=next((j for j,t in enumerate(group) if varying(t)),None)
    if m is None:
        yield tuple(support(t)[0] for t in group)
        return
    c=sum((support(t)[0][0] for j,t in enumerate(group) if j!=m),Z)
    C=sum((support(t)[0][1] for j,t in enumerate(group) if j!=m),Z)
    a,b=support(group[m])[0]
    a,b=max(a,1-C),min(b,2*(1-c))
    if a>=b:
        return
    cut={a+(b-a)*i/pieces for i in range(pieces+1)}
    for x in (Q(1,4),Q(1,3),Q(2,5),HALF,Q(2,3),Q(3,4)):
        for y in (1+x-c,(1-c)/(1-x)):
            if a<y<b:
                cut.add(y)
    cut=sorted(cut)
    for i in range(1,len(cut)):
        yield tuple((cut[i-1],cut[i]) if j==m else support(t)[0] for j,t in enumerate(group))


@lru_cache(None)
def scalar(tag,u,v):
    T,marks=tag
    heads=support(tag)[1]
    m=M=O
    if varying(tag):
        i=marks[0][0]
        d,D=entry(T,i,i)
        m,M=root(u/D),root(v/d,True)
    cells=[]
    P=Q(1,4)
    for h in range(T[1]):
        a,b=entry(T,h,h)
        l=m*sum((x*entry(T,i,h)[0] for i,x,y in heads),Z)
        t=M*sum((y*entry(T,i,h)[1] for i,x,y in heads),Z)
        if a<4:
            P=min(P,l*l/(4-a))
        if len(marks)==1:
            i=marks[0][0]
            p,q=entry(T,i,h)
            d,D=entry(T,i,i)
            dl,dh=(O,O) if h==i else (p*p/(D*b),min(O,q*q/(d*a)))
        else:
            dl,dh=l*l/(b*v),min(O,t*t/(a*u))
        assert 0<dl<=dh<=1
        cells.append((dl,dh))
    return m,M,tuple(cells),P


def profile(n,group,ranges):
    g=max(Z,sum((a for a,b in ranges),Z)-1)
    G=min(O,sum((b for a,b in ranges),Z)-1)
    if G<=0 or g>=G and g>=1:
        return
    assert g<=G
    ext=[]
    marks=0
    parts=[]
    near=G<=Q(1,4)
    cheap=False
    used=0
    P=Q(1,4)
    for j,tag in enumerate(group):
        T,contacts=tag
        used+=T[1]
        u,v=ranges[j]
        c=sum((a for k,(a,b) in enumerate(ranges) if k!=j),Z)
        C=sum((b for k,(a,b) in enumerate(ranges) if k!=j),Z)
        m,M,table,y=scalar(tag,u,v)
        P=min(P,y)
        mask=maybe=0
        speeds=[]
        for h,(a,b) in enumerate(table):
            lo=c+(1-b)*u
            hi=C+(1-a)*v
            if hi==lo==1:
                return
            if lo>=1:
                bound=a*u/G
                if C<1:
                    bound=max(bound,a/(1-(1-C)/v))
                if bound>=1:
                    return
                ext.append(floor(bound))
                continue
            ylo=max(Z,(1-(1-c)/u)/b)
            yhi=(1-(1-C)/v)/a if C<1 else O
            if ylo>=1:
                return
            fixed=hi<=1
            if near and any(k==h for k,s in contacts):
                fixed=True
            maybe|=1<<h
            if fixed:
                mask|=1<<h
                marks+=1
                near|=yhi<=Q(1,4)
            speeds.append((floor(ylo),fixed))
            cheap|=ylo<HALF
        parts.append(Slot((T,contacts),mask,m,M,tuple(speeds),maybe))
    if not cheap or marks>4 or used>n:
        return
    if near:
        for a in parts:
            if any(not a.possible>>i&1 for i,m in a.label[1]):
                return
    return Group(tuple(parts),g,G,used,max(1,marks),near,tuple(ext),floor(P/(P+G)))


@lru_cache(None)
def build(n,pieces):
    assert n in (8,9,10) and 1<=pieces<=16
    out=[]
    stops=0
    for group in groups(n):
        stops+=1
        for box in bins(group,pieces):
            A=profile(n,group,box)
            if A is not None:
                out.append(A)
    return tuple(out),stops


@lru_cache(None)
def moves(left,right):
    T=left.label[0]
    if T!=right.label[0]:
        return ()
    A=support(left.label)[1]
    B=support(right.label)[1]
    data=set()
    for s in transformations(T):
        def permute(m):
            return sum(1<<s[k] for k in range(len(s)) if m>>k&1)
        if left.mask&permute(right.mask):
            continue
        v=w=Z
        for i,x,y in A:
            for j,u,t in B:
                a,b=entry(T,i,s[j])
                v+=a*x*u
                w+=b*y*t
        clear=True
        if len(A)==len(B)==1:
            path=sh.paths(graph(T),A[0][0],s[B[0][0]])
            mask=left.possible|permute(right.possible)
            clear=all(mask>>i&1 for i in path)
        data.add((int(SCALE*left.lo*right.lo*v),-int((-SCALE*left.hi*right.hi*w)//1),clear))
    return tuple(sorted(data))


@lru_cache(None)
def labels():
    choices=[]
    for m in range(3,TAIL):
        x,y=tiny.cosine(m)
        choices.append((int(SCALE*x),-int((-SCALE*y)//1),m))
    choices.append((int(SCALE*root(Q(11,12))),SCALE,TAIL))
    return tuple(choices)


def tests(A):
    return (int(SCALE*root(A.g)),-int((-SCALE*root(A.G,True))//1))


def compatible(n,A,B,X,Y):
    if A.near and B.near or A.marks+B.marks>n:
        return 0
    l=X[0]*Y[0]//SCALE
    h=-((-X[1]*Y[1])//SCALE)
    dp={(0,A.r+B.r,0,0,False)}
    for a in A.parts:
        nxt=set(dp)
        for j,b in enumerate(B.parts):
            if a.label[0]!=b.label[0]:
                continue
            for m,M,chain in moves(a,b):
                for mask,r,u,v,ok in dp:
                    if mask>>j&1 or u+m>h:
                        continue
                    nxt.add((mask|1<<j,r-a.label[0][1],u+m,v+M,chain or mask!=0))
        dp=nxt
    flags=0
    for mask,r,u,v,chain in dp:
        if r>n:
            continue
        if mask and chain and u<=h and v>=l:
            flags|=1<<2
        for x,y,m in labels():
            if x+u>h:
                break
            if y+v>=l:
                flags|=1<<m
    return flags


@lru_cache(None)
def edges(n,pieces):
    items=build(n,pieces)[0]
    roots=[tests(a) for a in items]
    can=[]
    simple=[]
    nonzero=[]
    hist=Counter()
    for j,A in enumerate(items):
        mask=block=need=0
        for i in range(j+1):
            bits=compatible(n,A,items[i],roots[j],roots[i])
            if not bits:
                continue
            mask|=1<<i
            hist[bits]+=1
            if bits==8:
                block|=1<<i
            if not bits&4:
                need|=1<<i
        can.append(mask)
        simple.append(block)
        nonzero.append(need)
    print("Short groups",n,len(items),"pairs",sum(hist.values()),"self",sum(row>>i&1 for i,row in enumerate(can)),flush=True)
    return tuple(can),tuple(simple),tuple(nonzero),dict(hist)


def lists(n,items,can,simple):
    """Bit masks discard exactly the forbidden pair and all-simple triple."""
    def use(S,room,available):
        yield S
        while available:
            i=available.bit_length()-1
            bit=1<<i
            if items[i].marks<=room:
                W=available&can[i]
                for j in S:
                    if (simple[j]>>i)&1:
                        W&=~(simple[j]&simple[i])
                yield from use(S+(i,),room-items[i].marks,W)
            available-=bit
    return use((),n,(1<<len(items))-1)


@lru_cache(None)
def charge(x):
    v=[]
    for name in ("turn","speed","half"):
        a=order.lower(name,x)
        assert order.sign(name,x,a)<=0
        v.append(a)
    return tuple(v)


def oracle(n,pieces):
    items,stops=build(n,pieces)
    can,block,bond,hist=edges(n,pieces)
    fixed=(Q(1,4),Q(1,3),Q(2,5),Q(4,9),HALF)
    prices=[(10**20,()) for _ in range(3)]
    maxbelow=[0]*len(fixed)
    indices=Counter()
    distinct=Counter()
    for S in lists(n,items,can,block):
        indices[len(S)]+=1
        E=order.envelope(n,HALF,items,bond,S)
        assert len(E)==n and sum(x<HALF for x in E)<=n
        distinct[sum(x<HALF for x in E)]+=1
        for k,t in enumerate(fixed):
            maxbelow[k]=max(maxbelow[k],sum(x<t for x in E))
        for i,t in enumerate(zip(*(charge(x) for x in E),strict=True)):
            val=sum(t)
            if val<prices[i][0]:
                prices[i]=(val,S)
    results={}
    for name,(a,S) in zip(("turn","speed","half"),prices,strict=True):
        E=order.envelope(n,HALF,items,bond,S)
        results[name]=dict(price=Q(a,GRID),records=S,ordered=E)
    print("Coverage",n,"lists",dict(indices),"short",maxbelow,"fees",[float(Q(a,GRID)) for a,S in prices],flush=True)
    return dict(n=n,pieces=pieces,templates=stops,records=len(items),visits=dict(indices),
                below_half=dict(distinct),bounds=dict(zip(map(str,fixed),maxbelow,strict=True)),
                pairs=hist,prices=results)


def control(fixture,pieces,report):
    """Compare all measured short groups, their pair products and sorted lists."""
    from functools import cmp_to_key
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    def label(t):
        if t==1:
            return 3
        if t*t==2:
            return 4
        if (t-2).sign()>0:
            return 0
        assert t*t==1+t and (t-1).sign()>0
        return 5
    items=build(8,pieces)[0]
    can,block,bond,hist=edges(8,pieces)
    def fits(part,obs):
        T,base=part.label
        if T!=obs[0]:
            return False
        nodes,inside=obs[1:]
        if len(nodes)!=len(base):
            return False
        for s in transformations(T):
            if not all(s[i] in nodes and nodes[s[i]][0]==m for i,m in base):
                continue
            if len(base)==1 and base[0][1]==DOT:
                u=nodes[s[base[0][0]]][1]
                if (u-part.lo).sign()<0 or (part.hi-u).sign()<0:
                    continue
            ok=True
            j=0
            for i in range(T[1]):
                if part.possible>>i&1:
                    v,f=part.forced[j]
                    j+=1
                    if s[i] in inside:
                        if (inside[s[i]]-v).sign()<0:
                            ok=False
                    elif f:
                        ok=False
                elif s[i] in inside:
                    ok=False
            if ok:
                return True
        return False
    def valid(parts,target):
        if not parts:
            return not target
        return any(fits(parts[0],x) and valid(parts[1:],target[:j]+target[j+1:])
                   for j,x in enumerate(target))
    summary=Counter()
    visits=Counter()
    for p,I in enumerate(V):
        groups=defaultdict(dict)
        U={}
        for i in I:
            J=set(I)-{i}
            q,=(r for r,K in enumerate(V) if J<set(K) and r!=p)
            h,=set(V[q])-J
            a=dot(P[p],P[q])
            U[i]=1-d[p]*d[q]/(a*a)
            groups[h][i]=U[i]
        codes={}
        for h,marks in groups.items():
            if all((x-HALF).sign()>=0 for x in marks.values()):
                continue
            target=[]
            for T,L in am.match_components(I,G,sh.ex.components(8)):
                nodes={j:(label(-G[h][i]),-G[h][i]/2) for j,i in enumerate(L) if G[h][i].sign()}
                inside={j:marks[i] for j,i in enumerate(L) if i in marks}
                if nodes:
                    target.append((T,nodes,inside))
                else:
                    assert not inside
            g=dot(P[p],walls[h])*dot(P[p],walls[h])/(2*d[p])
            choices=[j for j,A in enumerate(items) if len(A.parts)==len(target)
                     and (g-A.g).sign()>=0 and (g-A.G).sign()<=0 and valid(A.parts,target)]
            assert choices,(p,h,target)
            codes[h]=min(choices)
            summary["groups"]+=1
            summary["marks"]+=len(marks)
        for h,k in combinations(codes,2):
            A,B=(items[codes[t]] for t in (h,k))
            bits=compatible(8,A,B,tests(A),tests(B))
            m=2 if G[h][k]==0 else label(-G[h][k])
            assert m and bits>>m&1
            summary["links"]+=1
        S=tuple(sorted(codes.values(),reverse=True))
        visits[S]+=1
        E=order.envelope(8,HALF,items,bond,S)
        values=sorted(U.values(),key=cmp_to_key(lambda a,b:(a-b).sign()))
        assert all((a-b).sign()>=0 for a,b in zip(values,E,strict=True))
        summary["directions"]+=len(E)
        for name,L in report["prices"].items():
            assert sum(order.lower(name,x) for x in E)>=L["price"]*GRID
    remaining=set(visits)
    for S in lists(8,items,can,block):
        remaining.discard(S)
        if not remaining:
            break
    assert not remaining and summary["directions"]==328
    print("Measured short groups",dict(summary),flush=True)
    return dict(summary=dict(summary),patterns=sorted(visits.items()))


def constants():
    # The cosine Taylor remainder is positive at the third odd partial sum.
    pi=tiny.trig.PI1
    x=pi/11
    a=1-x*x/2+x**4/24-x**6/720
    assert a>0 and a*a>Q(11,12)
    assert tiny.cosine(9)[0]**2>Q(7,8)
    assert 2*tiny.cosine(7)[0]>Q(7,4)
    assert root(2)+Q(1,4)>Q(3,2)
    return dict(cosine11=a,cosine9=tiny.cosine(9)[0],cosine7=tiny.cosine(7)[0])
