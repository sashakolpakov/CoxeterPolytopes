"""A single component test for the compact descent after the exclusion of labels above 3."""
from fractions import Fraction as Q
from . import compact_angular_tail as t
from .compact_distances import O,Z
DESCRIPTION='research/global_formulation/compact_angular_profile.md'


def minimum(k,h,values,bound,hit):
    """Remaining rank k, optional count h, maximum bound, must attain bound if hit."""
    if k==0:
        return Z if h in (None,0) and not hit else None
    price={}
    for T,w in values.items():
        d=T[1]
        if d not in price or w<price[d]:
            price[d]=w
    start=Z
    if hit:
        if k<bound or bound not in price or h==0:
            return None
        start=price[bound]
        k-=bound
        h=None if h is None else h-1
    if h is None:
        a={0:start}
        for i in range(1,k+1):
            terms=[w+a[i-d] for d,w in price.items() if i-d in a]
            if terms:
                a[i]=min(terms)
        return a.get(k)
    a={0:start}
    for _ in range(h):
        nxt={}
        for d,w in price.items():
            for j,z in a.items():
                if j+d<=k and (j+d not in nxt or z+w<nxt[j+d]):
                    nxt[j+d]=z+w
        a=nxt
    return a.get(k)


def options(n,T,h=None,second=None):
    r=T[1]
    k=n-r
    limit=min(k,r) if second is None else second
    hit=second is not None
    other={U:Z for d in range(1,limit+1) for U in t.types(n,d)}
    assert minimum(k,h,other,limit,hit)==0
    if h==0 or k==0:
        return ()
    count=None if h is None else h-1
    return tuple(U for U in other if minimum(k-U[1],count,other,limit,hit and U[1]!=limit)==0)


def verify(n,T,h,second,m,y,levels):
    r=T[1]
    k=n-r
    limit=min(r,k) if second is None else second
    assert type(m) is int and 1<=m<=t.DEN and 0<y<.5
    assert all(type(z) is int and 1<=z<=t.DEN for z in levels.values())
    A=t.internal(T,m)[0]
    b=[Z]*r
    c=Z
    if k:
        for i,x in enumerate(t.angle.sample(T,m,t.DEN)):
            f,u,v=t.right(x,y)
            A+=k*f
            b[i]=k*u
            c+=v
    f,p,q=t.right(y,y)
    assert p==q
    values={U:t.internal(U,j)[0]+f*U[1]*(k-U[1])/2 for U,j in levels.items()}
    floor=A+minimum(k,h,values,limit,second is not None)
    if not t.test(T,m,b,floor):
        return None
    for U,j in levels.items():
        d=U[1]
        other=minimum(k-d,h-1 if h is not None else None,values,limit,
                      second is not None and d!=limit)
        if not t.test(U,j,[c+(k-d)*p]*d,A+values[U]+other):
            return None
    return dict(leader=T,others=h,second=second,floor=floor,m=m,y=str(y),
                levels={V[0]+str(V[1]):j for V,j in levels.items()})


def choices(n,T,h,second,types):
    r=T[1]
    k=n-r
    if not k:
        yield t.DEN,.1,{}
        return
    powers=(1.5,1.,2.,.75,2.5,3.)
    for power in powers:
        parts=[r]
        if h is None:
            parts+=[1]*k
        elif second is None:
            parts+=[k/h]*h
        else:
            parts.append(second)
            if h>1:
                parts+=[(k-second)/(h-1)]*(h-1)
        denom=sum(z**power for z in parts)
        m=min(t.DEN-1,t.level(r**power/denom))
        S={U:t.level(U[1]**power/denom) for U in types}
        rates=(1.,.75,1.25,.5,1.5,.33) if h else (1.,.5,1.5)
        for rate in rates:
            y=max(.001,min(.48,round(rate*(1-m/t.DEN)/(h or k),4)))
            yield m,y,S


def trial(n,T,h=None,second=None):
    types=options(n,T,h,second)
    for m,y,levels in choices(n,T,h,second,types):
        a=verify(n,T,h,second,m,y,levels)
        if a is not None:
            return a
    return None


def run(n):
    tests=[]
    missing=[]
    count=0
    for r in range(1,n+1):
        k=n-r
        for T in t.types(n,r):
            assert T[0] in ("A","D","E") and T[1]==r
            count+=1
            rec=trial(n,T)
            if rec:
                tests.append(rec)
                continue
            if k==0:
                missing.append((T,0,None))
                continue
            for h in range(1,k+1):
                if h*r<k:
                    continue
                rec=trial(n,T,h)
                if rec:
                    tests.append(rec)
                    continue
                for d in range(1,r+1):
                    if not h-1<=k-d<=d*(h-1):
                        continue
                    rec=trial(n,T,h,d)
                    if rec:
                        tests.append(rec)
                    else:
                        missing.append((T,h,d))
    print("Rank test",n,count,"leaders",len(tests),"verified",missing,"open",flush=True)
    return dict(n=n,leaders=count,proof=tests,open=missing)
