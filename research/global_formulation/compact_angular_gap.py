"""Refine only the outstanding angular supports by the number of components."""
from . import compact_angular_tail as t, compact_angular_rank_bins as bins
from .compact_distances import O,Z,HALF
DESCRIPTION="research/global_formulation/compact_angular_gap.md"


def ranks(count,size,cost):
    dp={0:Z}
    for _ in range(count):
        nex={}
        for h,a in dp.items():
            for T,b in cost.items():
                r=h+T[1]
                if r>size:
                    continue
                if r not in nex or nex[r]>a+b:
                    nex[r]=a+b
        dp=nex
    assert size in dp
    return dp[size]


def fixed(n,c,T):
    r=T[1]
    k=n-r
    assert 2<=c<=k+1 and k<=r*(c-1)
    side=[U for d in range(1,min(k,r)+1) if c-2<=k-d<=r*(c-2) for U in t.types(n,d)]
    assert side
    for power in (1.5,1,2,.75,2.5,3):
        denom=r**power+(c-1)*(k/(c-1))**power
        m=min(t.DEN-1,t.level(r**power/denom))
        small={U:t.level(U[1]**power/denom) for U in side}
        for factor in (1,.75,1.25,.5,1.5,.33):
            y=max(.001,min(.48,round(factor*(1-m/t.DEN)/(c-1),4)))
            pairs=[t.right(x,y) for x in t.angle.sample(T,m,t.DEN)]
            fixed=t.internal(T,m)[0]+k*sum((a for a,b,d in pairs),Z)
            leader=[k*b for a,b,d in pairs]
            charge=sum((d for a,b,d in pairs),Z)
            a,b,q=t.right(y,y)
            assert b==q
            costs={V:t.internal(V,l)[0]+a*V[1]*(k-V[1])/2 for V,l in small.items()}
            floor=fixed+ranks(c-1,k,costs)
            if not t.test(T,m,leader,floor):
                continue
            for V,l in small.items():
                d=V[1]
                if not t.test(V,l,[charge+(k-d)*b]*d,fixed+costs[V]+ranks(c-2,k-d,costs)):
                    break
            else:
                return dict(rule="reserve",leader=T,m=m,y=str(y),floor=floor,
                            other={''.join(map(str,W)):h for W,h in small.items()})
    return None


def coupled(n,c,r):
    k=n-r
    side=[U for d in range(1,r+1) if d==r or c-2<=k-d<=r*(c-2) for U in t.types(n,d)]
    for power in (1.5,1,2,.75,2.5,3):
        denom=r**power+(c-1)*(k/(c-1))**power
        levels={U:t.level(U[1]**power/denom) for U in side}
        for a in bins.s.GRID:
            ans=bins.support(n,c,r,levels,HALF,O,a,128)
            if ans is not None and ans["maximum"]<=1 and ans["positive_constant"]>0:
                return dict(rule="coupled",test=ans)
    return None


def refine(record):
    n=record["n"]
    assert t.DIM0<=n<t.DIM1
    good=[tuple(a["leader"]) for a in record["proof"]]
    residual=[tuple(T) for T in record["open"]]
    assert len(good)+len(residual)==n and set(good+residual)=={("A",r) for r in range(1,n+1)}
    assert all(t.Q(a["floor"])>0 for a in record["proof"])
    covered=[]
    missing=[]
    for T in residual:
        r=T[1]
        for c in range(1,n+1):
            if c*r<n or r+c>n+1:
                continue
            assert c>1
            ans=fixed(n,c,T) or coupled(n,c,r)
            if ans is None:
                missing.append([r,c])
            else:
                covered.append(dict(c=c,leader=T,proof=ans))
    if residual:
        print("Refined",n,"largest",residual,"complete",len(covered),"open",missing,flush=True)
    return dict(n=n,previously_passed=good,refined=covered,open=missing)
