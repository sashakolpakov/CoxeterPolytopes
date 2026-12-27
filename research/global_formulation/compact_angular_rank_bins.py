"""Exact scalar recurrence that couples the two prices of each component."""
from fractions import Fraction as Q
from functools import lru_cache
from . import compact_angular_schur as s,compact_angular_model as am
from .compact_distances import O,Z,HALF
from .compact_angular_schur import D,DEN,bordered

DESCRIPTION="research/global_formulation/compact_angular_rank_bins.md"
DEFAULT=128


def levels(n,c,r,power):
    return s.levels(n,c,r,power)


def support(n,c,r,S,pen,t,q,bins):
    """Collect intervals of the leading coefficient with their admissible prices."""
    A={T:s.cost(n,T,m,pen,t,q)[0] for T,m in S.items()}
    # Common shift is applied before taking the floor, since there
    # are c occurrences. This grid makes the truncation exact for A1.
    off=A.get(('A',1),Z)
    W={T:((a-off)*bins)//1 for T,a in A.items()}
    # Reachable accumulated ranks and integer prices after j steps.
    reachable=[{(0,0)}]
    steps=[]
    for j in range(c):
        next_set=set()
        edges=[]
        for h,w in reachable[-1]:
            for T,l in W.items():
                a=h+T[1]
                if not (n-(c-j-1)*r<=a<=n-(c-j-1) and (j>0 or a==r)):
                    continue
                next_set.add((a,w+l))
                edges.append(((h,w),T,(a,w+l)))
        steps.append(edges)
        reachable.append(next_set)
    assert reachable[-1]
    worst=Z
    for h,w in sorted(reachable[-1]):
        assert h==n
        v=int((Q(w,bins)+off*c)*D//1)
        if v<=0:
            return None
        values={(n,w):Z}
        for stage in reversed(steps):
            new={}
            for start,T,end in stage:
                if end not in values:
                    continue
                b=s.norm(n,T,S[T],pen,t,q,v)
                if b is None:
                    return None
                u=b+values[end]
                if u>new.get(start,-1):
                    new[start]=u
            values=new
        assert list(values)==[(0,0)]
        worst=max(worst,values[0,0])
    floor=Q(int((Q(min(w for h,w in reachable[-1]),bins)+off*c)*D//1),D)
    return dict(maximum=worst,positive_constant=floor,q=q,bins=bins,totals=len(reachable[-1]),
                supports={am.join(T):m for T,m in S.items()})


def check(n,pen=HALF,t=O,bins=DEFAULT):
    checked=[]
    blocked=[]
    worst=Z
    for c in range(1,n+1):
        for r in range((n+c-1)//c,n-c+2):
            best=None
            for power in s.POWERS:
                S=levels(n,c,r,power)
                for q in s.GRID:
                    w=support(n,c,r,S,pen,t,q,bins)
                    if w is not None and (not best or w["maximum"]<best["maximum"]):
                        best=w
                    if (best and best['maximum']<=1) or c==1:
                        break
                if (best and best['maximum']<=1) or c==1:
                    break
            if best is None or best["maximum"]>1:
                blocked.append([c,r,None if not best else round(float(best['maximum']),6)])
            else:
                worst=max(worst,best["maximum"])
            checked.append(dict(components=c,largest=r,proof=best))
    print("Coupled comparison",n,pen,t,len(checked)-len(blocked),"/",len(checked),blocked[:12],flush=True)
    return dict(n=n,penalty=pen,bond_fraction=t,bins=bins,blocked=blocked,all_verified=not blocked,
                worst_verified=worst,checked=checked)
