"""Cover all possible pure singleton lengths by exact local comparison inequalities."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, groupby, product
import json
from pathlib import Path

from solve_compact_distance_lp import ROOT, inherited_lock

SCALE=10**6
ONE=Q(1)


@lru_cache(None)
def beta_gain(norm_squared):
    """A rational lower bound on max_{0<=b<=1} b*norm²-b²/(1+b)."""
    if norm_squared<=0:
        return Q(0)
    if norm_squared>=Q(3,4):
        return norm_squared-Q(1,2)
    # The derivative is norm_squared-1+1/(1+b)^2, strictly decreasing in b.
    left,right=0,128
    while right-left>1:
        middle=(left+right)//2
        b=Q(middle,128)
        if norm_squared-1+ONE/(1+b)**2>=0:
            left=middle
        else:
            right=middle
    return max(b*norm_squared-b*b/(1+b) for b in (Q(left,128),Q(right,128)))


def price(n,squared,total2):
    return int((SCALE*n*beta_gain(squared)/total2)//1) if total2 else 0


@lru_cache(None)
def group_cost(n,lo,hi):
    """All coordinate permutations of a compulsory point in a homogeneous box."""
    if lo<=0:
        return 0
    best=0
    for m in range(1,n+1):
        a=min(lo,ONE/(m*hi))
        best=max(best,price(n,m*a*a,(m*a)**2))
        if a==lo and m<n:
            extra=min(lo,ONE/hi-m*a)
            best=max(best,price(n,m*a*a+extra*extra,(m*a+extra)**2))
    return best


@lru_cache(None)
def same_rank_cost(n,low,high,den):
    return group_cost(n,Q(low,den),Q(high,den))


@lru_cache(None)
def outside_axis(high,den):
    t=Q(high,den)
    floor2=(1-t*t)/(1+3*t*t)
    return price(1,floor2,floor2)


@lru_cache(None)
def product_type(i,j,den):
    """0 empty, 1 only a simple bond possible, 2 some other contact possible."""
    def sh2(m):
        return Q(m*m,den*den-m*m)
    lower=sh2(i)*sh2(j)
    if max(i,j)==den-1:
        return 2
    upper=sh2(i+1)*sh2(j+1)
    intervals=[(Q(1,2),Q(1,2)),(Q(13,20),Q(2,3)),(Q(3,4),Q(3,4))]
    if upper>=Q(4,5) or any(lo<=upper and lower<=hi for lo,hi in intervals):
        return 2
    return int(lower<=Q(1,4)<=upper)


def test(cell,den):
    n=len(cell)
    simple=[set() for _ in cell]
    for i,j in combinations(range(n),2):
        flag=product_type(cell[i],cell[j],den)
        if not flag:
            return "contact_gap"
        if flag==1:
            if simple[i]&simple[j]:
                return "parabolic_triangle"
            simple[i].add(j)
            simple[j].add(i)
    dp=[0]*(n+1)
    for j in range(1,n+1):
        dp[j]=max(dp[i]+same_rank_cost(j-i,cell[i],cell[j-1]+1,den) for i in range(j))
    if dp[n]>SCALE:
        return "pure_directions"
    if dp[n]+outside_axis(cell[0]+1,den)>SCALE:
        return "pure_and_complement"
    return None


def children(cell):
    groups=[]
    for i,g in groupby(cell):
        size=sum(1 for _ in g)
        groups.append([(2*i,)*a+(2*i+1,)*(size-a) for a in range(size+1)])
    for parts in product(*groups):
        yield sum(parts,())


def main():
    inherited_lock()
    ar=ArgumentParser(description=__doc__)
    ar.add_argument("--axes",type=int,nargs="+",default=[5,6,7])
    ar.add_argument("--max-depth",type=int,default=6)
    ar.add_argument("--max-live",type=int,default=30000)
    ar.add_argument("--out",required=True,type=Path)
    args=ar.parse_args()
    out=(ROOT/args.out).resolve()
    assert __debug__ and out.parent==ROOT/"results" and not out.exists()
    assert set(args.axes)<=set(range(4,9)) and 1<=args.max_depth<=9
    report={}
    for n in args.axes:
        live=[(0,)*n]
        layers=[]
        for depth in range(1,args.max_depth+1):
            counts={}
            next_live=[]
            den=1<<depth
            processed=0
            for parent in live:
                for x in children(parent):
                    processed+=1
                    kind=test(x,den)
                    if kind:
                        counts[kind]=counts.get(kind,0)+1
                    else:
                        next_live.append(x)
            layers.append(dict(denominator=den,processed=processed,rejected=counts,live=len(next_live)))
            print(n,den,processed,len(next_live),counts,flush=True)
            live=next_live
            if not live or len(live)>args.max_live:
                break
        report[str(n)]=dict(fully_excluded=not live,layers=layers,
                            remaining_cells=live,denominator=den,
                            scope="rank nine, n named pure singleton edges and one further axis")
    deps=[Path(__file__).resolve(),ROOT/"research/global_formulation/compact_pure_axes_boxes.md",
          ROOT/"research/global_formulation/compact_stencil_actual_line.md",
          ROOT/"research/global_formulation/compact_short_edge_collar.md"]
    ans=dict(status="EXACT_COVER_AUDIT_OF_PURE_SINGLETON_EDGE_LENGTHS",pure_axes=report,
             source_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
             accepted_bounds_changed=False)
    out.write_text(json.dumps(ans,indent=1)+"\n")


if __name__=="__main__":
    main()
