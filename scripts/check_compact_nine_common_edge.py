"""Certify the sharp chord-only test over every surviving rank-eight frame."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt
import json
import os
from pathlib import Path
import sys

from check_compact_wall_scope import ROOT,digest
from solve_compact_distance_lp import inherited_lock


def root(v):
    v=Q(v)
    den=1<<90
    n=isqrt((v*den*den)//1)
    l,h=Q(n,den),Q(n+1,den)
    assert 0<=l and l*l<=v<h*h
    return l,h


def proposal(G):
    """Get a proposal from a rational approximation. Its verification is independent."""
    n=len(G)
    for mask in range((1<<n)-1,0,-1):
        ids=[i for i in range(n) if mask>>i&1]
        M=[[G[i][j] for j in ids]+[Q(1)] for i in ids]
        for i in range(len(ids)):
            assert M[i][i]>0
            M[i]=[x/M[i][i] for x in M[i]]
            for j in range(len(ids)):
                if i!=j:
                    M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i],strict=True)]
        w=[Q(0)]*n
        for i,row in zip(ids,M,strict=True):
            w[i]=row[-1]
        if min(w)<0 or any(sum(g*t for g,t in zip(row,w,strict=True))<1 for row in G):
            continue
        return [int(v/sum(w)*10**16) for v in w]
    raise RuntimeError("No proposal found")


def measure(C,start):
    indices=range(start,len(C))
    K=[[root(C[i][j]**2/(C[i][i]*C[j][j])) for j in indices] for i in indices]
    assert all(C[i][j]>0 for i in indices for j in indices)
    w=proposal([[l for l,h in row] for row in K])
    assert min(w)>=0 and sum(w)>0
    upper=root(sum(w[i]*w[j]*entry[1] for i,row in enumerate(K)
                   for j,entry in enumerate(row)))[1]
    lower=min(sum(x*item[0] for x,item in zip(w,row,strict=True)) for row in K)/upper
    upper/=sum(w)
    assert 0<lower<upper<1 and upper-lower<Q(1,10**12)
    def cut(rho):
        return (1-rho**4)/(1+rho**4)
    return w,lower,upper,cut(upper),cut(lower)


def threshold(s):
    # Outward enclosure of cosh(K/2) - sinh(K/2) cosh K for tanh K = s.
    lo,hi=root(1/(1-s*s))
    return (root((lo+1)/2)[0]-hi*root((hi-1)/2)[1],
            root((hi+1)/2)[1]-lo*root((lo-1)/2)[0])


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the serial watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_axis_residual_budget as budget
    p=ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    out=p.parse_args().out.resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    home=ROOT/"research/global_formulation"
    files=[Path(__file__).resolve(),Path(budget.__file__),home/"data.py",home/"compact_distances.py"]
    files.extend(home/(name+".md") for name in ("compact_nine_common_edge","compact_d9_opening_rows",
          "compact_d9_pure_slices","compact_d9_four_d8","compact_d9_four_chord","compact_e8_two_end",
          "compact_nine_remaining_results","compact_diameter_pair"))
    sources={str(f.relative_to(ROOT)):digest(f) for f in files}
    result={}
    den=10**9
    def outer(l,h):
        return [(l*den)//1, (h*den)//1+1]
    for label,family,n,skip in (("D9_four","D",8,2),("D9_pure","D",7,0),
                                ("E8_singleton","E",8,0)):
        C=budget.diagram_metric(family,n)
        w,l,h,u,v=measure(C,skip)
        row=dict(active_system=family+str(n),first_index_zero_based=skip,weights=w,
                 rho=outer(l,h),strict_feasibility_tanh_threshold=outer(u,v))
        if label=="D9_four":
            # cosh^2 K = (3+sqrt(2))/4.
            c2=(3+root(2)[0])/4
            s=root(1-1/c2)[0]
            row["strict_feasible_all_m_at_actual_length"]=bool(s>v)
        if label=="D9_pure":
            # sinh^2 K=1/(C^2-2), y2=2/C. tanh K=y2/sqrt(4-y2^2).
            row["strict_feasibility_y2_threshold"]=outer(
                  root(4*u*u/(1+u*u))[0],root(4*v*v/(1+v*v))[1])
        if label=="E8_singleton":
            lo,hi=0,den//2
            while hi-lo>1:
                mid=(hi+lo)//2
                if threshold(Q(mid,den))[0]>h:
                    lo=mid
                else:
                    hi=mid
            assert threshold(Q(lo,den))[0]>h and threshold(Q(hi,den))[1]<l
            row["forced_common_through_tanh"]=lo
        result[label]=row
        print(label,row,flush=True)
    assert all(digest(ROOT/k)==v for k,v in sources.items())
    with out.open("x") as f:
        json.dump(dict(status="RANK_EIGHT_CHORD_TEST",denominator=den,frames=result,source_sha256=sources,
                       strict_norm_test_only=True,independent_author_review="pending",
                       accepted_bounds_changed=False),f,indent=2)


if __name__=="__main__":
    main()
