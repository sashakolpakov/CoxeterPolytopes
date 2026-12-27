"""Bound Coxeter bond demand in a relatively subdivided Boolean simplex of rank nine."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from solve_compact_distance_lp import ROOT, inherited_lock


def choose(a,b):
    return comb(a,b) if 0<=b<=a else 0


def incidence_pairs(e,n):
    d,s=divmod(e,n)
    return (n-s)*comb(d,2)+s*comb(d+1,2)


def required(a,b):
    if a<2 or b<2:
        return 0
    lo,hi=0,a*b+1
    while hi-lo>1:
        e=(hi+lo)//2
        if incidence_pairs(e,b)<=comb(a,2) and incidence_pairs(e,a)<=comb(b,2):
            lo=e
        else:
            hi=e
    return a*b-lo


def estimate(r):
    old_top_new=(r<9)
    if not old_top_new:
        return dict(protected=r,lower="0",upper="8",excluded=False)
    upper=Fraction(8)-sum(Fraction(choose(r,i),comb(9,i)) for i in range(2,10))
    lower=Fraction(0);rows=[]
    for i in range(1,9):
        for j in range(i+2,9):
            best=Fraction(0);best_k=None
            for k in range(i+1,j):
                a0,b0=comb(k,i),comb(9-k,j-k)
                avg=Fraction(0)
                for p in range(k+1):
                    ways=choose(r,p)*choose(9-r,k-p)
                    a=a0-(choose(p,i) if i>1 else 0)
                    b=b0-(choose(r-k,j-k) if p==k else 0)
                    avg+=Fraction(ways*required(a,b),comb(9,k)*a0*b0)
                if avg>best:
                    best=avg;best_k=k
            lower+=best
            rows.append(dict(ranks=[i,j],intermediate=best_k,demand=str(best)))
    return dict(protected=r,lower=str(lower),upper=str(upper),excluded=lower>upper,rows=rows)


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh path")
    data=[estimate(r) for r in range(10)]
    report=dict(rank=9,protected_counts=data,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(report,indent=2)+"\n")
    print([(d["protected"],d["lower"],d["upper"],d["excluded"]) for d in data])


if __name__=="__main__":
    main()
