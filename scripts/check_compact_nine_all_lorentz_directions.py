"""Certify the two-frame Hodge test on the whole remote unit ball at a saved point."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat
import numpy as np
from scipy.optimize import minimize_scalar

from check_compact_diameter_interior_edge_probes import build_forms, rational
from price_compact_nine_weighted_lorentz_maps import numeric_minimizer
from solve_compact_distance_lp import ROOT,inherited_lock


def psd(matrix):
    # Schur complements without pivoting suffice for a symmetric PSD matrix.
    a=matrix.tolist()
    for i in range(len(a)):
        p=a[i][i]
        if p<0 or (p==0 and any(a[i][i+1:])):
            return False
        if not p:
            continue
        for j in range(i+1,len(a)):
            v=a[i][j]/p
            if v:
                for k in range(j,len(a)):
                    a[j][k]-=v*a[i][k]
    return True


def mul_test(c,l,H,B):
    n=B.nrows()
    if c<0:
        return None
    def valid(y):
        x=fmpq(y.numerator,y.denominator)*c
        bottom=H+x*B
        T=fmpq_mat([[c-x]+[l[i,0] for i in range(n)]]+
                   [[l[i,0]]+[bottom[i,j] for j in range(n)] for i in range(n)])
        return psd(T)
    zero=Fraction(0)
    if valid(zero):
        return fmpq(0)
    if c==0:
        return None
    # The scalar S-lemma multiplier is a fraction of c in [0,1].
    h=np.asarray([[float(H[i,j]/c) for j in range(n)] for i in range(n)])
    ll=np.asarray([[float(l[i,0]/c)] for i in range(n)])
    b=np.array(B.tolist(),dtype=float)
    T=np.block([[np.ones((1,1)),ll.T],[ll,h]])
    D=np.block([[-np.ones((1,1)),np.zeros((1,n))],[np.zeros((n,1)),b]])
    def smallest(ratio):
        return -np.linalg.eigvalsh(T+ratio*D)[0]
    optimum=minimize_scalar(smallest,bounds=(0,1),method="bounded",options=dict(xatol=2.e-15))
    val=max(0.,min(1.,float(optimum.x)))
    proposals=[Fraction(1,2),Fraction(1),Fraction(val).limit_denominator(10**6),
               Fraction(val).limit_denominator(10**15),Fraction(1,10**14),Fraction(1,10**8)]
    for y in dict.fromkeys(proposals):
        if valid(y):
            return fmpq(y.numerator,y.denominator)*c
    return None


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--point",required=True,type=Path);ap.add_argument("--receipt",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    point,receipt,out=[(ROOT/x).resolve() for x in (args.point,args.receipt,args.out)]
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path and enabled assertions")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,compact_diameter_pair as pair,compact_nine_traces as traces
    raw=json.loads(point.read_bytes());record=json.loads(receipt.read_bytes())
    digest=conic.digest_bytes(conic.canonical(raw))
    assert digest==record["point_sha256"]
    x={k:fmpq(v) for k,v in raw.items()}
    Cset=traces.trace_forms()[2]; cells={}; totals=Counter()
    for s,t in combinations_with_replacement(pair.TYPES,2):
        tag=(s+"_"+t).replace(":","_")
        get=pair.cell("diameter_"+tag,pair.metric(s),Cset[s],pair.metric(t),Cset[t],s==t,(s,t))["coord"]
        M=fmpq_mat([[x[get(i,j)] for j in range(101)] for i in range(101)])
        forms,fs=build_forms((s,t),(Cset[s],Cset[t]))
        W=fmpq_mat([[rational(Fraction(e.get(i,0))) for i in range(101)] for e in forms.values()])*M
        records=[]
        for side in (0,1):
            left,right=(s,t) if not side else (t,s)
            inv=fmpq_mat([[rational(z) for z in row] for row in Cset[left]])
            D=fmpq_mat([[rational(z) for z in row] for row in Cset[right]])
            B=fmpq_mat([[rational(z) for z in row] for row in pair.metric(right)])
            for n,weight in enumerate(forms):
                a,r=W[n,0],W[n,1]
                f=fmpq_mat([[W[n,i]] for i in fs[side]])
                g=fmpq_mat([[W[n,i]] for i in fs[1-side]])
                Z=fmpq_mat([[W[n,20+(9*i+j if not side else 9*j+i)] for j in range(9)] for i in range(9)])
                assert a>=0 and r>=0
                time=a*a-(g.transpose()*D*g)[0,0]
                c=a*a-(f.transpose()*inv*f)[0,0]-r*r
                l=a*g-Z.transpose()*inv*f
                H=g*g.transpose()-Z.transpose()*inv*Z+r*r*B
                lam=mul_test(c,l,H,B)
                if lam is not None and time>=0:
                    status="all_real_directions_pass"
                    rec=dict(weight=weight,side=side,status=status,multiplier=str(lam))
                else:
                    v=numeric_minimizer(np.array(H.tolist(),dtype=float),np.array(l.tolist(),dtype=float).ravel(),np.array(B.tolist(),dtype=float))
                    v=fmpq_mat([[fmpq(round(float(z)*10**9),10**9)] for z in v])
                    while (v.transpose()*B*v)[0,0]>1:
                        v*=fmpq(999999999,10**9)
                    gap=c+2*(l.transpose()*v)[0,0]+(v.transpose()*H*v)[0,0]
                    status="exact_counterexample" if gap<0 or time<0 else "undecided"
                    rec=dict(weight=weight,side=side,status=status,uniform_time_margin=str(time),
                             evaluated_quadratic=str(gap),direction=list(map(str,v.entries())))
                totals[status]+=1;records.append(rec)
        cells[tag]=records
    files=[point,receipt,Path(__file__).resolve(),Path(__file__).with_name("check_compact_diameter_interior_edge_probes.py").resolve(),
           Path(__file__).with_name("price_compact_nine_weighted_lorentz_maps.py").resolve()]
    out.write_text(json.dumps(dict(totals=dict(totals),cells=cells,point_sha256=digest,
                    source_sha256={z.relative_to(ROOT).as_posix():sha256(z.read_bytes()).hexdigest() for z in files}),indent=2)+"\n")
    print(dict(totals),flush=True)


if __name__=="__main__":
    main()
