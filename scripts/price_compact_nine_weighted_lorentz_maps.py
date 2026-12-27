"""Price rational test directions for positive Lorentz maps between the two endpoint frames."""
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

from check_compact_diameter_interior_edge_probes import build_forms, rational
from solve_compact_distance_lp import ROOT, inherited_lock


def numeric_minimizer(H,l,B):
    # Substitute w=B^(1/2)v and solve the Euclidean trust-region problem.
    T=np.linalg.inv(np.linalg.cholesky(B).T)
    h=T.T@H@T
    d,U=np.linalg.eigh((h+h.T)/2)
    b=U.T@(T.T@l)
    scale=max(1.e-100,np.abs(d).max(),np.abs(b).max())
    d=d/scale;b=b/scale
    cut=max(0.,-d[0])
    nonzero=d+cut>1.e-12
    x=np.zeros_like(b);x[nonzero]=-b[nonzero]/(d[nonzero]+cut)
    if np.abs(b[~nonzero]).sum()<1.e-11 and np.linalg.norm(x)<=1:
        if cut>0:
            x[0]=(max(0.,1.-np.dot(x,x)))**.5
        return T@U@x
    lo,hi=cut,cut+2+np.linalg.norm(b)
    for _ in range(65):
        m=(lo+hi)/2
        if m<=cut:
            break
        if np.linalg.norm(b/(d+m))>1:
            lo=m
        else:
            hi=m
    return T@U@(-b/(d+hi))


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    out=(ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use fresh results and enabled assertions")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,compact_diameter_pair as pair,compact_nine_traces as traces
    target=ROOT/"results/compact_distance_20261223/n9/endpointWeights1sdp/covarianceRepair1"
    src=target/"original_point.exact.json"
    raw=json.loads(src.read_bytes())
    check=json.loads((target/"result.json").read_bytes())
    assert conic.digest_bytes(conic.canonical(raw))==check["point_sha256"]
    assert check["status"]=="EXACT_FULL_ENDPOINT_WEIGHTED_HEIGHT_SDP_FEASIBLE"
    point={k:fmpq(v) for k,v in raw.items()}
    Cset=traces.trace_forms()[2]
    results={}
    def flt(m):
        return np.array([[float(m[i,j]) for j in range(m.ncols())] for i in range(m.nrows())])
    for s,t in combinations_with_replacement(pair.TYPES,2):
        tag=(s+"_"+t).replace(":","_")
        C,D=Cset[s],Cset[t]
        get=pair.cell("diameter_"+tag,pair.metric(s),C,pair.metric(t),D,s==t,(s,t))["coord"]
        M=fmpq_mat([[point[get(i,j)] for j in range(101)] for i in range(101)])
        forms,fs=build_forms((s,t),(C,D))
        coeff=fmpq_mat([[rational(Fraction(row.get(i,0))) for i in range(101)] for row in forms.values()])
        W=coeff*M
        pairs_tested=0;violations=[];categories=Counter()
        for side in (0,1):
            left,right=(s,t) if side==0 else (t,s)
            inv=fmpq_mat([[rational(x) for x in row] for row in Cset[left]])
            gram=fmpq_mat([[rational(x) for x in row] for row in pair.metric(right)])
            remote=flt(gram)
            for n,label in enumerate(forms):
                a,r=W[n,0],W[n,1]
                f=fmpq_mat([[W[n,i]] for i in fs[side]])
                g=fmpq_mat([[W[n,i]] for i in fs[1-side]])
                Z=fmpq_mat([[W[n,20+(9*i+j if not side else 9*j+i)] for j in range(9)] for i in range(9)])
                if not any((a,r)) and not any(f.entries()) and not any(g.entries()) and not any(Z.entries()):
                    continue
                assert a>=0
                c=a*a-(f.transpose()*inv*f)[0,0]-r*r
                l=a*g-Z.transpose()*inv*f
                H=g*g.transpose()-Z.transpose()*inv*Z+r*r*gram
                opt=numeric_minimizer(flt(H),flt(l).ravel(),remote)
                den=10**7
                ns=[round(float(v)*den) for v in opt]
                v=fmpq_mat([[fmpq(n,den)] for n in ns])
                norm=(v.transpose()*gram*v)[0,0]
                while norm>1:
                    v*=fmpq(999999,1000000)
                    norm=(v.transpose()*gram*v)[0,0]
                gap=c+2*(l.transpose()*v)[0,0]+(v.transpose()*H*v)[0,0]
                time=a+(g.transpose()*v)[0,0]
                pairs_tested+=1
                if gap<0 or time<0:
                    categories["also_fails_central_test" if c<0 else "central_test_passes"]+=1
                    violations.append(dict(side=side,weight=label,direction=[str(v[i,0]) for i in range(9)],squared_norm=str(norm),
                                           time=str(time),margin=str(gap),central_margin=str(c)))
        results[tag]=dict(tested=pairs_tested,negative=len(violations),categories=dict(categories),violations=violations)
    sources=[Path(__file__).resolve(),src,target/"result.json",Path(__file__).with_name("check_compact_diameter_interior_edge_probes.py").resolve()]
    report=dict(status="EXACT_WEIGHTED_LORENTZ_MAP_SEPARATIONS",cells=results,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(report,indent=2)+"\n")
    print({k:(v["tested"],v["negative"],v["categories"]) for k,v in results.items()})


if __name__=="__main__":
    main()
