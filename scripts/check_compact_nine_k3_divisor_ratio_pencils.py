"""Search compact nef slices with a prescribed ratio of two curve degrees."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from solve_compact_distance_lp import ROOT, inherited_lock
from search_compact_nine_k3_nef_transverse_sections import SOURCE, incidence_metric
from check_compact_nine_k3_section_pencils import angular_obstruction, classify, roots_in
import sympy as sp


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    source=json.loads(SOURCE.read_bytes())
    gram,vv,vw,ideal,edge_list=incidence_metric(source)
    edges=[(i,j,ids,sum(1<<k for k in ids)) for i,j,ids in edge_list]
    totals=Counter()
    initial_totals=Counter()
    remaining=[]
    cache={}
    for i,j in combinations(range(len(gram)),2):
        # h=(1-t) C_i-t C_j, with 0<t<1, is always negative-square.
        # The slice equation D.C_i / D.C_j=t/(1-t) is well-defined
        # in the interior and the linear equality extends to all faces.
        rv=[(v[i],-v[j]) for v in vw]
        wr=[(a,-b) for a,b in zip(gram[i],gram[j])]
        data=rv,wr,(0,-1,-1,0)
        options=angular_obstruction(data,gram,i,j,gram)
        splits=sorted({Fraction(0),Fraction(1)}|{Fraction(a,a-b) for a,b in rv+wr if a*b<0})
        pieces=list(zip(splits,splits[1:]))+[(x,x) for x in splits[1:-1]]
        for left,right in pieces:
            t=(left+right)/2
            k=t.numerator;l=t.denominator-k
            vals=[l*a+k*b for a,b in rv]
            if not min(vals)<0<max(vals):
                status="outside_interior"
            else:
                status,valid=classify(t,data,ideal,edges,gram,cache)
                if status=="apply_angles":
                    runner=None
                    for pair in sorted(valid):
                        f=options(pair)
                        if f is not None:
                            runner=f if runner is None else sp.gcd(runner,f)
                            if runner.degree()==0 or not roots_in(runner,left,right):
                                status="bounded_ridge_angle"
                                break
                    if status=="apply_angles" and left==right:
                        L=2*(l*l+l*k*gram[i][j]+k*k)
                        x=[l*a+k*b for a,b in wr]
                        for u,v,ids,mask in edges:
                            if vals[u]*vals[v]>=0:
                                continue
                            for a,b in combinations(ids,2):
                                c=L*gram[a][b]+x[a]*x[b]
                                d=(2*L-x[a]*x[a])*(2*L-x[b]*x[b])
                                assert d>0
                                if c<0 or Fraction(4*c*c,d) not in (0,1,2,3):
                                    status="rational_ridge_angle"
                                    break
                            if status!="apply_angles":
                                break
                    if status=="apply_angles":
                        remaining.append(dict(curves=[i,j],left=str(left),right=str(right),
                                              angular_polynomial=str(runner.as_expr()) if runner is not None else None))
            typ="point" if left==right else "interval"
            totals[typ+"_"+status]+=1
            if left==0 and right!=0:
                initial_totals[status]+=1
    sources=(Path(__file__).resolve(),Path(__file__).with_name("check_compact_nine_k3_section_pencils.py").resolve(),
             Path(__file__).with_name("search_compact_nine_k3_nef_transverse_sections.py").resolve(),SOURCE)
    result=dict(parent="R11_UD4D4A1",curve_pairs=len(gram)*(len(gram)-1)//2,statuses=dict(totals),
                first_intervals=dict(initial_totals),remaining=remaining,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("Curve pairs",result["curve_pairs"],"piece statuses",dict(totals),"remaining",len(remaining))


if __name__=="__main__":
    main()
