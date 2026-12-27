"""Exact violations of common-centre square tests at a registered LP solution.

This is a diagnostic. It does not call a solver or exclude any chamber.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import re
import sys

ROOT=Path(__file__).resolve().parents[1]


def read(p):
    return json.loads(p.read_bytes())


def dot(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True) if x and y),Q(0))


def schur_test(A,measure,m,conic):
    """Use floating point only to propose an integer vector for an exact test."""
    import numpy as np
    n=len(A)
    indices=range(n)
    R=[[A[i][j]-sum((v[i]*v[j]/w for t,(w,v) in measure.items() if w),Q(0))
        for j in indices] for i in indices]
    assert all(w>0 or not any(v) for w,v in measure.values())
    try:
        conic.psd_pivots(R)
        return dict(verified_psd=True)
    except ValueError as e:
        error=str(e)
    arr=np.asarray([[float(x/m) for x in r] for r in R])
    vals,vectors=np.linalg.eigh(arr)
    for scale in (1<<10,1<<16,1<<24):
        u=[Q(round(float(x)*scale),scale) for x in vectors[:,0]]
        c={t:Q(round(scale*dot(u,v)/w),scale) for t,(w,v) in measure.items() if w}
        val=dot(u,[dot(u,r) for r in A])
        val+=sum((x*x*measure[t][0]-2*x*dot(u,measure[t][1]) for t,x in c.items()),Q(0))
        if val<0:
            return dict(verified_psd=False,reason=error,u=u,c=c,exact_value=val,
                        value_per_unit=float(val/m),negative_diagonals=[i for i in indices if R[i][i]<0])
    return dict(verified_psd=False,reason=error)


def diagnose(pt,n,tablefile,flow,conic):
    import collections
    tests={}
    for k,m in sorted(pt.items()):
        match=re.fullmatch("flow_([A-Z][0-9]+(?:_[0-9]+)?)_mass",k)
        if not match or not m:
            continue
        name=match[1].replace("_",":")
        prefix=k[:-4]
        ix=range(n)
        f=[pt[prefix+f"height_{i}"] for i in ix]
        A=[[pt[prefix+f"square_{min(i,j)}_{max(i,j)}"] for j in ix] for i in ix]
        b,C,table,edges,_,_=flow.read_table(tablefile["frames"][name],n)
        lo,hi=[],[]
        for i in ix:
            a,c=C[i][i]
            lo.append([flow.out(x/flow.root(c,True),False) for x,_ in C[i]])
            hi.append([flow.out(y/flow.root(a),True) for _,y in C[i]])
        measure={}
        for mask,dotted in sorted(table):
            code=f"wall_{mask}_{dotted}"
            w=pt[prefix+code+"_mass"]
            v=[pt[prefix+code+f"_height_{i}"] for i in ix]
            if w:
                measure[mask,dotted]=w,v
            else:
                assert not any(v)
        tests[name]=r=dict(mass=m,active_groups=len(measure),
              centre=schur_test(A,{"all":(m,f)},m,conic),partitions={},
              heights=[float(x/m) for x in f],
              norms=[float(dot(hi[i],f)/m) for i in ix])
        counts=collections.Counter()
        def check(kind,x):
            if x<0:
                counts[kind]+=1
        for j in ix:
            cells={g:(w,v) for g,(w,v) in measure.items() if g[0]&(1<<j)}
            assert sum(w for w,v in cells.values())==m
            assert all(sum(v[i] for w,v in cells.values())==f[i] for i in ix)
            schur=schur_test(A,{f"wall_{g[0]}_{g[1]}":p for g,p in cells.items()},m,conic)
            r["partitions"][str(j)]=schur
            for i in ix:
                for a in ix:
                    for offset,low,high,label in (
                            (0,A[i][a],A[i][a],"height"),
                            (n,dot(lo[i],A[a]),dot(hi[i],A[a]),"edge")):
                        check(label+"_left",high-sum(table[g][offset+i][0]*v[a] for g,(w,v) in cells.items()))
                        check(label+"_right",sum(table[g][offset+i][1]*v[a] for g,(w,v) in cells.items())-low)
                chord=Q(0)
                for g,(w,v) in cells.items():
                    a,c=table[g][i]
                    chord+=(a+c)*v[i]-a*c*w
                check("height_chord",chord-A[i][i])
                chord=Q(0)
                for g,(w,v) in cells.items():
                    a,c=table[g][i+n]
                    chord+=(a+c)*dot(hi[i],v)-a*c*w
                check("edge_chord",chord-dot(lo[i],[dot(lo[i],row) for row in A]))
        r["violated_rows"]=dict(counts)
        print(name,"mass",float(m),"nonzero",len(measure),
              "centre",r["centre"].get("value_per_unit",r["centre"]["verified_psd"]),
              "partitions",sum(not x["verified_psd"] for x in r["partitions"].values()),
              "worst",min(x.get("value_per_unit",0) for x in r["partitions"].values()),
              "violations",dict(counts),flush=True)
    return tests


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use shared monitor")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_wall_flow as flow, conic, solver_gate as gate
    from research.global_formulation.projected_lp_solver import verify_solution
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--dimension",type=int,choices=[9,10],required=True)
    parser.add_argument("--name",default="flow1")
    parser.add_argument("--source",default="flow1")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    n=args.dimension
    assert not args.output.exists()
    assert all(re.fullmatch("[a-z][a-z0-9]+",x) for x in (args.name,args.source))
    folder=ROOT/"results"/"compact_distance_20261223"/f"n{n}"/(args.name+"lp")
    source=ROOT/"results"/f"compact_{args.source}_input_20261223"/"result.json"
    model=folder/"model.json"
    report=folder/"soplex"/"result.json"
    key=str(source.relative_to(ROOT))
    assert read(folder/"local_lifts.json")["source_bindings"][key]==gate.file_digest(source)
    gate.check_registered_input(gate.file_digest(model),folder/"registration"/"result.json")
    P=conic.read_model(model)
    report_data=read(report)
    obj={k:Q(v) for k,v in read(folder/"objective.json").items()}
    exact=verify_solution(P,obj,report_data)
    assert exact["exact_optimum_verified"]
    pt={k:Q(v) for k,v in report_data["primal"]["values"].items()}
    check=conic.check_point(P,pt)
    assert read(folder/"soplex"/"original_check.json")["point_sha256"]==check["candidate_sha256"]
    tests=diagnose(pt,n,read(source),flow,conic)
    conic.write_json(args.output,dict(status="EXACT_SQUARE_DIAGNOSTIC",dimension=n,frames=tests,
          model=gate.file_digest(model),primal_and_dual=gate.file_digest(report),source=gate.file_digest(source),
          point=check["candidate_sha256"],original_check=exact,
          accepted_bounds_changed=False,problem_infeasibility_claimed=False))


if __name__=="__main__":
    main()
