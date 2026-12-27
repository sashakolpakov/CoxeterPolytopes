"""Test exact E8+A1 short-state energy allocations after conditioning on the frame."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from extract_compact_nine_pure import RADIUS, STRICT, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def clip(poly,line):
    """Intersect a rational convex polygon with a closed affine half-plane."""
    a,b,c=line
    def value(v):
        return a+b*v[0]+c*v[1]
    kept=[]
    for x,y in zip(poly,poly[1:]+poly[:1]):
        sx,sy=value(x),value(y)
        if sx>=0:
            kept.append(x)
        if sx*sy<0:
            t=sx/(sx-sy)
            kept.append(tuple((1-t)*i+t*j for i,j in zip(x,y)))
    return list(dict.fromkeys(kept))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=Path,required=True)
    parser.add_argument("--mixed",type=Path,required=True)
    parser.add_argument("--d9",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    folder,mixed,d9,out=((ROOT/k).resolve() for k in (args.model,args.mixed,args.d9,args.output))
    if folder.parent!=STRICT.parent or not all(p.is_relative_to(folder) for p in (mixed,d9)) or out.parent!=folder or out.exists():
        raise ValueError("Supply two verified witnesses of the same registered H9 model and a fresh output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate
    ready=STRICT/"unitready"
    files=[Path(__file__),Path(conic.__file__),Path(gate.__file__),ROOT/"scripts/extract_compact_nine_pure.py",
           folder/"model.json",folder/"registration/result.json",mixed,d9,ready/"solver_ready.json",
           ready/"equilibrated_substitutions.exact.json",STRICT/"model.json"]
    def pin():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in files}
    hashes=pin()
    gate.check_registered_input(gate.file_digest(files[4]),files[5])
    assert gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")["frozen_input_sha256"]==gate.file_digest(STRICT/"model.json")
    model=conic.read_model(folder/"model.json")
    base={k:Q(v) for k,v in read(mixed).items()}
    pure={k:Q(v) for k,v in read(d9).items()}
    check=conic.check_point(model,base)
    mixed_hash=check["candidate_sha256"]
    check=conic.check_point({**model,"equations":[*model["equations"],*branch_rows("D9").values()]},pure)
    d9_hash=check["candidate_sha256"]
    del check
    q=base["flow_E8_1_mass"]
    assert 0<q<1 and base["flow_D9_mass"]==1-q
    point={k:(v-(1-q)*pure[k])/q for k,v in base.items()}
    energy=sum(v for k,v in point.items() if k.startswith("E_"))
    assert energy<1
    point[RADIUS]=1/(1-energy)
    rows=branch_rows("E8_1")
    problem={**model,"equations":[*model["equations"],*rows.values()]}
    assert all(not conic.value(row,point) for row in problem["equations"])
    keys=("cost_A1_E8","marked_cost_A1_E8")
    subs=read(ready/"equilibrated_substitutions.exact.json")
    assert all(subs[k]=={k:"1"} for k in keys)
    D=[{k:Q(row[name]) for k,row in subs.items() if name in row} for name in keys]
    def derivative(row):
        return tuple(sum((v*d[k] for k,v in row.items() if k in d),Q(0)) for d in D)
    assert all(derivative(form)==(0,0) for form in problem["equations"])
    out.mkdir()
    conic.write_json(out/"branch_equations.exact.json",rows)
    report=dict(status="NO_EXACT_REALLOCATION_POINT",source_bindings=hashes,mixed_point=mixed_hash,
                pure_d9_point=d9_hash,energy=energy,source_frame_mass=q,accepted_bounds_changed=False)
    # Both costs are nonnegative and at most one at a valid pure point. This
    # square contains every change from the mixed-conditioned starting values.
    width=max(abs(point[k]) for k in keys)+2
    poly=[(-width,-width),(width,-width),(width,width),(-width,width)]
    fixed_fail=[]
    affected=[]
    budget=None
    for block in problem["blocks"]:
        A=block["entries"]
        if len(A)==1:
            row=A[0][0]
            a=conic.value(row,point)
            b,c=derivative(row)
            if block["name"]=="budget_none":
                budget=(a,b,c)
            if not b and not c:
                if a<0:
                    fixed_fail.append(block["name"])
            elif poly:
                poly=clip(poly,(a,b,c))
                if not poly:
                    report["empty_at_scalar"]=block["name"]
        elif any(any(k in d for d in D) for r in A for e in r for k in e):
            affected.append(block)
        else:
            try:
                conic.psd_pivots([[conic.value(e,point) for e in row] for row in A])
            except ValueError as exc:
                fixed_fail.append(block["name"]+" "+str(exc))
    report.update(scalar_feasible_polygon=poly, fixed_violations=fixed_fail,
                  state_budget_affine_form=budget, affected_semidefinite_blocks=[b["name"] for b in affected])
    if poly and not fixed_fail:
        centroid=tuple(sum(p[i] for p in poly)/len(poly) for i in range(2))
        options=[centroid,*poly]
        if budget and budget[1]:
            options.insert(0,(-budget[0]/budget[1],Q(0)))
        options.extend(tuple((x[i]+centroid[i])/2 for i in range(2)) for x in poly)
        report["attempts"]=[]
        for u,v in dict.fromkeys(options):
            other=dict(point)
            for d,shift in zip(D,(u,v)):
                for k,weight in d.items():
                    other[k]+=weight*shift
            try:
                for block in affected:
                    conic.psd_pivots([[conic.value(e,other) for e in r] for r in block["entries"]])
                check=conic.check_point(problem,other)
            except ValueError as exc:
                report["attempts"].append(dict(change=[u,v],failure=str(exc)))
                continue
            conic.write_json(out/"original_point.exact.json",other)
            saved={k:Q(v) for k,v in read(out/"original_point.exact.json").items()}
            reread=conic.check_point(problem,saved)
            assert reread["candidate_sha256"]==check["candidate_sha256"]
            conic.write_json(out/"original_and_branch_check.json",reread)
            report.update(status="EXACT_PURE_FRAME_SDP_FEASIBLE",point_sha256=check["candidate_sha256"],
                          frame_mass=saved["flow_E8_1_mass"],radius=saved[RADIUS],energy_reallocation=[u,v],
                          original_cones=len(check["blocks"]),equations_checked=check["equalities_checked"])
            break
    assert pin()==hashes
    conic.write_json(out/"result.json",report)
    print(report["status"],"fixed violations",len(fixed_fail),flush=True)


if __name__=="__main__":
    main()
