"""Take the exact budget face in the pure E8 construction at zero deficit."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys
import fit_compact_circuit_e8_limit as initial
from check_compact_axis_residual_budget import ROOT,inherited_lock,verified_point,read


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",default="pureE8Limit2")
    args=parser.parse_args()
    import numpy as np
    import compare_conic_solvers_20261126 as backend
    import fit_compact_axis_budget_deficit as section
    import fit_compact_cone_distance as fit
    import recover_compact_two_type_pure_e8 as pure
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic,solver_gate as gate
    base=initial.CHILD
    out=(base/args.output).resolve()
    assert out.parent==base and not out.exists()
    ready=base/"ready1"
    pre=gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    src,cert,files=verified_point(base/"pureE8Fit1",gate)
    sha=gate.file_digest(base/"model.json")
    assert cert["verified_preflight"]==pre and pre["frozen_input_sha256"]==sha
    prior=base/"pureE8Limit1/result.json"
    rec=read(prior)
    assert rec["checks_by_stage"]["closure_fitted"]["first_failures"][0]["name"]=="budget_none"
    mat=ready/"equilibrated.exact.json"
    mp=ready/"equilibrated_substitutions.exact.json"
    pins=read(ready/"solver_ready.json")["bound_artifacts"]
    assert all(pins[str(p.relative_to(ROOT))]==gate.file_digest(p) for p in (mat,mp))
    files.extend([Path(__file__),mat,mp,prior,ready/"input.dat-s"])
    files.extend(Path(m.__file__) for m in (initial,backend,section,fit,pure,repair,repair.exact,gate,conic))
    links=fit.pin(files)
    maps={k:{j:Q(v) for j,v in f.items()} for k,f in read(mp).items()}
    t=initial.RADIUS
    column,=maps[t].keys()-{""}
    assert all(column not in f for k,f in maps.items() if k!=t)
    model,omit=initial.split_blocks(conic.read_model(base/"model.json"),t)
    prepared,skip=initial.split_blocks(conic.read_model(mat),column)
    for exc in (omit,skip):
        assert len(exc)==3 and {b["name"] for b in exc}==initial.OMIT
    assert len(model["blocks"])==132999 and len(model["equations"])==12375
    active,subs,seed,summary=pure.pure_section(prepared["variables"],maps,src,conic)
    budget,=(b["entries"][0][0] for b in model["blocks"] if b["name"]=="budget_none")
    d={"":Q(1),**{k:Q(-1) for k in maps if k.startswith("E_")}}
    forms=[pure.image(f,maps,conic) for f in (d,budget)]
    forms.extend(conic.plus(maps[k],{"":-v}) for k,v in initial.LIMIT.items())
    pivots=[section.impose(f,subs,active,conic) for f in forms]
    zero=section.zero_faces(prepared,subs,active,conic)
    assert not any(pure.image(f,subs,conic) for f in forms)
    data,layout,packing=section.packing(prepared,subs,active,conic)
    out.mkdir()
    blocks=sorted(model["blocks"],key=lambda b:len(b["entries"]))
    report=dict(original_model_sha256=sha,verified_preflight=pre,source_sha256=links,
                status="NO_EXACT_PURE_E8_LIMIT_DATA",original_cones=133002,original_equations=12375,
                omitted_original_cones=sorted(initial.OMIT),radius_placeholder=0,pivots=pivots,
                zero_pivots=zero,packing=packing,stages={},scientific_model_changed=False,
                zero_deficit_feasible=False,accepted_bounds_changed=False)
    start=np.array([float(seed[k]) for k in active])
    for stage in ("interior","closure"):
        folder=out/stage
        folder.mkdir()
        if stage=="interior":
            sol,meta=backend.solve(data,layout,folder,"clarabel",60,200)
            meta=backend.safe_json(meta)
            if not np.isfinite(sol["x"]).all():
                continue
            start=sol["x"]
        else:
            start,meta=fit.fit(data,layout,start,folder,60,5000)
        x={k:Q.from_float(float(v)) for k,v in zip(active,start,strict=True)}
        free={k:conic.value(f,x) for k,f in subs.items()}
        pt={k:conic.value(f,free) for k,f in maps.items()}
        initial.pure_type(pt,Q(0))
        assert not conic.value(d,pt) and not conic.value(budget,pt) and pt[t]==0
        assert all(not conic.value(f,pt) for f in model["equations"])
        failed,counts,witnesses,scalar=repair.inspect(model,blocks,pt,8,census=True)
        report["stages"][stage]=dict(details=meta,failures=witnesses,scalar=scalar)
        if failed:
            print(stage,[b["name"] for b in failed],flush=True)
            continue
        saved=out/"original_point.exact.json"
        conic.write_json(saved,pt)
        again={k:Q(v) for k,v in read(saved).items()}
        assert again==pt and all(not conic.value(f,again) for f in model["equations"])
        fail,recount,_,_=repair.inspect(model,blocks,again,1)
        assert not fail and recount==counts and sum(counts.values())==132999
        report.update(status="EXACT_PURE_E8_RADIUS_INDEPENDENT_LIMIT_DATA",winning_candidate=stage,
                      checked_original_cones=132999,checks=counts,original_point_sha256=gate.file_digest(saved),
                      reloaded_radius_independent_data_checked=True)
        break
    assert fit.pin(files)==links
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
