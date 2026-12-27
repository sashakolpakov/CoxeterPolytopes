"""Reweight a mixed projected point onto the pure E8+A1 section and replay the box SDP."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import gc
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read


BASE=ROOT/"results/compact_distance_20261223/n9/sharedWallProjection1sdp"
CHILD=BASE.parent/"conditionalBox1sdp"
SOURCE=BASE/"angleRepair1"
MASS="flow_E8_1_wall_256_1_mass"
RADIUS="strict_cosh_squared_radius"
LABELS=("shared_wall_D9_6_label4_mass","shared_wall_D9_6_label5_mass")
NEUTRAL={"short_half_total","isolated_total","path_none_1_8",RADIUS}


def seed_section(names,maps,source,conic):
    m=source["N_E8"]
    assert 0<m<1 and source["N_A1"]==source[MASS]==m
    d=m-source["E_E8"]-source["E_A1"]
    assert d>0
    chosen={}
    fixed={}
    for key in names:
        row=maps[key]
        assert set(row)-{""}=={key} and row[key]!=0
        negative_type="D9" in key or "B9" in key
        if negative_type:
            target=Q(0)
        elif key==RADIUS:
            target=Q(ceil(max(2*m/d,source[key]/m)))
        else:
            assert "E8" in key or "A1" in key or key in NEUTRAL,key
            target=source[key]/m
        chosen[key]=(target-row.get("",Q(0)))/row[key]
        if negative_type or key==MASS:
            fixed[key]=chosen[key]
    # The selected mass and all angular states must be independent of free E8 values.
    special={k:Q(0) for k in maps if k.startswith("law_")}
    assert len(special)==2400
    special.update({**dict.fromkeys(LABELS,Q(0)),"N_A1":Q(1),"N_E8":Q(1),"N_D9":Q(0),"N_B9":Q(0)})
    for key,target in special.items():
        if set(maps[key])-set(fixed)-{""}:
            raise ValueError(f"Extra pure-section relation required by {key}: {maps[key]}")
        assert conic.value(maps[key],fixed)==target,key
    return chosen,fixed


def original_test(free,maps,model,blocks,recovery,conic):
    point={name:conic.value(row,free) for name,row in maps.items()}
    assert point["N_A1"]==point["N_E8"]==1 and point["N_D9"]==point["N_B9"]==0
    assert point[MASS]==1 and all(point[name]==0 for name in LABELS)
    assert all(value==0 for name,value in point.items() if name.startswith("law_"))
    boxes=[b for b in model["blocks"] if b["name"].startswith("conditional_box_")]
    assert len(boxes)==392
    assert all(conic.value(entry,point)==0 for b in boxes for row in b["entries"] for entry in row)
    assert set(point)==set(model["variables"])
    assert all(conic.value(row,point)==0 for row in model["equations"])
    failed,methods,witnesses,scalar=recovery.inspect(model,blocks,point,8,census=True)
    out=dict(methods=methods,first_failures=witnesses,scalar=scalar,box_zero_matrices=len(boxes),
             equations=len(model["equations"]),original_total_cones=len(blocks),
             radius=point[RADIUS],deficit=1-point["E_E8"]-point["E_A1"])
    if not failed:
        assert sum(methods.values())==len(blocks) and out["deficit"]>0
        out["status"]="EXACT_ORIGINAL_SDP_FEASIBLE"
        return point,out
    out["status"]="CANDIDATE_REJECTED_BY_EXACT_ORIGINAL_ROWS"
    return None,out


def fit_section(names,seed,fixed,data,layout,out,seconds,iterations,fit):
    import numpy as np
    active=[i for i,k in enumerate(names) if k not in fixed]
    ifixed=[i for i,k in enumerate(names) if k in fixed]
    assert len(active)+len(ifixed)==len(names)==len(data["c"])
    assert not np.any(data["c"])
    A=data["A"]
    offset=np.array([float(fixed[names[i]]) for i in ifixed])
    reduced=dict(A=A[:,active].tocsr(),b=data["b"]-A[:,ifixed]@offset,c=np.zeros(len(active)))
    origin=np.array([float(seed[names[i]]) for i in active])
    x,report=fit.fit(reduced,layout,origin,out,seconds,iterations)
    # Anchor numerical increments at the exact seed so unchanged coordinates stay exact.
    increment={names[i]:Q.from_float(float(v))-Q.from_float(float(base))
               for i,v,base in zip(active,x,origin,strict=True)}
    return {k:v+increment.get(k,Q(0)) for k,v in seed.items()},report


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with the shared lock")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic,solver_gate as gate
    import fit_compact_cone_distance as fit
    import repair_compact_native_active_faces as recovery
    pars=ArgumentParser(description=__doc__)
    pars.add_argument("--output",default="pureE8Section1")
    pars.add_argument("--fit-seconds",type=int,default=240)
    pars.add_argument("--iterations",type=int,default=750)
    args=pars.parse_args()
    assert 0<=args.fit_seconds<=450 and 1<=args.iterations<=2000 and Path(args.output).name==args.output
    out=CHILD/args.output
    assert not out.exists()
    ready=BASE/"ready1"
    preflight,data,layout,sources=fit.inputs(BASE,ready,BASE/"encoding1")
    child_sha=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(child_sha,CHILD/"registration/result.json")
    reg=read(CHILD/"result.json")
    assert reg["model_sha256"]==child_sha and reg["parent_sha256"]==preflight["frozen_input_sha256"]
    assert reg["added_cones"]==392 and reg["added_variables"]==reg["added_equations"]==0
    saved=read(SOURCE/"result.json")
    pointfile=SOURCE/"original_point.exact.json"
    assert saved["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and saved["original_point_sha256"]==gate.file_digest(pointfile)
    assert saved["verified_preflight"]==preflight
    source={k:Q(v) for k,v in read(pointfile).items()}
    sources.extend([Path(__file__).resolve(),pointfile,SOURCE/"result.json",CHILD/"model.json",
                    CHILD/"registration/result.json",CHILD/"result.json",
                    ROOT/"research/global_formulation/compact_pure_e8_section.md"])
    child_preflight=None
    if (CHILD/"ready1/solver_ready.json").exists():
        child_preflight=gate.verify_native(CHILD/"ready1/input.dat-s",CHILD/"ready1/solver_ready.json")
        assert child_preflight["frozen_input_sha256"]==child_sha
        sources.append(CHILD/"ready1/solver_ready.json")
    pins=fit.pin(sources)
    names=recovery.variable_order(ready/"equilibrated.exact.json")
    maps={k:{j:Q(c) for j,c in r.items()} for k,r in read(ready/"equilibrated_substitutions.exact.json").items()}
    assert set(maps)==set(source) and len(names)==len(set(names))==data["A"].shape[1]
    seed,fixed=seed_section(names,maps,source,conic)
    mix=source[MASS]
    del source
    model=conic.read_model(CHILD/"model.json")
    assert len(model["variables"])==reg["variables"] and len(model["blocks"])==reg["cones"]
    assert len(model["equations"])==reg["equations"]
    blocks=sorted(model["blocks"],key=lambda b:len(b["entries"]))
    out.mkdir()
    winner,first=original_test(seed,maps,model,blocks,recovery,conic)
    stages={"normalized_E8":first}
    search=None
    label="normalized_E8" if winner is not None else None
    if winner is None and args.fit_seconds:
        moved,search=fit_section(names,seed,fixed,data,layout,out,args.fit_seconds,args.iterations,fit)
        for tag,alpha in (("fitted",Q(1)),("interior_segment",Q(999,1000)),("extrapolated",Q(1001,1000))):
            trial={k:v+alpha*(moved[k]-v) for k,v in seed.items()}
            winner,stages[tag]=original_test(trial,maps,model,blocks,recovery,conic)
            if winner is not None:
                label=tag
                break
    del data,layout
    gc.collect()
    result=dict(status="PURE_E8_CANDIDATES_UNDECIDED",source_mass=mix,source_point_sha256=saved["original_point_sha256"],
                parent_verified_preflight=preflight,original_model_sha256=child_sha,source_sha256=pins,
                conditioned_variables=len(names),fixed_conditioned_variables=len(fixed),exact_tests=stages,
                search=search,scientific_model_changed=False,accepted_bounds_changed=False)
    if child_preflight is not None:
        result["verified_preflight"]=child_preflight
    if winner is not None:
        target=out/"original_point.exact.json"
        conic.write_json(target,winner)
        reloaded={k:Q(v) for k,v in read(target).items()}
        assert reloaded==winner
        failed,methods,_,_=recovery.inspect(model,blocks,reloaded,1)
        assert not failed and methods==stages[label]["methods"]
        result.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",winning_candidate=label,
                      original_point_sha256=gate.file_digest(target),checks=methods,
                      original_equations=len(model["equations"]),original_cones=len(blocks))
    assert pins==fit.pin(sources)
    conic.write_json(out/"result.json",result)
    print(result["status"],result.get("winning_candidate"),flush=True)


if __name__=="__main__":
    main()
