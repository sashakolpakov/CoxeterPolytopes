"""Register both fixed-centre SDP branches together and test original witnesses."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
import gc
from itertools import combinations
import os
from pathlib import Path
import sys

from register_compact_nine_partitions import controls as partition_controls
from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT, inherited_lock
from solve_compact_nine_frame_gap import read


def evaluate(problem, point, conic, feasibility):
    if set(point)!=set(problem["variables"]):
        raise ValueError("Wrong original witness coordinate set")
    failed, examples = Counter(),[]
    def flag(kind,name,reason):
        failed[kind]+=1
        if len(examples)<10:
            examples.append(dict(kind=kind,name=name,exact_failure=str(reason)))
    for k,row in zip(problem["metadata"]["equality_labels"],problem["equations"],strict=True):
        residual=conic.value(row,point)
        if residual:
            flag("equality",k,residual)
    for b in problem["blocks"]:
        M=b["entries"]
        if len(M)==1:
            val=conic.value(M[0][0],point)
            if val<0:
                flag("scalar",b["name"],val)
        else:
            try:
                feasibility.bareiss_psd([[conic.value(q,point) for q in row] for row in M])
            except ValueError as error:
                flag("PSD",b["name"],error)
    return dict(exact_original_feasible=not failed,failures=dict(failed),examples=examples,
                original_cones=len(problem["blocks"]),original_equations=len(problem["equations"]),
                point_sha256=conic.digest_bytes(conic.canonical(point)))


def scalar_segment(problem, a, b, conic):
    """Clip the full exact scalar/equality system on (1-t)a+t b."""
    l,r=Q(0),Q(1)
    def keep(A,B):
        nonlocal l,r
        d=B-A
        if d>0:
            l=max(l,-A/d)
        elif d<0:
            r=min(r,-A/d)
        elif A<0:
            l,r=Q(1),Q(0)
    for i,row in enumerate(problem["equations"]):
        A,B=conic.value(row,a),conic.value(row,b)
        if A or B:
            keep(A,B)
            keep(-A,-B)
        if l>r:
            return l,r,problem["metadata"]["equality_labels"][i]
    for block in problem["blocks"]:
        for i,row in enumerate(block["entries"]):
            form=row[i]
            keep(conic.value(form,a),conic.value(form,b))
            if l>r:
                return l,r,block["name"]
    return l,r,None


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--extra-point",type=Path,action="append",default=[])
    args=parser.parse_args()
    base=ROOT/"results/compact_distance_20261223/n9"
    dst=args.output.resolve()
    if dst.parent!=base or dst.exists() or len(args.extra_point)>2:
        raise ValueError("Use a fresh compact n9 output and at most two extra points per batch")
    sys.path.insert(0,str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_nine_polygon_union as union, compact_polygon_heights as poly
    from research.global_formulation import compact_flow_partitions as parts, compact_wall_flow as flow
    from research.global_formulation import conic,feasibility,solver_gate as gate
    common,old,new=(base/x for x in ("flow1sdp","poly1sdp","partition2sdp"))
    key=lambda p:str(Path(p).resolve().relative_to(ROOT))
    regs={p:gate.check_registered_input(gate.file_digest(p/"model.json"),p/"registration/result.json")
          for p in (common,old,new)}
    preflight=gate.verify_native(new/"ready/input.dat-s",new/"ready/solver_ready.json")
    assert preflight["frozen_input_sha256"]==gate.file_digest(new/"model.json")
    oldpath=ROOT/"results/compact_prcvpoly1sdpn9x1_data_20261223.json"
    mixedpath=new/"repair1/original_feasible_point.exact.json"
    mixedcheck=new/"repair1/registered_model_recovery.json"
    purepath=new/"pure1/D9/original_point.exact.json"
    purecheck=new/"pure1/result.json"
    pure_rows=new/"pure1/D9/branch_equations.exact.json"
    tables=ROOT/"results/compact_flow1_input_20261223/result.json"
    refs=set().union(*(r["bound_artifacts"].keys() for r in regs.values()))
    for p in (common,old,new):
        refs.update(key(p/f) for f in ("model.json","family.json","local_lifts.json","registration/result.json"))
    sources=(__file__,union.__file__,ROOT/union.DESCRIPTION,parts.__file__,flow.__file__,poly.__file__,
             conic.__file__,feasibility.__file__,gate.__file__,fixture.__file__,mixedpath,mixedcheck,
             purepath,purecheck,pure_rows,oldpath,tables,new/"ready/solver_ready.json",new/"objective.json",
             ROOT/"scripts/register_compact_nine_partitions.py",ROOT/"scripts/run_compact_distance_model.py",
             ROOT/"scripts/solve_compact_nine_frame_gap.py",ROOT/"scripts/solve_compact_distance_lp.py")
    refs.update(map(key,sources))
    for path in args.extra_point:
        if not path.resolve().is_relative_to(ROOT/"results"):
            raise ValueError("Use a retained compact candidate")
        refs.add(key(path))
    def bind():
        return {k:gate.file_digest(ROOT/k) for k in sorted(refs)}
    before=bind()
    # Re-exercise both additions at the same measured H8 maxima.
    h8={}
    h8["partitions"]=partition_controls(fixture,flow,parts,conic,read(tables)["controls"])
    h8["polygons"]=poly.controls(fixture,conic,True)
    h8["contact_budgets"]=poly.cap.controls(fixture,conic,True)
    assert {q["vertex"] for q in h8["polygons"]}=={int(k) for k in h8["partitions"]}=={32,33}
    primary=conic.read_model(new/"model.json")
    P=conic.read_model(old/"model.json")
    F=conic.read_model(common/"model.json")
    model,stats=union.build(F,P,primary)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    assert read(new/"objective.json")=={}
    oldrecord=read(oldpath)
    assert oldrecord["status"]=="RATIONAL_OPTIMUM_ATTAINED" and oldrecord["model"]==gate.file_digest(old/"model.json")
    A={k:Q(v) for k,v in oldrecord["point"].items()}
    check=evaluate(P,A,conic,feasibility)
    assert check["exact_original_feasible"] and check["point_sha256"]==oldrecord["candidate_sha256"]
    old_gap=1-sum(v for k,v in A.items() if k.startswith("E_"))
    assert A["flow_A9_mass"]==1 and old_gap>0
    A[union.RADIUS]=1/old_gap
    def point(path):
        return {k:Q(v) for k,v in read(path).items()}
    B=point(mixedpath)
    now=read(mixedcheck)
    verify=evaluate(primary,B,conic,feasibility)
    assert now["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and verify["exact_original_feasible"]
    assert verify["point_sha256"]==now["point_sha256"]
    D=point(purepath)
    pure=evaluate(primary,D,conic,feasibility)
    assert pure["exact_original_feasible"] and D["flow_D9_mass"]==1
    assert all(not conic.value({k:Q(v) for k,v in row.items()},D) for row in read(pure_rows).values())
    candidates={"polygon_A9":A,"partition_mixed":B,"partition_D9":D}
    candidates.update({f"extra_{i}":point(p) for i,p in enumerate(args.extra_point)})
    traces={k:evaluate(model,v,conic,feasibility) for k,v in candidates.items()}
    dst.mkdir()
    witness=None
    if any(c["exact_original_feasible"] for c in traces.values()):
        name=next(k for k,c in traces.items() if c["exact_original_feasible"])
        witness=candidates[name]
    segments={}
    if witness is None:
        # Search exact mixtures. An eliminated frame in the old optimum is
        # restricted to t=0 or t=1 by the new support equations as appropriate.
        for a,b in combinations(candidates,2):
            l,r,obstruction=scalar_segment(model,candidates[a],candidates[b],conic)
            rec=dict(interval=[l,r],empty=l>r,first_empty_at=obstruction)
            segments[a+"+"+b]=rec
            if l>r:
                continue
            for t in dict.fromkeys(((l+r)/2,l,r)):
                if t in (0,1):
                    continue
                trial={k:(1-t)*v+t*candidates[b][k] for k,v in candidates[a].items()}
                data=evaluate(model,trial,conic,feasibility)
                rec.setdefault("trial_checks",[]).append(dict(t=t,**data))
                if data["exact_original_feasible"]:
                    witness=trial
                    break
            if witness is not None:
                break
    if witness is not None:
        conic.write_json(dst/"original_feasible_point.exact.json",witness)
    conic.write_json(dst/"witness_audit.json",dict(original_polygon_replay=check,original_partition_replay=verify,
                     original_single_frame_replay=pure,union_checks=traces,segment_checks=segments,
                     union_feasible_witness_found=witness is not None,accepted_bounds_changed=False))
    conic.write_json(dst/"reference.json",B if witness is None else witness)
    conic.write_json(dst/"objective.json",{})
    conic.write_json(dst/"model.json",model)
    conic.write_json(dst/"local_lifts.json",dict(status="POLYGON_PARTITION_SHARED_H8_CONTROLS_PASSED",
                     source_bindings=before,h8=h8,literal_retention=stats))
    conic.write_json(dst/"family.json",dict(family_id="compact_nine_polygon_partition_union",
        parameter_domain="All compact Coxeter nine-polytopes, with one normalized near-diameter centre and a farthest vertex.",
        uniform_lift_argument=union.DESCRIPTION,source_references=sorted(refs),implementation_modules=sorted(refs),
        local_lift_receipt=key(dst/"local_lifts.json"),moment_registry="The complete shared flow moment registry and its strict-radius extension.",
        rank_conditions_treatment="Both parents' semidefinite moment conditions remain and their rank-one restrictions stay relaxed.",
        independence_status="Both literal parent arrays have been checked and the original feasible witnesses tested on their union."))
    del model,P,F,primary
    gc.collect()
    with open(os.devnull,"w") as quiet,redirect_stdout(quiet):
        register(new/"model.json",dst/"model.json",dst)
    registered=read(dst/"registration/result.json")
    assert registered["all_parent_constraints_retained"] and before==bind()
    conic.write_json(dst/"result.json",dict(status="POLYGON_PARTITION_UNION_REGISTERED",new_model_sha256=gate.file_digest(dst/"model.json"),
                     hull_witness_found=witness is not None,accepted_bounds_changed=False,geometric_review="pending",**stats))
    print("Registered",stats,"failures",{k:v["failures"] for k,v in traces.items()},
          "exact union witness",witness is not None,flush=True)


if __name__=="__main__":
    main()
