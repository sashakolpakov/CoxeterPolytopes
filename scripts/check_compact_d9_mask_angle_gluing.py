"""Separate the saved D9 point and check an exact repair by reallocating joint-law tables."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(200000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation import compact_d9_mask_angle_gluing as glue
    base=ROOT/"results/compact_distance_20261223/n9/vinberglinks1sdp"
    src=base/"constant2"
    out=(ROOT/args.output).resolve()
    if out.exists() or out.parent!=base:
        raise ValueError("Use a new result directory under vinberglinks1sdp")
    read=lambda path:json.loads(path.read_bytes())
    old_receipt=read(src/"result.json")
    assert old_receipt["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE_AT_CONSTANT_DIAMETER"
    files={Path(__file__).resolve(),Path(glue.__file__).resolve(),Path(conic.__file__).resolve(),
           Path(gate.__file__).resolve(),ROOT/"scripts/solve_compact_distance_lp.py",
           base/"model.json",base/"registration/result.json",
           src/"result.json",src/"original_point.exact.json",src/"original_check.json",
           ROOT/"research/global_formulation/compact_d9_mask_angle_gluing.md",
           ROOT/"research/global_formulation/compact_d9_opening_rows.md",
           ROOT/"research/global_formulation/compact_joint_angles.md"}
    def pins():
        return {str(path.relative_to(ROOT)):gate.file_digest(path) for path in sorted(files)}
    before=pins()
    model_digest=gate.file_digest(base/"model.json")
    gate.check_registered_input(model_digest,base/"registration/result.json")
    assert old_receipt["source_bindings"][str((base/"model.json").relative_to(ROOT))]==model_digest
    model=conic.read_model(base/"model.json")
    old={name:Q(q) for name,q in read(src/"original_point.exact.json").items()}
    previous=read(src/"original_check.json")
    assert set(old)==set(model["variables"])
    assert previous["positive_semidefinite"] and previous["candidate_sha256"]==old_receipt["point_sha256"]
    assert previous["candidate_sha256"]==conic.digest_bytes(conic.canonical(old))
    assert previous["equalities_checked"]==len(model["equations"])==old_receipt["original_equations"]
    assert len(previous["blocks"])==len(model["blocks"])==old_receipt["original_cones"]
    for checked,block in zip(previous["blocks"],model["blocks"],strict=True):
        assert checked["name"]==block["name"] and checked["order"]==len(block["entries"])
    del previous
    point=old.copy()
    for i,target in ((0,"right"),(1,"left"),(2,"left")):
        for a,b in product(range(5),repeat=2):
            def entry(state):
                return f"law_D9_{i}_{i+2}_{state}_{a}_{b}"
            merged=Q(0)
            for state in ("left","right","2","3","4","5","6","tail"):
                key=entry(state)
                merged+=point[key]
                point[key]=Q(0)
            point[entry(target)]=merged
    changed={k for k in point if point[k]!=old[k]}
    equations,inequalities=glue.rows()
    def new_rows(table):
        return {name:conic.value(row,table) for name,row in (equations|inequalities).items()}
    old_values=new_rows(old)
    new_values=new_rows(point)
    assert all(old_values[k]<0 for k in inequalities)
    assert all(new_values[k]>=0 for k in inequalities) and all(new_values[k]==0 for k in equations)
    controls=glue.controls()
    errors=[i for i,eq in enumerate(model["equations"]) if conic.value(eq,point)]
    failures=[]
    changed_cones=0
    for block in model["blocks"]:
        if any(not changed.isdisjoint(entry) for row in block["entries"] for entry in row):
            changed_cones+=1
            matrix=[[conic.value(entry,point) for entry in row] for row in block["entries"]]
            try:
                conic.psd_pivots(matrix)
            except ValueError as error:
                failures.append((block["name"],str(error)))
    assert before==pins()
    out.mkdir()
    result=dict(status="D9_JOINT_MASK_SCALAR_REPAIR_FAILED",source_bindings=before,
                controls=controls,original_slacks=old_values,proposed_slacks=new_values,
                original_equalities_tested=len(model["equations"]),failed_original_equalities=errors,
                affected_cones_recomputed=changed_cones,failed_original_cones=failures,
                unchanged_cones_inherited=len(model["blocks"])-changed_cones,
                variables_changed=len(changed),original_point_sha256=old_receipt["point_sha256"],
                accepted_bounds_changed=False)
    if not errors and not failures:
        conic.write_json(out/"original_point.exact.json",point)
        recovered={k:Q(v) for k,v in read(out/"original_point.exact.json").items()}
        assert recovered==point
        result.update(status="EXACT_D9_JOINT_MASK_SCALAR_AND_MARGINAL_REPAIR",
                      point_sha256=conic.digest_bytes(conic.canonical(recovered)))
    conic.write_json(out/"result.json",result)
    print(result["status"],"changed cones",changed_cones,"errors",len(errors),len(failures),flush=True)


if __name__=="__main__":
    main()
