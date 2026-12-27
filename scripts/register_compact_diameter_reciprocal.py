"""Register pairwise reciprocal diameter moments against a frozen joint or projected endpoint parent."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
import gc
import json
import os
from pathlib import Path
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--parent",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    src,out=((ROOT/k).resolve() for k in (args.parent,args.output))
    base=ROOT/"results/compact_distance_20261223/n9"
    if src.parent!=base or out.parent!=base or out.exists():
        raise ValueError("Use a registered diameter parent and a fresh H9 model directory")
    sys.path.insert(0,str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_diameter_reciprocal as ext,conic,solver_gate as gate
    def key(p):return str((ROOT/p).resolve().relative_to(ROOT))
    def read(p):return json.loads(p.read_bytes())
    parent_hash=gate.file_digest(src/"model.json")
    reg=gate.check_registered_input(parent_hash,src/"registration/result.json")
    sources=set(reg["bound_artifacts"]) | {key(p) for p in (
        __file__,ext.__file__,ext.DESCRIPTION,fixture.__file__,conic.__file__,gate.__file__,
        src/"model.json",src/"reference.json",src/"objective.json",src/"registration/result.json",
        "research/global_formulation/compact_diameter_pair.py","research/global_formulation/compact_diameter_pair.md",
        "research/global_formulation/compact_nine_strict.py","scripts/run_compact_distance_model.py",
        "scripts/register_global_constraint_change_20261125.py","scripts/solve_compact_distance_lp.py",
        "research/global_formulation/strengthening.py","scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "data/known_examples/bugaenko_compact_h8.json")}
    def bind():return {p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    pins=bind()
    local=ext.controls(fixture)
    old=conic.read_model(src/"model.json")
    model,stats=ext.build(old)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    assert model["blocks"][:len(old["blocks"])]==old["blocks"] and model["equations"][:-1]==old["equations"]
    reference=read(src/"reference.json")
    assert set(reference)==set(old["variables"]) and read(src/"objective.json")=={}
    reference.update({k:0 for k in model["variables"] if k not in reference})
    out.mkdir()
    conic.write_json(out/"model.json",model)
    conic.write_json(out/"reference.json",reference)
    conic.write_json(out/"objective.json",{})
    del old,model,reference
    gc.collect()
    assert bind()==pins
    conic.write_json(out/"local_lifts.json",dict(status="RECIPROCAL_DIAMETER_CONTROL_PASSED",actual_h8=local,
                     source_bindings=pins,geometric_review="pending",**stats))
    conic.write_json(out/"family.json",dict(family_id="compact_nine_reciprocal_diameter",
          parameter_domain="All compact hyperbolic Coxeter nine-polytopes under the two-endpoint parent lift.",
          uniform_lift_argument=ext.DESCRIPTION,source_references=sorted(sources),implementation_modules=sorted(sources),
          local_lift_receipt=key(out/"local_lifts.json"),moment_registry="Parent measures plus two reciprocal diameter moments at each pair occupation.",
          rank_conditions_treatment="The actual two reciprocal moment matrices per occupation are rank one; the model admits their PSD averages.",
          independence_status="The parent squared-cosh coordinate now equals the sum of the squared-cosh moments of the endpoint pairs. Geometric review pending."))
    with open(os.devnull,"w") as quiet,redirect_stdout(quiet):
        register(src/"model.json",out/"model.json",out)
    assert read(out/"registration/result.json")["all_parent_constraints_retained"] and bind()==pins
    conic.write_json(out/"result.json",dict(status="RECIPROCAL_DIAMETER_REGISTERED",parent_sha256=parent_hash,
                     model_sha256=gate.file_digest(out/"model.json"),accepted_bounds_changed=False,**stats))
    print(stats,flush=True)


if __name__=="__main__":main()
