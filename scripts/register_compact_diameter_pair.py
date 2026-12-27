"""Register a complete two-endpoint compact H9 SDP on an existing endpoint-compatible parent."""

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
    src,out=((ROOT/p).resolve() for p in (args.parent,args.output))
    base=ROOT/"results/compact_distance_20261223/n9"
    if src.parent!=base or out.parent!=base or out.exists():
        raise ValueError("Use a registered H9 parent and a fresh H9 output folder")
    sys.path.insert(0,str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_diameter_pair as pair, conic, solver_gate as gate
    from research.global_formulation import compact_nine_traces as trace, compact_wall_flow as flow
    def key(p):
        return str((ROOT/p).resolve().relative_to(ROOT))
    def read(p):
        return json.loads(p.read_bytes())
    parent_hash=gate.file_digest(src/"model.json")
    reg=gate.check_registered_input(parent_hash,src/"registration/result.json")
    sources=set(reg["bound_artifacts"]) | {key(p) for p in (
        __file__,pair.__file__,pair.DESCRIPTION,fixture.__file__,trace.__file__,flow.__file__,
        src/"model.json",src/"reference.json",src/"objective.json",src/"registration/result.json",
        conic.__file__,gate.__file__,"research/global_formulation/compact_angular_contact_balance.md",
        "research/global_formulation/compact_walls/projections.md","research/global_formulation/compact_nine_strict.md",
        "research/global_formulation/compact_nine_strict.py","research/global_formulation/compact_distances.py",
        "data/known_examples/bugaenko_compact_h8.json","scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "scripts/solve_compact_distance_lp.py","scripts/run_compact_distance_model.py",
        "scripts/register_global_constraint_change_20261125.py","research/global_formulation/strengthening.py")}
    def bind():
        return {p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    pins=bind()
    local=pair.controls(fixture)
    print("Verified the diameter and the generated rows at both H8 endpoints.",flush=True)
    problem=conic.read_model(src/"model.json")
    model,stats=pair.build(problem)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    assert model["blocks"][:len(problem["blocks"])]==problem["blocks"]
    assert model["equations"][:len(problem["equations"])]==problem["equations"]
    reference=read(src/"reference.json")
    assert set(reference)==set(problem["variables"]) and read(src/"objective.json")=={}
    reference.update({k:0 for k in model["variables"] if k not in reference})
    out.mkdir()
    conic.write_json(out/"model.json",model)
    conic.write_json(out/"objective.json",{})
    conic.write_json(out/"reference.json",reference)
    del model,problem,reference
    gc.collect()
    assert bind()==pins
    conic.write_json(out/"local_lifts.json",dict(status="BOTH_ACTUAL_DIAMETER_ENDPOINTS_PASSED",
                     source_bindings=pins,actual_h8=local,geometric_review="pending",**stats))
    conic.write_json(out/"family.json",dict(family_id="compact_nine_diameter_pair",
          parameter_domain="All compact hyperbolic Coxeter nine-polytopes under the two-surviving-type diameter-endpoint argument.",
          uniform_lift_argument=pair.DESCRIPTION,source_references=sorted(sources),implementation_modules=sorted(sources),
          local_lift_receipt=key(out/"local_lifts.json"),
          moment_registry="All original moments and the full bounded second moments of both endpoint heights, inverse diameter cosine and cross wall Gram, one joint occupation per unordered pair of types.",
          rank_conditions_treatment="A true oriented observation has one rank-one joint matrix. The model averages both orientations and permits general PSD second moments.",
          independence_status="New two-endpoint cross equations and facet-angle alternatives, with geometric review pending."))
    with open(os.devnull,"w") as silent,redirect_stdout(silent):
        register(src/"model.json",out/"model.json",out)
    receipt=read(out/"registration/result.json")
    assert receipt["all_parent_constraints_retained"] and receipt["parent_input_sha256"]==parent_hash and bind()==pins
    conic.write_json(out/"result.json",dict(status="DIAMETER_PAIR_MODEL_REGISTERED",
                     parent_sha256=parent_hash,model_sha256=gate.file_digest(out/"model.json"),
                     conditioning_reference_only=True,accepted_bounds_changed=False,**stats))
    print(stats,flush=True)


if __name__=="__main__":
    main()
