"""Register the original compact nine-dimensional SDP with exact component trace equations."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
import gc
import os
from pathlib import Path
import sys

import check_compact_nine_strict_witness as witness
from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    out=args.output.resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results directory")
    sys.path.insert(0,str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_nine_traces as trace, compact_wall_flow as flow
    from research.global_formulation import conic,feasibility,solver_gate
    folder=witness.PARENT
    model_path=folder/"model.json"
    key=lambda p: str(Path(p).resolve().relative_to(ROOT))
    parent_sha=solver_gate.file_digest(model_path)
    registry=solver_gate.check_registered_input(parent_sha,folder/"registration/result.json")
    preflight=solver_gate.verify_native(folder/"unitready/input.dat-s",folder/"unitready/solver_ready.json")
    assert preflight["frozen_input_sha256"]==parent_sha
    table_record=ROOT/"results/compact_flow1_input_20261223/result.json"
    tables=witness.read(table_record)["frames"]
    paths=set(registry["bound_artifacts"])
    paths.update(map(key,(model_path,folder/"objective.json",folder/"reference.json",witness.POINT,witness.RESULT,
                          __file__,witness.__file__,fixture.__file__,trace.__file__,flow.__file__,trace.DESCRIPTION,
                          table_record,conic.__file__,feasibility.__file__,solver_gate.__file__)))
    paths.update(("research/global_formulation/compact_distances.py","research/global_formulation/data.py",
                  "research/global_formulation/compact_distances.md","research/global_formulation/compact_wall_flow.md",
                  "research/global_formulation/compact_nine_strict.py","research/global_formulation/compact_nine_strict.md",
                  "scripts/run_compact_distance_model.py","scripts/solve_compact_distance_lp.py",
                  "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py","data/known_examples/bugaenko_compact_h8.json",
                  "research/global_formulation/strengthening.py","scripts/register_global_constraint_change_20261125.py"))
    paths.update(tables[k]["path"] for k in ("D9","E8:1"))
    paths=sorted(paths)
    def bound():
        return {k:solver_gate.file_digest(ROOT/k) for k in paths}
    initial=bound()
    numbering=trace.check_numbering(tables,flow)
    local=trace.local_check(fixture)
    parent=conic.read_model(model_path)
    independent=witness.audit(parent,witness.POINT,witness.read(witness.RESULT),trace,feasibility,conic)
    model=trace.build(parent)
    assert solver_gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    assert initial==bound()
    out.mkdir()
    conic.write_json(out/"parent_point_audit.json",dict(**independent,source_bindings=initial,preflight=preflight))
    conic.write_json(out/"model.json",model)
    assert witness.read(folder/"objective.json")=={}
    conic.write_json(out/"objective.json",{})
    # The exact parent witness has the right support and a positive energy gap.
    # It is an initialization reference for the changed trace equations.
    conic.write_json(out/"reference.json",witness.read(witness.POINT))
    conic.write_json(out/"local_lifts.json",dict(status="EXACT_COMPONENT_TRACE_CONTROLS_PASSED",
                     source_bindings=initial,numbering=numbering,actual_H8=local,preflight=preflight))
    conic.write_json(out/"family.json",dict(family_id="compact_nine_component_traces",
        parameter_domain="All compact hyperbolic Coxeter nine-polytopes under the strict parent lift.",
        uniform_lift_argument=trace.DESCRIPTION,source_references=paths,implementation_modules=paths,
        local_lift_receipt=key(out/"local_lifts.json"),
        moment_registry="Original marked vertex, all 26 features, three component energies and the original frame second moments.",
        rank_conditions_treatment="The component energies are linear traces on the common squares. Rank one is relaxed.",
        independence_status="The independently checked strict parent point violates the new trace identities."))
    added=len(model["equations"])-len(parent["equations"])
    assert added==5
    del model,parent
    gc.collect()
    with open(os.devnull,"w") as quiet,redirect_stdout(quiet):
        register(model_path,out/"model.json",out)
    reg=witness.read(out/"registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"]==parent_sha
    assert initial==bound()
    conic.write_json(out/"result.json",dict(status="EXACT_COMPONENT_TRACE_SDP_REGISTERED",parent_sha256=parent_sha,
                     model_sha256=solver_gate.file_digest(out/"model.json"),added_trace_equalities=added,
                     conditioning_reference_only=True,geometric_review="pending",accepted_bounds_changed=False,
                     violating_parent_witness=independent["point_sha256"],residuals=independent["linear_trace_residuals"]))
    print("Registered",key(out),added,"trace equations",independent["linear_trace_residuals"],flush=True)


if __name__=="__main__":
    main()
