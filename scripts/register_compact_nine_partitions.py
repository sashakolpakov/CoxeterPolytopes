"""Register the joint second moments of every wall partition at the two survivors."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
import gc
import os
from pathlib import Path
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT, inherited_lock
from solve_compact_nine_frame_gap import read


def controls(fixture, flow, ext, conic, inputs):
    calibration = fixture.radius(fixture.example())
    result = {}
    for index, record in inputs.items():
        assert fixture.encode(calibration,int(index)) == record["input"]
        h = [Q(2*int(k)+1, 2*(1<<36)) for k in record["input"].split()[28:36]]
        source = flow.Model(8)
        # The added forms depend only on heights and on the actual closing
        # groups. The parent's stored flow control separately tests tangents.
        projection = flow.frame(source,"H8",record,True,(h,[Q(0)]*8))
        parent = source.export(1)
        added = ext.forms_for_frame(parent,"H8",8)
        check = conic.check_point(conic.model(parent["variables"],added),projection["point"])
        assert sum(len(b["entries"])>1 for b in added) == 8
        result[index] = dict(point=check["candidate_sha256"], cones=len(added), edge_partitions=8)
    assert set(result) == {"32","33"}
    return result


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--parent", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    sys.path.insert(0,str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_flow_partitions as ext, compact_wall_flow as flow, conic, solver_gate as gate
    base = ROOT/"results/compact_distance_20261223/n9"
    src, dst = ((ROOT/p).resolve() for p in (args.parent,args.output))
    if src.parent != base or dst.parent != base or dst.exists():
        raise ValueError("Use a registered compact dimension-nine input and a fresh output")
    def key(p):
        return str((ROOT/p).resolve().relative_to(ROOT))
    parent_record = gate.check_registered_input(gate.file_digest(src/"model.json"),src/"registration/result.json")
    strict = base/"strict1sdp"
    data = ROOT/"results/compact_flow1_input_20261223/result.json"
    tables = read(data)
    refs = set(parent_record["bound_artifacts"]) | {key(p) for p in (
        __file__, ext.__file__, ext.DESCRIPTION, flow.__file__, flow.DESCRIPTION, fixture.__file__,
        "research/global_formulation/compact_nine_strict.py", "scripts/run_compact_distance_model.py",
        "scripts/register_global_constraint_change_20261125.py", "research/global_formulation/strengthening.py",
        "scripts/solve_compact_distance_lp.py","scripts/solve_compact_nine_frame_gap.py",
        conic.__file__,gate.__file__,strict/"registration/result.json",src/"model.json",
        src/"reference.json", src/"objective.json",src/"registration/result.json",data,
        "data/known_examples/bugaenko_compact_h8.json",
        *[r["path"] for r in tables["controls"].values()])}
    def bindings():
        return {p:gate.file_digest(ROOT/p) for p in sorted(refs)}
    pins = bindings()
    checks = controls(fixture,flow,ext,conic,tables["controls"])
    problem = conic.read_model(src/"model.json")
    model, added = ext.build(problem)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"] == 26
    assert len([b for b in added if len(b["entries"])>1]) == 18
    refs_order = [len(b["entries"]) for b in added if len(b["entries"])>1]
    stats = dict(original_equations=len(model["equations"]), original_cones=len(model["blocks"]),
                 new_scalar_cones=len(added)-18,new_psd_orders=refs_order)
    dst.mkdir()
    conic.write_json(dst/"model.json",model)
    for name in ("objective","reference"):
        conic.write_json(dst/(name+".json"),read(src/(name+".json")))
    del model, problem
    gc.collect()
    conic.write_json(dst/"local_lifts.json",dict(status="H8_EDGE_PARTITIONS_PASSED",h8=checks,
                     source_bindings=pins,geometric_review="pending",**stats))
    conic.write_json(dst/"family.json",dict(family_id="compact_nine_partition_height_moments",
        parameter_domain="All compact hyperbolic Coxeter chambers in dimension nine.",
        uniform_lift_argument=ext.DESCRIPTION,source_references=sorted(refs),implementation_modules=sorted(refs),
        local_lift_receipt=key(dst/"local_lifts.json"),moment_registry="All parent moments, with the existing edge-cell masses, first moments and common height second moments.",
        rank_conditions_treatment="The partition Gram of an actual point is an outer product. Averaging preserves PSD.",
        independence_status="The parent and geometric hypotheses are retained. Independent source review is pending."))
    with open(os.devnull,"w") as quiet, redirect_stdout(quiet):
        register(src/"model.json",dst/"model.json",dst)
    assert read(dst/"registration/result.json")["all_parent_constraints_retained"] and pins == bindings()
    conic.write_json(dst/"result.json",dict(status="PARTITION_MODEL_REGISTERED",model_sha256=gate.file_digest(dst/"model.json"),
                     accepted_bounds_changed=False,**stats))
    print(stats,flush=True)


if __name__ == "__main__":
    main()
