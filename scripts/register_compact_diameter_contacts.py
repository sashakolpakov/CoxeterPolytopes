"""Register the weighted remote-frame contact inequalities and measure the old D9 point."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
import gc
import json
import os
from pathlib import Path
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT, inherited_lock


def read(path):
    return json.loads(path.read_bytes())


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(100000)
    parser = ArgumentParser(description=__doc__)
    for arg in ("parent", "point", "output"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    src, path, out = ((ROOT/p).resolve() for p in (args.parent, args.point, args.output))
    base = ROOT/"results/compact_distance_20261223/n9"
    if src.parent != base or out.parent != base or not path.is_relative_to(src) or out.exists():
        raise ValueError("Use the registered full H9 union, its complete checked point, and a fresh output")
    sys.path.insert(0, str(ROOT))
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_diameter_contacts as ext, conic, solver_gate as gate

    def key(p):
        return str((ROOT/p).resolve().relative_to(ROOT))

    registered = gate.check_registered_input(gate.file_digest(src/"model.json"), src/"registration/result.json")
    record = read(src/"result.json")
    assert record["status"] == "DIAMETER_RETAINED_UNION_REGISTERED" and record["both_original_arrays_reconstructed"]
    proof = path.parent/"result.json"
    witness = read(proof)
    assert witness["status"] == "EXACT_ORIGINAL_DIAMETER_RETAINED_SDP_FEASIBLE"
    assert witness["source_bindings"][key(src/"model.json")] == gate.file_digest(src/"model.json")
    source = set(registered["bound_artifacts"]) | set(witness["source_bindings"])
    source.update(key(p) for p in (
        __file__, ext.__file__, ext.DESCRIPTION, conic.__file__, gate.__file__, fixture.__file__, path, proof,
        src/"model.json", src/"registration/result.json", src/"objective.json", src/"reference.json",
        src/"result.json", src/"local_lifts.json", "research/global_formulation/compact_diameter_pair.py",
        "research/global_formulation/compact_diameter_pair.md", "research/global_formulation/compact_nine_traces.py",
        "research/global_formulation/compact_diameter_retained_union.md",
        "research/global_formulation/compact_d9_retained.md", "research/global_formulation/compact_d9_opening_rows.md",
        "research/global_formulation/compact_e8_opening_rows.md", "research/global_formulation/compact_walls/joint_returns.md",
        "research/global_formulation/compact_height_certificates.md", "scripts/run_compact_distance_model.py",
        "scripts/register_global_constraint_change_20261125.py", "scripts/solve_compact_distance_lp.py",
        "research/global_formulation/strengthening.py", "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "data/known_examples/bugaenko_compact_h8.json"))

    def bind():
        return {k: gate.file_digest(ROOT/k) for k in sorted(source)}

    pins = bind()
    assert all(pins[k] == v for k, v in witness["source_bindings"].items())
    assert read(src/"local_lifts.json")["status"].endswith("PASSED")
    assert read(src/"objective.json") == {}
    control = ext.controls(fixture)
    old = conic.read_model(src/"model.json")
    point = {k: Fraction(v) for k, v in read(path).items()}
    check = conic.check_point(old, point)
    assert witness["point_sha256"] == check["candidate_sha256"]
    assert witness["original_cones"] == len(check["blocks"])
    assert witness["original_equations"] == check["equalities_checked"]
    del check
    model, rows = ext.build(old)
    measured = ext.evaluate_saved_point(rows, point)
    print(measured["cut_label"], measured["exact_cut_value"], flush=True)
    print("negative oriented contact rows", len(measured["violated"]), flush=True)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"] == 26
    stats = dict(added_variables=0, added_equations=0, added_scalar_rows=len(rows),
                 height_contact_rows=54, positive_multiplier_contact_rows=54, individual_signed_contact_rows=486,
                 original_cones=len(model["blocks"]), original_equations=len(model["equations"]))
    reference = read(src/"reference.json")
    assert set(reference) == set(model["variables"])
    out.mkdir()
    conic.write_json(out/"model.json", model)
    conic.write_json(out/"reference.json", reference)
    conic.write_json(out/"objective.json", {})
    del old, model, point, reference
    gc.collect()
    assert bind() == pins
    conic.write_json(out/"local_lifts.json", dict(status="BOTH_REMOTE_FRAME_CONTACT_TESTS_PASSED",
        actual_H8=control, source_bindings=pins, geometric_review="pending", **stats))
    conic.write_json(out/"old_point_cut.json", dict(point_sha256=witness["point_sha256"],
        verified_parent_cones=witness["original_cones"], verified_parent_equations=witness["original_equations"], **measured))
    conic.write_json(out/"family.json", dict(family_id="compact_nine_remote_frame_contacts",
        parameter_domain="All compact hyperbolic Coxeter nine-polytopes under the two-sided diameter lift.",
        uniform_lift_argument=ext.DESCRIPTION, source_references=sorted(source), implementation_modules=sorted(source),
        local_lift_receipt=key(out/"local_lifts.json"),
        moment_registry="Every row uses entries of the original full order-101 pair-moment arrays.",
        rank_conditions_treatment="The added scalar rows are linear inequalities valid on each actual oriented rank-one observation.",
        independence_status="The old point has a strictly negative exact contact value. Geometric review is pending."))
    with open(os.devnull, "w") as quiet, redirect_stdout(quiet):
        register(src/"model.json", out/"model.json", out)
    audit = read(out/"registration/result.json")
    assert audit["all_parent_constraints_retained"] and audit["parent_input_sha256"] == pins[key(src/"model.json")]
    assert bind() == pins
    conic.write_json(out/"result.json", dict(status="DIAMETER_REMOTE_CONTACTS_REGISTERED",
        parent_sha256=audit["parent_input_sha256"], model_sha256=gate.file_digest(out/"model.json"),
        point_sha256=witness["point_sha256"], cut_label=measured["cut_label"], exact_cut_value=measured["exact_cut_value"],
        accepted_bounds_changed=False, **stats))
    print("DIAMETER_REMOTE_CONTACTS_REGISTERED", stats, flush=True)


if __name__ == "__main__":
    main()
