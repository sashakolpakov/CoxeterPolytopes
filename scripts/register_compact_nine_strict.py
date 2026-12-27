"""Freeze a finite-radius SDP at the two remaining nine-dimensional frame types."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import sys

from solve_compact_nine_frame_gap import MARKED, ROOT, SCOPE, read, replay_marked
from solve_compact_distance_lp import inherited_lock
from run_compact_distance_model import register


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    folder = (ROOT / args.output).resolve()
    if folder.exists() or not folder.is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh results directory")
    sys.path.insert(0, str(ROOT))
    import check_compact_energy_scope as energy
    import check_compact_marked_pieces as pieces
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_nine_strict as ext, conic, solver_gate as gate

    parent = ROOT / "results/compact_distance_20261223/n9/flow1sdp"

    def key(path):
        return str((ROOT / path).resolve().relative_to(ROOT))

    def receipt(path, module):
        record = read(path)
        assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
        assert record["command"][0] == key(module.__file__)
        assert record["checker_sha256"] == gate.file_digest(module.__file__)
        return json.loads(record["stdout"])

    reg = gate.check_registered_input(gate.file_digest(parent / "model.json"), parent / "registration/result.json")
    covered = energy.replay(receipt(SCOPE, energy))
    assert covered["status"] == "PARTIAL_COVERAGE" and covered["cases"] == 31
    assert (covered["dimension"], covered["centre"], covered["energy_per_10000"]) == (9, "near_diameter", 10000)
    assert set(covered["uncovered"]) == ext.SURVIVORS and not covered["unattempted"]
    assert set(covered["covered"]).isdisjoint(ext.SURVIVORS) and len(covered["covered"]) == 29

    summary = receipt(MARKED, pieces)
    assert gate.file_digest(ROOT / summary["output"]) == summary["sha256"]
    marked = replay_marked(pieces, summary)
    assert marked["status"] == "FULL_FAMILY_COVERAGE" and marked["dimension"] == 9
    assert marked["height_per_1000"] == covered["height_per_1000"] == 420
    assert not marked["uncovered"]
    assert all(marked[k] <= covered[k] for k in ("floor7_per_1000", "floor8_per_10000"))

    paths = set(reg["bound_artifacts"]) | set(covered["ledgers"]) | set(covered["smaller_faces"])
    paths.update(marked["receipts"])
    paths.update(marked["logs"])
    paths.update(marked["sources"])
    for version in [*covered["versions"], *marked["versions"]]:
        paths.update((version["archive"], version["control"]))
    paths.update(map(key, (
        __file__, SCOPE, MARKED, summary["output"], ext.__file__, ext.DESCRIPTION,
        fixture.__file__, energy.__file__, pieces.__file__,
        "scripts/solve_compact_nine_frame_gap.py", "scripts/run_compact_distance_model.py",
        "scripts/solve_compact_distance_lp.py", "scripts/register_global_constraint_change_20261125.py",
        "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "research/global_formulation/strengthening.py", gate.__file__, conic.__file__,
        "data/known_examples/bugaenko_compact_h8.json",
        "research/global_formulation/compact_wall_flow.md", "research/global_formulation/compact_walls/projections.md",
        parent / "objective.json", parent / "reference.json", parent / "model.json",
    )))
    paths = sorted(paths)

    def bind():
        return {p: gate.file_digest(ROOT / p) for p in paths}

    bindings = bind()
    controls = ext.local_check(fixture)
    model = conic.read_model(parent / "model.json")
    objective = {k: Q(v) for k, v in read(parent / "objective.json").items()}
    strict, stats = ext.build(model, objective, covered["covered"])
    contract = gate.scientific_contract(strict)
    assert contract["intrinsic_feature_coordinates"] == 26
    reference = {k: Q(v) for k, v in read(parent / "reference.json").items()}
    assert set(reference) == set(model["variables"])
    gap = conic.value(objective, reference)
    reference[ext.RADIUS] = 1/gap if gap > 0 else Q(1)
    assert set(reference) == set(strict["variables"]) and bindings == bind()

    folder.mkdir()
    for name, output in (("model", strict), ("reference", reference), ("objective", {})):
        conic.write_json(folder / (name + ".json"), output)
    del strict, model
    gc.collect()
    conic.write_json(folder / "local_lifts.json", dict(
        status="FINITE_RADIUS_LOCAL_CONTROLS_PASSED", source_bindings=bindings,
        actual_h8_maxima=controls, geometric_scope_review="pending", coverage=key(SCOPE),
        marked_replay=summary["output"], surviving_frames=sorted(ext.SURVIVORS), **stats))
    conic.write_json(folder / "family.json", dict(
        family_id="compact_nine_strict_flow", parameter_domain="All compact Coxeter chambers in dimension nine.",
        uniform_lift_argument=ext.DESCRIPTION, source_references=paths, implementation_modules=paths,
        local_lift_receipt=key(folder / "local_lifts.json"),
        moment_registry="The parent marked vertex and all its flow coordinates, with the squared hyperbolic cosine of its radius.",
        rank_conditions_treatment="A true radius produces a positive rank-one matrix. The model allows all PSD matrices of order two.",
        independence_status="The strict-radius and support conditions are original geometric requirements. Feasibility is undecided."))
    # The registrar writes every principal embedding to its result file. Its
    # duplicate text dump can exceed the scientific watchdog's stdout budget.
    with open(os.devnull, "w") as quiet, redirect_stdout(quiet):
        register(parent / "model.json", folder / "model.json", folder)
    registration = read(folder / "registration/result.json")
    assert registration["all_parent_constraints_retained"]
    assert bindings == bind()
    conic.write_json(folder / "result.json", dict(
        status="STRICT_FINITE_RADIUS_SDP_REGISTERED", model_sha256=gate.file_digest(folder / "model.json"),
        reference_sha256=gate.file_digest(folder / "reference.json"), conditioning_reference_only=True,
        objective="feasibility", dimension=9, solver_invoked=False, geometric_review="pending",
        accepted_bounds_changed=False, **stats))
    print("Registered", key(folder), stats, flush=True)


if __name__ == "__main__":
    main()
