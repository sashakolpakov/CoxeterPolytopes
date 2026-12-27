"""Price the two surviving dimension-nine frame masses on the frozen flow LP."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

MODEL = ROOT / "results/compact_distance_20261223/n9/flow1lp"
SCOPE = ROOT / "results/compact_energy9galea15_20261225.json"
MARKED = ROOT / "results/compact_mr9h420v7_20261225.json"
TYPES = ("D9", "E8:1")


def read(path):
    return json.loads(path.read_bytes())


def replay_marked(module, summary):
    # The saved table keeps completed pieces in the original command's order.
    # Its versions[].logs field sorts them, which loses that ordering.
    parser = ArgumentParser(allow_abbrev=False)
    parser.add_argument("--parent", required=True, type=Path)
    parser.add_argument("--height", required=True, type=int)
    parser.add_argument("--output", required=True)
    parser.add_argument("--bundle", required=True, action="append", nargs="+")
    parser.add_argument("--freeze-last", action="store_true")
    original = parser.parse_args(read(MARKED)["command"][1:])
    assert original.output == summary["output"]
    bundles = [(int(threshold), *(ROOT / path for path in paths))
               for threshold, *paths in original.bundle]
    # Reopen the frozen archives. The original --freeze-last created the
    # final archive on its first execution; replay never needs to recreate it.
    actual = module.project(ROOT / original.parent, original.height, bundles)
    reproduced = (json.dumps(actual, sort_keys=True, indent=2) + "\n").encode()
    assert reproduced == (ROOT / original.output).read_bytes()
    return actual


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--seconds", type=int, default=300)
    args = parser.parse_args()
    if not args.name.isalnum() or not 1 <= args.seconds <= 780:
        raise ValueError("Supply a fresh alphanumeric directory name and a bounded time")
    target = MODEL / args.name
    if target.exists():
        raise FileExistsError(target)
    sys.path.insert(0, str(ROOT))
    import check_compact_energy_scope as energy
    import check_compact_marked_pieces as marked
    from research.global_formulation import conic, projected_lp_solver, projected_soplex, solver_gate

    def receipt(path, module):
        job = read(path)
        assert job["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
        checker = Path(module.__file__).resolve()
        assert ROOT / job["command"][0] == checker
        assert solver_gate.file_digest(checker) == job["checker_sha256"]
        return json.loads(job["stdout"])

    scope = energy.replay(receipt(SCOPE, energy))
    assert scope["dimension"] == 9 and scope["energy_per_10000"] == 10000
    assert scope["centre"] == "near_diameter" and scope["status"] == "PARTIAL_COVERAGE"
    assert scope["cases"] == 31 and len(scope["covered"]) == 29
    assert set(scope["uncovered"]) == set(TYPES) and not scope["unattempted"]
    summary = receipt(MARKED, marked)
    marked_data = ROOT / summary["output"]
    assert solver_gate.file_digest(marked_data) == summary["sha256"]
    heights = replay_marked(marked, summary)
    assert heights["dimension"] == 9 and heights["status"] == "FULL_FAMILY_COVERAGE"
    assert heights["height_per_1000"] == scope["height_per_1000"] == 420
    assert not heights["uncovered"]

    def bind():
        model_hash = solver_gate.file_digest(MODEL / "model.json")
        reg = solver_gate.check_registered_input(model_hash, MODEL / "registration/result.json")
        gate = solver_gate.verify_native(MODEL / "ready/input.dat-s", MODEL / "ready/solver_ready.json")
        assert gate["frozen_input_sha256"] == model_hash
        paths = [SCOPE, MARKED, marked_data, MODEL / "objective.json", Path(__file__),
                 Path(energy.__file__), Path(marked.__file__), Path(projected_lp_solver.__file__),
                 Path(projected_soplex.__file__), ROOT / "research/global_formulation/compact_wall_flow.md"]
        return dict(model_sha256=model_hash, registration=reg, preflight=gate,
                    files={str(p.resolve().relative_to(ROOT)): solver_gate.file_digest(p) for p in paths})

    bindings = bind()
    problem = conic.read_model(MODEL / "model.json")
    variables = set(problem["variables"])
    energies = {key: -Q(1) for key in variables if key.startswith("E_")}
    assert {k: Q(v) for k, v in read(MODEL / "objective.json").items()} == {"": Q(1), **energies}
    labels = problem["metadata"]["equality_labels"]
    assert len([k for k in labels if k.startswith("feature_marginal_phi")]) == 26
    def frame(code):
        return "flow_" + code.replace(":", "_") + "_mass"
    frames = {frame(code) for code in (*scope["covered"], *TYPES)}
    marked_frames = {frame(code) for code in TYPES}
    unit = next(b for b in problem["blocks"] if b["name"] == "flow_unit")
    assert {k: Q(v) for k, v in unit["entries"][0][0].items()} == {"": Q(1), **{k: -Q(1) for k in frames}}
    assert frames <= variables
    objective = {**energies, **{key: Q(1) for key in marked_frames}}
    print("Pricing both endpoint alternatives on the full registered flow LP", flush=True)
    projected_soplex.solve_lp(problem, objective, seconds=args.seconds, output=target)
    report = read(target / "result.json")
    exact = projected_lp_solver.verify_solution(problem, objective, report)
    upper = Q(exact["upper_bound"]) if exact["exact_dual_verified"] else None
    result = dict(exact=exact, conditional_exclusion=upper is not None and upper <= 0,
                  covered_types=len(scope["covered"]), surviving_types=TYPES,
                  accepted_bounds_changed=False, geometric_review="pending")
    if exact["exact_primal_verified"]:
        point = {k: Q(v) for k, v in report["primal"]["values"].items()}
        audit = conic.check_point(problem, point)
        mass = sum(point[k] for k in marked_frames)
        all_mass = sum(point[k] for k in frames)
        E = sum(point[k] for k in energies)
        gap = mass - E
        assert 0 <= mass <= all_mass <= 1 and gap == Q(exact["lower_bound"])
        result["point"] = dict(energy=E, marked_mass=mass, total_frame_mass=all_mass, gap=gap,
                               frame_masses={k: point[k] for k in sorted(frames) if point[k]},
                               component_masses={k: v for k, v in point.items() if k.startswith("N_") and v},
                               unit_surviving_frame_mass=mass == 1, positive_gap=gap > 0,
                               cones=len(audit["blocks"]), equations=audit["equalities_checked"],
                               sha256=audit["candidate_sha256"])
    assert bindings == bind()
    result["source"] = bindings
    conic.write_json(target / "original_check.json", result)
    print(exact, "conditional exclusion", result["conditional_exclusion"], flush=True)


if __name__ == "__main__":
    main()
