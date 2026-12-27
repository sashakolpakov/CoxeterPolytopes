"""Price D9 on the original flow LP or test a saved flow point on the original SDP."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from run_compact_energy_nine import replay_marked_pieces
from solve_compact_distance_lp import ROOT, inherited_lock
from solve_compact_nine_frame_gap import MARKED, MODEL, SCOPE, read

SDP = MODEL.parent / "flow1sdp"


def check_blocks(problem, point, conic):
    """A negative fully specified principal minor rules out every completion."""
    failed = []
    tests = 0
    observed = set(point) | {""}
    for block in problem["blocks"]:
        matrix = block["entries"]
        if len(matrix) == 1:
            continue
        values = [[conic.value(row, point) if row.keys() <= observed else None
                   for row in entries] for entries in matrix]
        for i, row in enumerate(values):
            a = row[i]
            if a is None:
                continue
            tests += 1
            if a < 0:
                failed.append(dict(block=block["name"], indices=[i], determinant=a))
            for j in range(i):
                b, c = row[j], values[j][j]
                if b is None or c is None:
                    continue
                tests += 1
                determinant = a*c-b*b
                if determinant < 0:
                    failed.append(dict(block=block["name"], indices=[j,i],
                                       entries=[c,b,a], determinant=determinant))
    result = dict(principal_minors_checked=tests, failed=len(failed), examples=failed[:8])
    result["no_psd_completion_of_this_point"] = bool(failed)
    if not failed:
        filled = dict.fromkeys(problem["variables"], Q(0))
        assert point.keys() <= filled.keys()
        filled.update(point)
        try:
            check = conic.check_point(problem, filled)
        except ValueError as error:
            result["zero_completion_failed"] = str(error)
        else:
            result["verified_zero_completion"] = check["candidate_sha256"]
    return result


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("price-d9", "check-sdp"))
    parser.add_argument("--name", required=True)
    parser.add_argument("--point", default="framegap1", help="LP run to check for SDP completion")
    parser.add_argument("--seconds", type=int, default=300)
    args = parser.parse_args()
    if not args.name.isalnum() or not args.point.isalnum() or not 1 <= args.seconds <= 780:
        raise ValueError("Use alphanumeric run names and a bounded time")
    output = (MODEL if args.action == "price-d9" else SDP) / args.name
    if output.exists():
        raise FileExistsError(output)
    sys.path.insert(0, str(ROOT))
    import check_compact_marked_pieces as pieces
    import solve_compact_nine_frame_gap as first
    import run_compact_energy_nine as registration
    from research.global_formulation import conic, projected_lp_solver, projected_soplex, solver_gate

    first_record = MODEL / "framegap1/original_check.json"
    source = read(first_record)["source"]
    # This verified run already replayed all 29 ambient exclusions and the
    # 3,694 marked cases. Bind its exact inputs and mathematical scope.
    assert all(solver_gate.file_digest(ROOT / k) == value for k, value in source["files"].items())
    scope = json_record(SCOPE)
    assert scope["dimension"] == 9 and scope["centre"] == "near_diameter"
    assert scope["energy_per_10000"] == 10000 and len(scope["covered"]) == 29
    assert scope["cases"] == 31 and scope["uncovered"] == ["D9", "E8:1"]
    marked = replay_marked_pieces(read(MARKED), json_record(MARKED), pieces)
    assert marked["height_per_1000"] == scope["height_per_1000"] and not marked["uncovered"]

    def original(folder):
        digest = solver_gate.file_digest(folder / "model.json")
        solver_gate.check_registered_input(digest, folder / "registration/result.json")
        return digest

    preflight = solver_gate.verify_native(MODEL / "ready/input.dat-s", MODEL / "ready/solver_ready.json")
    model_hash = original(MODEL)
    assert model_hash == preflight["frozen_input_sha256"] == source["model_sha256"]
    problem = conic.read_model(MODEL / "model.json")
    energies = {k: Q(-1) for k in problem["variables"] if k.startswith("E_")}
    assert {k: Q(v) for k,v in read(MODEL / "objective.json").items()} == {"": Q(1), **energies}
    objective = {"flow_D9_mass": Q(1), **energies}
    frames = [k for k in next(b for b in problem["blocks"] if b["name"] == "flow_unit")["entries"][0][0] if k]
    assert len(frames) == 31 and {"flow_D9_mass", "flow_E8_1_mass"} <= set(frames)
    assert sum(k.startswith("feature_marginal_phi") for k in problem["metadata"]["equality_labels"]) == 26
    point_report = (MODEL / args.point / "result.json") if args.action == "check-sdp" else output / "result.json"
    refs = [first_record, SCOPE, MARKED, MODEL / "registration/result.json", MODEL / "objective.json",
            Path(__file__), Path(first.__file__), Path(registration.__file__),
            Path(projected_lp_solver.__file__), Path(projected_soplex.__file__)]
    if args.action == "check-sdp":
        refs += [point_report, SDP / "registration/result.json"]
    def bind():
        return {str(p.resolve().relative_to(ROOT)): solver_gate.file_digest(p) for p in refs}
    bindings = bind()
    if args.action == "price-d9":
        projected_soplex.solve_lp(problem, objective, seconds=args.seconds, output=output)
    report = read(point_report)
    if args.action == "check-sdp":
        supplied = {k: Q(v) for k, v in report["objective"].items()}
        assert supplied == objective or supplied == {**objective, "flow_E8_1_mass": Q(1)}
        objective = supplied
    exact = projected_lp_solver.verify_solution(problem, objective, report)
    result = dict(action=args.action, exact=exact, files=bindings, model_sha256=model_hash,
                  preflight=preflight, geometric_review="pending", accepted_bounds_changed=False)
    result["conditional_D9_exclusion"] = bool(exact["exact_dual_verified"] and Q(exact["upper_bound"]) <= 0)
    if exact["exact_primal_verified"]:
        point = {k: Q(v) for k,v in report["primal"]["values"].items()}
        check = conic.check_point(problem, point)
        gap = conic.value(objective, point)
        assert gap == Q(exact["lower_bound"])
        result.update(point_sha256=check["candidate_sha256"], objective=gap,
                      energy=sum(point[k] for k in energies), frame_masses={k: point[k] for k in frames if point[k]},
                      component_masses={k: v for k,v in point.items() if k.startswith("N_") and v},
                      source_cones=len(check["blocks"]), source_equations=check["equalities_checked"])
        if args.action == "check-sdp":
            sdp_hash = original(SDP)
            sdp = conic.read_model(SDP / "model.json")
            assert point.keys() <= set(sdp["variables"])
            result["sdp"] = check_blocks(sdp, point, conic)
            assert original(SDP) == sdp_hash
            result["sdp_sha256"] = sdp_hash
    elif args.action == "check-sdp":
        raise ValueError("The selected LP run has no verified point to test")
    assert bindings == bind() and model_hash == original(MODEL)
    if args.action == "check-sdp":
        output.mkdir()
    conic.write_json(output / "original_check.json", result)
    print(exact, "D9 excluded conditionally", result["conditional_D9_exclusion"],
          "negative principal minors", result.get("sdp", {}).get("failed"), flush=True)


def json_record(path):
    import json
    job = read(path)
    assert job["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    return json.loads(job["stdout"])


if __name__ == "__main__":
    main()
