"""Recover a pure D9 assignment for the registered wall-scale SDP.

Run under the scientific watchdog with --parent-lock after ready1. Use
--target 0 for limiting data, which omit only the three radius cones.
The angular restrictions guide candidate construction. Failure is inconclusive.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

import fit_compact_circuit_d9 as cap
import fit_compact_circuit_d9_limit as limit
from fit_compact_circuit_d9 import ROOT, RADIUS, TARGET, inherited_lock, read


BASE = cap.CHILD
CHILD = BASE.parent / "wallScale1sdp"
PRICES = ROOT / "results/compact9_wall_scale_difference_20261226.json"
PREFIX = "wall_scale_difference_"


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock and assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=Q, default=TARGET)
    parser.add_argument("--output")
    parser.add_argument("--states", choices=("single", "both", "tail"), default="single")
    parser.add_argument("--no-shared", action="store_true")
    parser.add_argument("--seconds", type=int, default=75, help="Seconds per numerical stage")
    parser.add_argument("--iterations", type=int, default=4000)
    args = parser.parse_args()
    assert 0 <= args.target <= TARGET and 5 <= args.seconds <= 175 and 1 <= args.iterations <= 10000
    tag = "pureD9Limit1" if not args.target else "pureD9Cap1" if args.target == TARGET else "pureD9Fit1"
    out = (CHILD / (args.output or tag)).resolve()
    assert out.parent == CHILD and not out.exists()

    import numpy as np
    import compare_conic_solvers_20261126 as backend
    import fit_compact_axis_budget_deficit as section
    import fit_compact_conditional_box_centered as centered
    import fit_compact_cone_distance as fit
    import recover_compact_two_type_pure_e8 as pure
    import repair_compact_native_active_faces as repair
    from research.global_formulation import compact_half_edge_support as support, conic, solver_gate as gate

    ready = CHILD / "ready1"
    reg = CHILD / "registration/result.json"
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    pre = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    digest = gate.file_digest(CHILD / "model.json")
    assert digest == pre["frozen_input_sha256"] == read(CHILD / "result.json")["model_sha256"]
    gate.check_registered_input(digest, reg)
    assert read(reg)["parent_input_sha256"] == gate.file_digest(BASE / "model.json")
    assert read(reg)["all_parent_constraints_retained"]
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (matrix, mapfile, reg, CHILD / "model.json"):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    source = BASE / ("pureD9Cap1" if args.target else "pureD9Limit1")
    pointfile = source / "original_point.exact.json"
    paths = [Path(__file__), PRICES, matrix, mapfile, reg, ready / "solver_ready.json", ready / "input.dat-s",
             CHILD / "model.json", CHILD / "result.json", BASE / "model.json", BASE / "ready1/solver_ready.json",
             pointfile, source / "result.json", ROOT / "scripts/solve_compact_distance_lp.py"]
    paths.extend(Path(m.__file__) for m in (cap, limit, backend, backend.backend, section, centered, fit, pure,
                                            repair, repair.exact, support, support.d9, support.flow, conic, gate))
    pins = fit.pin(paths)
    cert = read(source / "result.json")
    assert cert["status"] == ("EXACT_ORIGINAL_SDP_FEASIBLE" if args.target else "EXACT_PURE_D9_LIMIT_DATA_VERIFIED")
    assert cert["verified_preflight"]["frozen_input_sha256"] == read(reg)["parent_input_sha256"]
    assert cert["verified_preflight"]["preflight_sha256"] == gate.file_digest(BASE / "ready1/solver_ready.json")
    assert cert["original_point_sha256"] == gate.file_digest(pointfile)
    anchor = {k: Q(v) for k, v in read(pointfile).items()}
    original = conic.read_model(CHILD / "model.json")
    assert len(original["blocks"]) == 133012 and len(original["equations"]) == 12375
    assert set(original["variables"]) == anchor.keys() and anchor["N_D9"] == 1
    deficit = {"": Q(1), **{k: Q(-1) for k in anchor if k.startswith("E_")}}
    jung, = (b for b in original["blocks"] if b["name"] == "all_center_nine_contact_diameter_gap")
    assert jung["entries"] == [[conic.plus({"": Q(TARGET.numerator)}, conic.times(-TARGET.denominator, deficit))]]
    receipt = read(PRICES)
    assert receipt["status"] == "EXACT_WALL_SCALE_INTERPOLATION_SEPARATION"
    assert receipt["source_sha256"][str(pointfile.relative_to(ROOT))] == cert["original_point_sha256"]
    rows = {PREFIX + n: {k: Q(v) for k, v in f.items()} for n, f in receipt["rows"].items() if n != "S"}
    assert len(rows) == 10
    assert {b["name"]: b["entries"] for b in original["blocks"][-10:]} == {n: [[f]] for n, f in rows.items()}
    wall = rows[PREFIX + "D9_1"]
    gap = conic.value(wall, anchor)
    assert gap == Q(receipt["slacks"][source.name]["D9_1"]) < 0
    fixed = cap.restrictions(anchor.keys(), args.states, args.target or TARGET, args.no_shared)
    model = original
    report = dict(status="NO_EXACT_PURE_D9_FEASIBILITY_DECISION", target=args.target,
                  proved_global_upper_bound=TARGET, upper_bound_row=jung["name"], verified_preflight=pre,
                  original_model_sha256=digest, original_equations=len(original["equations"]),
                  original_cones=len(original["blocks"]), source_sha256=pins, source_point_sha256=cert["original_point_sha256"],
                  source_directory=str(source.relative_to(ROOT)), source_wall_slack=gap,
                  angular_states=args.states, no_shared=args.no_shared, numerical_stages={}, checks_by_stage={},
                  scientific_model_changed=False, accepted_bounds_changed=False)
    if not args.target:
        fixed.update(limit.LIMIT)
        model, omitted = limit.without_radius(original, RADIUS)
        assert omitted[RADIUS] == [[deficit, {"": Q(1)}], [{"": Q(1)}, {RADIUS: Q(1)}]]
        report.update(status="NO_EXACT_PURE_D9_LIMIT_DATA", radius_placeholder=Q(0),
                      strict_determinant_at_zero_deficit=Q(-1), excluded_original_cones=sorted(omitted),
                      scope="Radius-independent limiting data only. Zero deficit is infeasible.")
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    out.mkdir()

    def check(stage, point):
        assert point.keys() == anchor.keys() and all(point[k] == v for k, v in fixed.items())
        assert conic.value(deficit, point) == args.target
        assert all(not conic.value(f, point) for f in original["equations"])
        slacks = {name: conic.value(f, point) for name, f in rows.items()}
        failed, counts, witnesses, scalar = repair.inspect(model, blocks, point, 8, census=True)
        report["checks_by_stage"][stage] = dict(methods=counts, first_failures=witnesses, scalar=scalar,
                                                 new_slacks=slacks)
        if failed:
            print(stage, "rejected", scalar["negative"], [b["name"] for b in failed], flush=True)
            return False
        path = out / "original_point.exact.json"
        conic.write_json(path, point)
        again = {k: Q(v) for k, v in read(path).items()}
        assert again == point and min(slacks.values()) >= 0
        assert all(not conic.value(f, again) for f in original["equations"])
        failed, recount, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and counts == recount and sum(counts.values()) == len(blocks)
        report.update(checks=counts, winning_candidate=stage, original_point_sha256=gate.file_digest(path),
                      checked_original_cones=len(blocks), checked_original_equations=len(original["equations"]),
                      d9_mass=again["N_D9"], new_slacks=slacks)
        if args.target:
            assert again[RADIUS] == 1/args.target
            report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", reloaded_original_checked=True,
                          endpoint=repair.endpoint_diagnostics(again, jung["entries"][0][0]),
                          attains_global_upper=args.target == TARGET,
                          proved_sdp_optimum=TARGET if args.target == TARGET else None)
        else:
            report.update(status="EXACT_PURE_D9_LIMIT_DATA_VERIFIED", reloaded_radius_independent_data_checked=True,
                          limiting_coordinates={k: again[k] for k in limit.LIMIT})
        return True

    # First try increasing only the measured mean scale of this wall.
    key = "wall_scale_D9_1"
    assert wall[key] == 1
    for stage, margin in (("scale_with_margin", Q(1, 4096)), ("scale_only", Q(0))):
        trial = dict(anchor)
        trial[key] += margin - gap
        assert conic.value(wall, trial) == margin
        if (all(trial[k] == v for k, v in fixed.items()) and
                all(not conic.value(f, trial) for f in original["equations"]) and check(stage, trial)):
            assert fit.pin(paths) == pins
            conic.write_json(out / "result.json", report)
            print(report["status"], args.target, report["winning_candidate"], flush=True)
            return

    prepared = conic.read_model(matrix)
    names = prepared["variables"]
    assert not prepared["equations"]
    maps = {k: {n: Q(v) for n, v in f.items()} for k, f in read(mapfile).items()}
    assert maps.keys() == anchor.keys()
    if not args.target:
        column, = maps[RADIUS].keys() - {""}
        assert all(column not in f for k, f in maps.items() if k != RADIUS)
        prepared, omitted = limit.without_radius(prepared, column)
        report.update(prepared_radius_column=column, excluded_prepared_cones=sorted(omitted))
    # Conditioned variables need not be identical to the source observables.
    def start(k):
        f = maps.get(k, {})
        return (trial[k]-f.get("", Q(0)))/f[k] if f.keys() - {""} == {k} else Q(0)
    raw = [start(k) for k in names]
    active, subs, seed, info = cap.section_seed(names, raw, maps, prepared, fixed, conic, section, pure)
    info["initial_d9_mass"] = info.pop("native_d9_mass")
    if not args.target:
        budget, = (b["entries"][0][0] for b in original["blocks"] if b["name"] == "budget_none")
        info["budget_pivot"] = section.impose(pure.image(budget, maps, conic), subs, active, conic)
        info["budget_zero_pivots"] = section.zero_faces(prepared, subs, active, conic)
    seed = {k: start(k) for k in active}
    extra = cap.centered_blocks(model, maps, subs, support.support(), centered, pure, conic)
    before = {k: conic.value(f, seed) for k, f in subs.items()}
    info["coordinate_pivots"] = cap.change_coordinates(extra, subs, seed, pure, conic)
    assert before == {k: conic.value(f, seed) for k, f in subs.items()}
    info.update(active_dimension=len(active), additional_centered_congruences=len(extra))
    report["pure_section"] = info
    assert pure.image(pure.image(deficit, maps, conic), subs, conic) == ({"": args.target} if args.target else {})
    data, layout, report["packing"] = section.packing(
        dict(blocks=prepared["blocks"] + extra), subs, active, conic)
    initial = np.array([float(seed[k]) for k in active])
    assert np.isfinite(initial).all()
    last = seed
    for stage in ("interior", "closure"):
        folder = out / stage
        folder.mkdir()
        if stage == "interior":
            try:
                sol, meta = backend.solve(data, layout, folder, "clarabel", args.seconds, 200)
            except (ImportError, ValueError, RuntimeError, FloatingPointError) as exc:
                report["numerical_stages"][stage] = dict(solver_error=str(exc))
                continue
            report["numerical_stages"][stage] = backend.safe_json(meta)
            if meta["native_status"] not in ("Solved", "AlmostSolved"):
                continue
            proposal = sol["x"]
        else:
            proposal, details = fit.fit(data, layout, initial, folder, args.seconds, args.iterations)
            report["numerical_stages"][stage] = details
        if proposal.shape != initial.shape or not np.isfinite(proposal).all():
            continue
        initial = proposal
        last = {k: Q.from_float(float(v)) for k, v in zip(active, proposal, strict=True)}
        free = {k: conic.value(f, last) for k, f in subs.items()}
        if check(stage, {k: conic.value(f, free) for k, f in maps.items()}):
            break
    candidate = out / "active_candidate.exact.json"
    conic.write_json(candidate, last)
    report["active_candidate_sha256"] = gate.file_digest(candidate)
    assert fit.pin(paths) == pins
    conic.write_json(out / "result.json", report)
    print(report["status"], args.target, report.get("winning_candidate"), flush=True)


if __name__ == "__main__":
    main()
