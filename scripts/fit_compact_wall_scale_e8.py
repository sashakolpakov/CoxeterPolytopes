"""Recover a pure E8+A1 optimum after registering all ten scale inequalities.

Candidate construction is on a fixed section of the checked prepared model.
Verify success twice on the entire frozen scientific input.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read


NINE = ROOT / "results/compact_distance_20261223/n9"
PARENT = NINE / "circuitPair1sdp"
CHILD = NINE / "wallScale1sdp"
CAP = Q(2, 375)
PREFIX = "wall_scale_difference_"


def source_path(arg):
    if arg.is_absolute():
        path = arg
    elif arg.parts[0] == "results":
        path = ROOT / arg
    else:
        path = NINE / arg
    path = path.resolve()
    if path.parent not in (PARENT, CHILD):
        raise ValueError("Use a checked point directory in circuitPair1sdp or wallScale1sdp")
    return path


def project(seed, row, weights, desired, conic):
    """A rational weighted projection for a proposal in independent variables."""
    delta = desired - conic.value(row, seed)
    if not delta:
        return
    direction = {k: c * weights[k] for k, c in row.items() if k}
    scale = sum(row[k] * v for k, v in direction.items())
    assert scale > 0
    for k, v in direction.items():
        seed[k] += delta * v / scale
    assert conic.value(row, seed) == desired


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=Q, default=CAP)
    parser.add_argument("--source", type=Path, default=Path("circuitPair1sdp/pureE8Cap1"))
    parser.add_argument("--output", default="pureE8Cap1")
    parser.add_argument("--seconds", type=int, default=60, help="Time limit per numerical stage")
    parser.add_argument("--iterations", type=int, default=3500, help="Maximum iterations per distance fit")
    args = parser.parse_args()
    assert 0 < args.target <= CAP and 5 <= args.seconds <= 150 and 1 <= args.iterations <= 10000
    source = source_path(args.source)
    out = (CHILD / args.output).resolve()
    assert out.parent == CHILD and not out.exists()

    import numpy as np
    import check_compact_axis_residual_budget as prices
    import check_compact_pure_e8_section as prior
    import compare_conic_solvers_20261126 as backend
    import fit_compact_axis_budget_deficit as section
    import fit_compact_cone_distance as fit
    import recover_compact_two_type_pure_e8 as pure
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic, solver_gate as gate

    ready = CHILD / "ready1"
    pre = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    digest = gate.file_digest(CHILD / "model.json")
    assert digest == pre["frozen_input_sha256"] == read(CHILD / "result.json")["model_sha256"]
    reg = CHILD / "registration/result.json"
    gate.check_registered_input(digest, reg)
    assert read(reg)["parent_input_sha256"] == gate.file_digest(PARENT / "model.json")
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (reg, CHILD / "model.json", matrix, mapfile):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    src, cert, paths = prices.verified_point(source, gate)
    src_ready = source.parent / "ready1"
    src_pre = pre if source.parent == CHILD else gate.verify_native(
        src_ready / "input.dat-s", src_ready / "solver_ready.json")
    assert cert["verified_preflight"] == src_pre
    paths.extend([reg, CHILD / "model.json", CHILD / "result.json", PARENT / "model.json",
                  ready / "input.dat-s", ready / "solver_ready.json", matrix, mapfile, src_ready / "input.dat-s",
                  Path(__file__), ROOT / "scripts/register_compact_edge_dominance.py"])
    paths.extend(Path(m.__file__) for m in (prices, prior, backend, backend.backend, section, fit, pure,
                                            repair, repair.exact, conic, gate))
    prepared = conic.read_model(matrix)
    names = prepared["variables"]
    assert not prepared["equations"]
    if (CHILD / "encoding1").exists():
        checked, data, layout, encoding_paths = fit.inputs(CHILD, ready, CHILD / "encoding1")
        assert checked == pre and data["A"].shape[1] == len(names)
        assert len(prepared["blocks"]) == layout["scalar_cones"] + len(layout["PSD_sizes"])
        paths.extend(encoding_paths)
        del data, layout
    pins = fit.pin(paths)
    model = conic.read_model(CHILD / "model.json")
    assert len(model["equations"]) == 12375 and len(model["blocks"]) == 133012
    maps = {k: {n: Q(v) for n, v in f.items()} for k, f in read(mapfile).items()}
    assert maps.keys() == src.keys() == set(model["variables"])
    assert {n for f in maps.values() for n in f if n} <= set(names)
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    added = model["blocks"][-10:]
    assert {b["name"] for b in added} == {PREFIX + name for name in (
        "D9_1", "long_refined", *(f"E8_{i}" for i in range(8)))}
    assert all(len(b["entries"]) == 1 for b in added)
    rows = {b["name"]: b["entries"][0][0] for b in added}
    bounds = {b["name"]: b["entries"][0][0] for b in model["blocks"]
              if b["name"] in ("circuit_pair_deficit", "circuit_pair_radius")}
    deficit = {"": Q(1), **{k: Q(-1) for k in maps if k.startswith("E_")}}
    radius = {prior.RADIUS: Q(1)}
    active, subs, seed, summary = pure.pure_section(names, maps, src, conic)

    def image(form):
        return pure.image(pure.image(form, maps, conic), subs, conic)

    # Check the two bound rows on the full pure section before fixing a target.
    for key, row in (("deficit", conic.plus({"": CAP}, conic.times(-1, deficit))),
                     ("radius", conic.plus(radius, {"": -1 / CAP}))):
        expected = image(row)
        actual = image(bounds['circuit_pair_' + key])
        pivot = next(k for k in expected if k)
        scale = actual[pivot] / expected[pivot]
        assert scale > 0 and actual == conic.times(scale, expected)
    weights = {k: max(abs(x), Q(1, 1000)) ** 2 for k, x in seed.items()}
    source_changes = sum(conic.value(image({k: Q(1)}), seed) != x for k, x in src.items())
    # These two equalities restrict candidate construction only. At the
    # reciprocal value the strict-radius 2-by-2 block is constant of rank one.
    target_pivots = []
    for form, target in ((deficit, args.target), (radius, 1 / args.target)):
        project(seed, image(form), weights, target, conic)
        eq = pure.image(conic.plus(form, {"": -target}), maps, conic)
        target_pivots.append(section.impose(eq, subs, active, conic))
    zero_pivots = section.zero_faces(prepared, subs, active, conic)
    assert image(deficit) == {"": args.target} and image(radius) == {"": 1 / args.target}
    seed = {k: seed[k] for k in active}
    reduced_rows = {k: image(f) for k, f in rows.items()}
    moving = {k: f for k, f in reduced_rows.items() if f.keys() - {""}}
    assert all(f.get("", 0) >= 0 for k, f in reduced_rows.items() if k not in moving)
    out.mkdir()
    report = dict(status="NO_EXACT_PURE_E8_FEASIBILITY_DECISION", target=args.target,
                  pure_E8_upper_bound=CAP, source_directory=str(source.relative_to(ROOT)),
                  source_sha256=pins, source_point_sha256=cert["original_point_sha256"],
                  source_deficit=conic.value(deficit, src), source_verified_preflight=src_pre,
                  original_model_sha256=digest, verified_preflight=pre, pure_section=summary,
                  seed_coordinate_changes_before_projection=source_changes, active_variables=len(active),
                  target_pivots=target_pivots, zero_diagonal_pivots=zero_pivots,
                  checks_by_stage={}, numerical_stages={}, scientific_model_changed=False,
                  global_optimum_claimed=False, accepted_bounds_changed=False)

    def check(stage, x):
        free = {k: conic.value(f, x) for k, f in subs.items()}
        point, checks = prior.original_test(free, maps, model, blocks, repair, conic)
        checks["new_slacks"] = {k: conic.value(f, x) for k, f in reduced_rows.items()}
        report["checks_by_stage"][stage] = checks
        if point is None:
            return False
        assert conic.value(deficit, point) == args.target and point[prior.RADIUS] == 1 / args.target
        assert checks["new_slacks"] == {k: conic.value(f, point) for k, f in rows.items()}
        assert min(checks["new_slacks"].values()) >= 0
        saved = out / "original_point.exact.json"
        conic.write_json(saved, point)
        again = {k: Q(v) for k, v in read(saved).items()}
        assert again == point and set(again) == set(model["variables"])
        assert all(conic.value(eq, again) == 0 for eq in model["equations"])
        failed, counts, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and counts == checks["methods"] and sum(counts.values()) == len(blocks)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", winning_candidate=stage,
                      original_equations=len(model["equations"]), original_cones=len(blocks),
                      original_point_sha256=gate.file_digest(saved), checks=counts,
                      attains_pure_E8_upper_bound=args.target == CAP, reloaded_original_checked=True)
        return True

    success = check("exact_projection", seed)
    if not success:
        trial = dict(seed)
        # Try retaining every other observable and changing only wall scales.
        for k in sorted(moving):
            f = moving[k]
            var, = [v for v in rows[k] if v.startswith("wall_scale_")]
            if var in active and f.get(var) and conic.value(f, trial) < 0:
                trial[var] -= conic.value(f, trial) / f[var]
        success = trial != seed and check("exact_wall_scales", trial)
    if not success:
        trial = dict(seed)
        for k in sorted(moving):
            row = moving[k]
            if conic.value(row, trial) < 0:
                project(trial, row, weights, Q(1, 4096), conic)
        success = trial != seed and check("exact_axis_projection", trial)
    if not success:
        numerical, packing, info = section.packing(prepared, subs, active, conic)
        report["packing"] = info
        start = np.array([float(trial[k]) for k in active])
        for stage in ("margin", "interior", "closure"):
            folder = out / stage
            folder.mkdir()
            if stage == "interior":
                try:
                    sol, meta = backend.solve(numerical, packing, folder, "clarabel", args.seconds, 200)
                    report["numerical_stages"][stage] = backend.safe_json(meta)
                except (ImportError, ValueError, RuntimeError, FloatingPointError) as exc:
                    report["numerical_stages"][stage] = dict(solver_error=str(exc))
                    continue
                if meta["native_status"] not in ("Solved", "AlmostSolved"):
                    continue
                proposal = sol["x"]
            else:
                data, layout = numerical, packing
                if stage == "margin" and moving:
                    data, layout = pure.target_fit(data, layout, moving, active, seed, Q(1, 4096), Q(0))
                proposal, details = fit.fit(data, layout, start, folder, args.seconds, args.iterations)
                report["numerical_stages"][stage] = details
            if proposal.shape != start.shape or not np.isfinite(proposal).all():
                continue
            start = proposal
            for tag, x in pure.candidates(proposal, seed, seed, moving, active, conic):
                success = check(stage + "_" + tag, x)
                if success:
                    break
            if success:
                break
    assert fit.pin(paths) == pins
    conic.write_json(out / "result.json", report)
    print(report["status"], args.target, report.get("winning_candidate"), flush=True)


if __name__ == "__main__":
    main()
