"""Construct a pure E8+A1 zero-deficit anchor for the wall-scale interpolation.

Run under the scientific watchdog with --parent-lock. Only the three cones
involving the radius are omitted. The placeholder radius is zero and does
not give a feasible point of the full SDP at zero deficit.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

import check_compact_axis_residual_budget as prices
import fit_compact_circuit_e8_limit as initial
from check_compact_axis_residual_budget import NINE, ROOT, inherited_lock, read


BASE = NINE / "wallScale1sdp"
PREFIX = "wall_scale_difference_"
SUFFIXES = {f"E8_{i}" for i in range(8)} | {"long_refined", "D9_1"}


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock and assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureE8Limit1")
    parser.add_argument("--seconds", type=int, default=60, help="Time limit per numerical stage")
    parser.add_argument("--iterations", type=int, default=5000)
    args = parser.parse_args()
    assert 5 <= args.seconds <= 150 and 1 <= args.iterations <= 10000
    out = (BASE / args.output).resolve()
    assert out.parent == BASE and not out.exists()

    import numpy as np
    import compare_conic_solvers_20261126 as backend
    import fit_compact_axis_budget_deficit as section
    import fit_compact_cone_distance as fit
    import recover_compact_two_type_pure_e8 as pure
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic, solver_gate as gate

    ready = BASE / "ready1"
    pre = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    src, cert, files = prices.verified_point(BASE / "pureE8Cap1", gate)
    assert cert["verified_preflight"] == pre
    reg = read(BASE / "result.json")
    assert reg["parent_sha256"] == gate.file_digest(initial.CHILD / "model.json")
    assert reg["added_cones"] == 10 and reg["added_equations"] == reg["added_variables"] == 0
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (matrix, mapfile):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    files.extend([Path(__file__), matrix, mapfile, ready / "input.dat-s", initial.CHILD / "model.json",
                  ROOT / "scripts/register_compact_edge_dominance.py"])
    files.extend(Path(m.__file__) for m in (initial, prices, backend, backend.backend, section, fit, pure,
                                            repair, repair.exact, gate, conic))
    pins = fit.pin(files)

    maps = {k: {j: Q(v) for j, v in f.items()} for k, f in read(mapfile).items()}
    t = initial.RADIUS
    column, = maps[t].keys() - {""}
    assert all(column not in f for k, f in maps.items() if k != t)
    model, omit = initial.split_blocks(conic.read_model(BASE / "model.json"), t)
    prepared, skip = initial.split_blocks(conic.read_model(matrix), column)
    for exc in (omit, skip):
        assert len(exc) == 3 and {b["name"] for b in exc} == initial.OMIT
    assert len(model["blocks"]) + len(omit) == reg["cones"] == 133012
    assert len(model["equations"]) == reg["equations"] == 12375
    assert not prepared["equations"] and maps.keys() == set(model["variables"]) == src.keys()
    extra = [b for b in model["blocks"] if b["name"].startswith(PREFIX)]
    assert len(extra) == 10 and {b["name"] for b in extra} == {PREFIX + name for name in SUFFIXES}
    assert all(len(b["entries"]) == len(b["entries"][0]) == 1 for b in extra)

    deficit = {"": Q(1), **{k: Q(-1) for k in maps if k.startswith("E_")}}
    cap = Q(2, 375)
    initial.pure_type(src, cap)
    assert conic.value(deficit, src) == cap and src[t] * cap == 1
    active, subs, seed, summary = pure.pure_section(prepared["variables"], maps, src, conic)
    # Restrict the candidate search to the same budget face as the parent
    # construction. Failure on this face would give no infeasibility result.
    budget, = (b["entries"][0][0] for b in model["blocks"] if b["name"] == "budget_none")
    forms = [pure.image(f, maps, conic) for f in (deficit, budget)]
    forms.extend(conic.plus(maps[k], {"": -v}) for k, v in initial.LIMIT.items())
    pivots = [section.impose(f, subs, active, conic) for f in forms]
    zero = section.zero_faces(prepared, subs, active, conic)
    assert column not in active and not any(pure.image(f, subs, conic) for f in forms)
    data, layout, packing = section.packing(prepared, subs, active, conic)
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    report = dict(status="NO_EXACT_PURE_E8_LIMIT_DATA", original_model_sha256=pre["frozen_input_sha256"],
                  verified_preflight=pre, source_sha256=pins, source_point_sha256=cert["original_point_sha256"],
                  source_deficit=cap, original_cones=reg["cones"], original_equations=reg["equations"],
                  omitted_original_cones=sorted(initial.OMIT), deficit=0, radius_placeholder=0,
                  zero_deficit_feasible=False, full_sdp_feasibility_verified=False,
                  pure_section=summary, pivots=pivots, zero_pivots=zero, packing=packing, stages={},
                  scientific_model_changed=False, accepted_bounds_changed=False)
    out.mkdir()
    start = np.array([float(seed[k]) for k in active])
    assert np.isfinite(start).all()
    for stage in ("interior", "closure"):
        folder = out / stage
        folder.mkdir()
        if stage == "interior":
            try:
                sol, meta = backend.solve(data, layout, folder, "clarabel", args.seconds, 200)
            except (ImportError, ValueError, RuntimeError, FloatingPointError) as exc:
                report["stages"][stage] = dict(solver_error=str(exc))
                continue
            meta = backend.safe_json(meta)
            proposal = sol["x"]
        else:
            proposal, meta = fit.fit(data, layout, start, folder, args.seconds, args.iterations)
        if proposal.shape != start.shape or not np.isfinite(proposal).all():
            report["stages"][stage] = dict(details=meta, invalid_candidate=True)
            continue
        start = proposal
        x = {k: Q.from_float(float(v)) for k, v in zip(active, start, strict=True)}
        free = {k: conic.value(f, x) for k, f in subs.items()}
        pt = {k: conic.value(f, free) for k, f in maps.items()}
        initial.pure_type(pt, Q(0))
        assert not conic.value(deficit, pt) and not conic.value(budget, pt) and pt[t] == 0
        assert all(not conic.value(f, pt) for f in model["equations"])
        failed, counts, witnesses, scalar = repair.inspect(model, blocks, pt, 8, census=True)
        slacks = {b["name"]: conic.value(b["entries"][0][0], pt) for b in extra}
        report["stages"][stage] = dict(details=meta, failures=witnesses, scalar=scalar, wall_scale_slacks=slacks)
        if failed:
            print(stage, [b["name"] for b in failed], flush=True)
            continue
        assert min(slacks.values()) >= 0
        saved = out / "original_point.exact.json"
        conic.write_json(saved, pt)
        again = {k: Q(v) for k, v in read(saved).items()}
        assert again == pt and all(not conic.value(f, again) for f in model["equations"])
        fail, recount, _, _ = repair.inspect(model, blocks, again, 1)
        assert not fail and recount == counts and sum(counts.values()) == len(blocks) == 133009
        report.update(status="EXACT_PURE_E8_RADIUS_INDEPENDENT_LIMIT_DATA", winning_candidate=stage,
                      checked_original_cones=len(blocks), checked_original_equations=len(model["equations"]),
                      checks=counts, original_point_sha256=gate.file_digest(saved),
                      reloaded_radius_independent_data_checked=True)
        break
    assert fit.pin(files) == pins
    conic.write_json(out / "result.json", report)
    print(report["status"], flush=True)


if __name__ == "__main__":
    main()
