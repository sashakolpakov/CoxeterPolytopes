"""Find pure E8+A1 data for interpolation at zero diameter deficit.

Use the scientific watchdog with --parent-lock. The radius coordinate is
only a zero placeholder. The three original cones containing it are omitted.
Success is a check of the remaining data, never feasibility at zero deficit.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read


CHILD = ROOT / "results/compact_distance_20261223/n9/circuitPair1sdp"
RADIUS = "strict_cosh_squared_radius"
OMIT = {RADIUS, "typed_reciprocal_arrow", "circuit_pair_radius"}
SOURCES = {"pureE8Cap1": Q(2, 375), "pureE8Fit1": Q(1, 200)}
LIMIT = {RADIUS: Q(0), "flow_E8_1_mass": Q(1), "flow_E8_1_energy": Q(1),
         "flow_D9_mass": Q(0), "flow_D9_energy": Q(0)}


def split_blocks(problem, coordinate):
    """Partition by nonzero coefficients before setting the placeholder."""
    assert coordinate in problem["variables"]
    assert all(not row.get(coordinate) for row in problem["equations"])
    kept, omitted = [], []
    for block in problem["blocks"]:
        depends = any(f.get(coordinate) for row in block["entries"] for f in row)
        (omitted if depends else kept).append(block)
    assert omitted and len(kept) + len(omitted) == len(problem["blocks"])
    return dict(problem, blocks=kept), omitted


def pure_type(point, deficit):
    assert point["N_E8"] == point["N_A1"] == point["flow_E8_1_mass"] == 1
    assert point["N_D9"] == point["N_B9"] == 0
    assert point["flow_D9_mass"] == point["flow_D9_energy"] == 0
    assert point["flow_E8_1_energy"] == point["E_A1"] + point["E_E8"] == 1 - deficit
    assert all(not v for k, v in point.items() if k.startswith("law_"))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock and assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureE8Limit1")
    parser.add_argument("--seconds", type=int, default=60, help="Time limit per numerical stage")
    parser.add_argument("--iterations", type=int, default=3500)
    args = parser.parse_args()
    assert 5 <= args.seconds <= 150 and 1 <= args.iterations <= 10000
    out = (CHILD / args.output).resolve()
    assert out.parent == CHILD and not out.exists()

    import numpy as np
    import check_compact_axis_residual_budget as prices
    import compare_conic_solvers_20261126 as backend
    import fit_compact_axis_budget_deficit as section
    import fit_compact_cone_distance as fit
    import recover_compact_two_type_pure_e8 as pure
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic, solver_gate as gate

    ready = CHILD / "ready1"
    pre, data, layout, paths = fit.inputs(CHILD, ready, CHILD / "encoding1")
    digest = pre["frozen_input_sha256"]
    registered = read(CHILD / "result.json")
    assert registered["status"] == "REGISTERED_FIXED_NINE_CIRCUIT_PAIR"
    assert registered["model_sha256"] == digest
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (CHILD / "registration/result.json", CHILD / "model.json", matrix, mapfile):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    paths.extend([Path(__file__), ready / "input.dat-s", CHILD / "result.json",
                  ROOT / "scripts/register_compact_edge_dominance.py"])
    paths.extend(Path(m.__file__) for m in (prices, backend, backend.backend, section, pure,
                                            repair.exact, repair.faces, repair.feasibility))
    sources, source_hashes = {}, {}
    for label in SOURCES:
        point, cert, bindings = prices.verified_point(CHILD / label, gate)
        assert cert["verified_preflight"] == pre and cert["original_model_sha256"] == digest
        assert cert["reloaded_original_checked"]
        sources[label] = point
        source_hashes[label] = cert["original_point_sha256"]
        paths.extend(bindings)
    pins = fit.pin(paths)

    original = conic.read_model(CHILD / "model.json")
    assert len(original["blocks"]) == registered["cones"] == 133002
    assert len(original["equations"]) == registered["equations"] == 12375
    retained, omitted = split_blocks(original, RADIUS)
    assert len(omitted) == 3 and {b["name"] for b in omitted} == OMIT
    blocks = sorted(retained["blocks"], key=lambda b: len(b["entries"]))
    assert len(blocks) == 132999
    deficit = {"": Q(1), **{k: Q(-1) for k in original["variables"] if k.startswith("E_")}}
    maps = {k: {n: Q(c) for n, c in f.items()} for k, f in read(mapfile).items()}
    assert maps.keys() == set(original["variables"])
    for label, point in sources.items():
        d = SOURCES[label]
        assert point.keys() == maps.keys() and conic.value(deficit, point) == d
        assert point[RADIUS] * d == 1
        pure_type(point, d)

    # The prepared radius is a separate (possibly rescaled) coordinate.
    # Detect all of its dependent blocks even if presolve renamed them.
    radius_key, = maps[RADIUS].keys() - {""}
    assert maps[RADIUS][radius_key] and all(not f.get(radius_key) for k, f in maps.items() if k != RADIUS)
    full_prepared = conic.read_model(matrix)
    names = full_prepared["variables"]
    assert not full_prepared["equations"] and data["A"].shape[1] == len(names)
    assert len(full_prepared["blocks"]) == layout["scalar_cones"] + len(layout["PSD_sizes"])
    del data, layout
    prepared, skipped = split_blocks(full_prepared, radius_key)
    out.mkdir()
    report = dict(status="NO_EXACT_PURE_E8_LIMIT_DATA", deficit=Q(0), radius_placeholder=Q(0),
                  full_sdp_feasibility_verified=False, zero_deficit_feasibility_claimed=False,
                  original_model_sha256=digest, verified_preflight=pre, source_sha256=pins,
                  source_point_sha256=source_hashes, source_deficits=SOURCES,
                  original_cones=len(original["blocks"]), original_equations=len(original["equations"]),
                  omitted_original_cones=sorted(OMIT), omitted_prepared_cones=[b["name"] for b in skipped],
                  prepared_radius_coordinate=radius_key, checks_by_stage={}, numerical_stages={},
                  scientific_model_changed=False, accepted_bounds_changed=False)

    def verify_equalities(pt):
        assert pt.keys() == maps.keys() and all(pt[k] == v for k, v in LIMIT.items())
        assert conic.value(deficit, pt) == 0
        pure_type(pt, Q(0))
        assert all(not conic.value(eq, pt) for eq in original["equations"])

    def check(stage, pt):
        verify_equalities(pt)
        failed, counts, witnesses, scalars = repair.inspect(retained, blocks, pt, 8, census=True)
        report["checks_by_stage"][stage] = dict(methods=counts, first_failures=witnesses, scalar=scalars)
        if failed:
            print(stage, "rejected", scalars["negative"], [b["name"] for b in failed], flush=True)
            return False
        assert sum(counts.values()) == len(blocks)
        saved = out / "original_point.exact.json"
        conic.write_json(saved, pt)
        again = {k: Q(v) for k, v in read(saved).items()}
        assert again == pt
        verify_equalities(again)
        failed, recount, _, _ = repair.inspect(retained, blocks, again, 1)
        assert not failed and recount == counts
        report.update(status="EXACT_PURE_E8_RADIUS_INDEPENDENT_LIMIT_DATA", winning_candidate=stage,
                      checks=counts, checked_original_cones=len(blocks), checked_original_equations=len(original["equations"]),
                      reloaded_radius_independent_data_checked=True, original_point_sha256=gate.file_digest(saved),
                      flow_coordinates={k: again[k] for k in LIMIT if k != RADIUS})
        return True

    # The affine extrapolation hits D=0 at 16*fit - 15*cap.
    weights = {"pureE8Cap1": Q(-15), "pureE8Fit1": Q(16)}
    assert sum(weights.values()) == 1 and not sum(weights[k] * d for k, d in SOURCES.items())
    report["extrapolation_weights_excluding_radius"] = weights
    trial = {k: sum(w * sources[label][k] for label, w in weights.items()) if k != RADIUS else Q(0)
             for k in maps}
    if not check("exact_extrapolation", trial):
        active, subs, seed, summary = pure.pure_section(names, maps, trial, conic)
        report["pure_section"] = summary
        forms = [pure.image(deficit, maps, conic)]
        forms.extend(conic.plus(maps[k], {"": -v}) for k, v in LIMIT.items())
        report["target_pivots"] = [section.impose(f, subs, active, conic) for f in forms]
        report["zero_diagonal_pivots"] = section.zero_faces(prepared, subs, active, conic)
        assert radius_key not in active and all(not pure.image(f, subs, conic) for f in forms)
        report["active_variables"] = len(active)
        seed = {k: seed[k] for k in active}

        def lift(x):
            free = {k: conic.value(f, x) for k, f in subs.items()}
            return {k: conic.value(f, free) for k, f in maps.items()}

        adjusted = lift(seed)
        if adjusted == trial or not check("exact_face_projection", adjusted):
            numerical, packing, info = section.packing(prepared, subs, active, conic)
            report["packing"] = info
            moving = {}
            for block in retained["blocks"]:
                if block["name"].startswith("circuit_pair_"):
                    row = pure.image(pure.image(block["entries"][0][0], maps, conic), subs, conic)
                    if row.keys() - {""}:
                        moving[block["name"]] = row
            start = np.array([float(seed[k]) for k in active])
            assert np.isfinite(start).all()
            for stage in ("interior", "closure"):
                folder = out / stage
                folder.mkdir()
                if stage == "interior":
                    try:
                        sol, meta = backend.solve(numerical, packing, folder, "clarabel", args.seconds, 200)
                    except (ImportError, ValueError, RuntimeError, FloatingPointError) as exc:
                        report["numerical_stages"][stage] = dict(solver_error=str(exc))
                        continue
                    report["numerical_stages"][stage] = backend.safe_json(meta)
                    if meta["native_status"] not in ("Solved", "AlmostSolved"):
                        continue
                    proposal = sol["x"]
                else:
                    proposal, details = fit.fit(numerical, packing, start, folder, args.seconds, args.iterations)
                    report["numerical_stages"][stage] = details
                if proposal.shape != start.shape or not np.isfinite(proposal).all():
                    continue
                start = proposal
                if any(check(stage + "_" + tag, lift(x)) for tag, x in
                       pure.candidates(proposal, seed, seed, moving, active, conic)):
                    break
    assert fit.pin(paths) == pins
    conic.write_json(out / "result.json", report)
    print(report["status"], report.get("winning_candidate"), flush=True)


if __name__ == "__main__":
    main()
