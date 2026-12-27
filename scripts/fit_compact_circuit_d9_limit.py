"""Recover pure D9 limiting data for interpolation in frozen circuitPair1sdp.

The radius entry is a zero placeholder. At D = 0 the strict reciprocal
matrix has determinant -1 for every finite radius. Only radius-independent
equations and cones are certified here. Use the scientific watchdog with
--parent-lock after ready1, native1 and pureD9Cap1.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from solve_compact_distance_lp import ROOT, inherited_lock
import fit_compact_circuit_d9 as cap


CHILD = cap.CHILD
RADIUS = cap.RADIUS
EXCLUDED = {RADIUS, "typed_reciprocal_arrow", "circuit_pair_radius"}
LIMIT = dict(N_D9=Q(1), E_D9=Q(1), flow_D9_mass=Q(1), flow_D9_energy=Q(1),
             flow_E8_1_mass=Q(0), flow_E8_1_energy=Q(0), strict_cosh_squared_radius=Q(0))


def without_radius(model, column):
    """Find the omissions by scanning every coefficient, then check their labels."""
    assert column in model["variables"]
    assert all(not f.get(column) for f in model["equations"])
    keep, omit = [], []
    for b in model["blocks"]:
        uses_radius = any(f.get(column) for row in b["entries"] for f in row)
        (omit if uses_radius else keep).append(b)
    assert len(omit) == len(EXCLUDED) and {b["name"] for b in omit} == EXCLUDED
    assert all(b["name"] not in EXCLUDED for b in keep)
    return dict(model, blocks=keep), {b["name"]: b["entries"] for b in omit}


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock and assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureD9Limit1")
    parser.add_argument("--states", choices=("single", "both", "tail"), default="single")
    parser.add_argument("--seconds", type=int, default=75, help="Limit per numerical stage")
    parser.add_argument("--iterations", type=int, default=4000)
    args = parser.parse_args()
    assert 5 <= args.seconds <= 175 and 1 <= args.iterations <= 10000
    out = (CHILD / args.output).resolve()
    assert out.parent == CHILD and not out.exists()

    import numpy as np
    import compare_conic_solvers_20261126 as backend
    import fit_compact_axis_budget_deficit as section
    import fit_compact_conditional_box_centered as centered
    import fit_compact_cone_distance as fit
    import recover_compact_two_type_pure_e8 as pure
    import repair_compact_native_active_faces as repair
    from research.global_formulation import compact_half_edge_support as support
    from research.global_formulation import compact_circuit_pair_rows as family, conic, solver_gate as gate

    ready, run, witness = CHILD/"ready1", CHILD/"native1", CHILD/"pureD9Cap1"
    names, raw, maps, paths, digest, source = repair.checked_seed(CHILD, ready, run)
    assert source["backend"] == "SDPA"
    pre = gate.verify_native(ready/"input.dat-s", ready/"solver_ready.json")
    reg = cap.read(CHILD/"result.json")
    assert reg["status"] == "REGISTERED_FIXED_NINE_CIRCUIT_PAIR"
    assert digest == reg["model_sha256"] == pre["frozen_input_sha256"]
    assert cap.read(run/"result.json")["verified_preflight"] == pre
    pointfile = witness/"original_point.exact.json"
    paths.extend([Path(__file__), ready/"input.dat-s", CHILD/"result.json", pointfile,
                  witness/"result.json", ROOT/"scripts/solve_compact_distance_lp.py"])
    paths.extend(Path(m.__file__) for m in (cap, backend, backend.backend, section, centered, fit, pure,
                                            family, support, support.d9, support.flow))
    pins = fit.pin(paths)
    cert = cap.read(witness/"result.json")
    assert cert["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE" and cert["attains_global_upper"]
    assert cert["verified_preflight"] == pre and cert["original_model_sha256"] == digest
    assert cert["original_point_sha256"] == gate.file_digest(pointfile)
    assert Q(cert["target"]) == family.ETA == cap.TARGET
    anchor = {k: Q(v) for k, v in cap.read(pointfile).items()}
    original = conic.read_model(CHILD/"model.json")
    prepared = conic.read_model(ready/"equilibrated.exact.json")
    assert not prepared["equations"] and prepared["variables"] == names
    assert len(original["equations"]) == reg["equations"] == 12375
    assert len(original["blocks"]) == reg["cones"] == 133002
    assert maps.keys() == anchor.keys() == set(original["variables"])
    assert anchor["N_D9"] == anchor["flow_D9_mass"] == 1
    assert anchor["E_D9"] == anchor["flow_D9_energy"] == 1-family.ETA
    assert anchor["flow_E8_1_mass"] == anchor["flow_E8_1_energy"] == 0
    deficit = {"": Q(1), **{k: Q(-1) for k in maps if k.startswith("E_")}}
    assert conic.value(deficit, anchor) == family.ETA and anchor[RADIUS] == 1/family.ETA
    added = {"circuit_pair_" + n: [[f]] for n, f in family.rows(maps).items()}
    assert len(added) == 11
    assert {b["name"]: b["entries"] for b in original["blocks"][-11:]} == added
    model, omitted = without_radius(original, RADIUS)
    assert omitted[RADIUS] == [[deficit, {"": Q(1)}], [{"": Q(1)}, {RADIUS: Q(1)}]]
    # Check that the prepared radius column is independent of every other
    # original variable before scanning the prepared cone coefficients.
    column, = maps[RADIUS].keys() - {""}
    assert maps[RADIUS][column] and all(column not in f for k, f in maps.items() if k != RADIUS)
    prepared, prepared_omitted = without_radius(prepared, column)
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    assert len(blocks) == 132999

    # Reuse the same angular occupations as at the cap. Replace both energy
    # and radius targets before any substitutions or zero-face reductions.
    fixed = cap.restrictions(maps.keys(), args.states, cap.TARGET, False)
    fixed.update(LIMIT)
    assert fixed.keys() <= maps.keys()
    active, subs, seed, info = cap.section_seed(names, raw, maps, prepared, fixed, conic, section, pure)
    # Choose the saturated budget face exactly at unit total energy.
    budget, = (b["entries"][0][0] for b in original["blocks"] if b["name"]=="budget_none")
    rule = pure.image(budget, maps, conic)
    info["budget_pivot"] = section.impose(rule, subs, active, conic)
    info["budget_zero_pivots"] = section.zero_faces(prepared, subs, active, conic)
    assert not pure.image(rule, subs, conic)
    info["active_dimension"] = len(active)
    seed = {k:seed[k] for k in active}
    # Use the cap checkpoint for the surviving free observables, keeping the
    # native projection for any coordinate without a direct affine inverse.
    anchors = 0
    for k in active:
        f = maps.get(k, {})
        if f.keys() - {""} == {k}:
            seed[k] = (anchor[k]-f.get("", Q(0))) / f[k]
            anchors += 1
    info["cap_anchor_coordinates"] = anchors
    extra = cap.centered_blocks(model, maps, subs, support.support(), centered, pure, conic)
    before = {k: conic.value(f, seed) for k, f in subs.items()}
    info["coordinate_pivots"] = cap.change_coordinates(extra, subs, seed, pure, conic)
    assert before == {k: conic.value(f, seed) for k, f in subs.items()}
    info["additional_centered_congruences"] = len(extra)
    assert not pure.image(pure.image(deficit, maps, conic), subs, conic)
    assert all(pure.image(maps[k], subs, conic) == ({"": v} if v else {}) for k, v in LIMIT.items())
    out.mkdir()
    report = dict(status="NO_EXACT_PURE_D9_LIMIT_DATA", target=Q(0), radius_placeholder=Q(0),
                  scope="Radius-independent limiting data only. No original feasibility claim at zero deficit.",
                  strict_determinant_at_zero_deficit=Q(-1), verified_preflight=pre,
                  original_model_sha256=digest, source_sha256=pins, source_native=source,
                  source_cap_point_sha256=cert["original_point_sha256"], angular_states=args.states,
                  original_equations=len(original["equations"]), original_cones=len(original["blocks"]),
                  excluded_original_cones=sorted(omitted), excluded_prepared_cones=sorted(prepared_omitted),
                  prepared_radius_column=column, pure_section=info, numerical_stages={}, checks_by_stage={},
                  scientific_model_changed=False, accepted_bounds_changed=False)

    def check_equalities(pt):
        assert pt.keys() == maps.keys() and all(pt[k] == v for k, v in fixed.items())
        assert conic.value(deficit, pt) == 0 and pt[RADIUS] == 0
        assert all(not conic.value(f, pt) for f in original["equations"])

    def check(tag, x):
        free = {k: conic.value(f, x) for k, f in subs.items()}
        pt = {k: conic.value(f, free) for k, f in maps.items()}
        check_equalities(pt)
        failed, methods, witnesses, scalar = repair.inspect(model, blocks, pt, 8, census=True)
        report["checks_by_stage"][tag] = dict(methods=methods, first_failures=witnesses, scalar=scalar)
        if failed:
            print(tag, "rejected", scalar["negative"], [b["name"] for b in failed], flush=True)
            return False
        path = out/"original_point.exact.json"
        conic.write_json(path, pt)
        again = {k: Q(v) for k, v in cap.read(path).items()}
        assert again == pt
        check_equalities(again)
        failed, counts, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and methods == counts and sum(counts.values()) == len(blocks)
        report.update(status="EXACT_PURE_D9_LIMIT_DATA_VERIFIED", checks=counts, winning_candidate=tag,
                      checked_original_equations=len(original["equations"]), checked_original_cones=len(blocks),
                      original_point_sha256=gate.file_digest(path), reloaded_radius_independent_data_checked=True,
                      limiting_coordinates={k: again[k] for k in LIMIT})
        return True

    last = seed
    if not check("cap_projection", seed):
        numerical, layout, report["packing"] = section.packing(
            dict(blocks=prepared["blocks"]+extra), subs, active, conic)
        start = np.array([float(seed[k]) for k in active])
        assert np.isfinite(start).all()
        for stage in ("interior", "closure"):
            folder = out/stage
            folder.mkdir()
            if stage == "interior":
                try:
                    sol, meta = backend.solve(numerical, layout, folder, "clarabel", args.seconds, 200)
                except (ImportError, ValueError, RuntimeError, FloatingPointError) as exc:
                    report["numerical_stages"][stage] = dict(solver_error=str(exc))
                    continue
                report["numerical_stages"][stage] = backend.safe_json(meta)
                if meta["native_status"] not in ("Solved", "AlmostSolved"):
                    continue
                proposal = sol["x"]
            else:
                proposal, details = fit.fit(numerical, layout, start, folder, args.seconds, args.iterations)
                report["numerical_stages"][stage] = details
            if proposal.shape != start.shape or not np.isfinite(proposal).all():
                continue
            start = proposal
            last = {k: Q.from_float(float(v)) for k, v in zip(active, proposal, strict=True)}
            if check(stage, last):
                break
    candidate = out/"active_candidate.exact.json"
    conic.write_json(candidate, last)
    report["active_candidate_sha256"] = gate.file_digest(candidate)
    assert fit.pin(paths) == pins
    conic.write_json(out/"result.json", report)
    print(report["status"], report.get("checked_original_cones"), report.get("winning_candidate"), flush=True)


if __name__ == "__main__":
    main()
