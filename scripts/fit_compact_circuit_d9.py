"""Try to attain the global deficit ceiling in circuitPair1sdp on the pure D9 section.

Run under the scientific watchdog with --parent-lock after ready1 and native1.
The default search places each two-edge table in one of its tilt states.
--states both or --states tail leaves more angular occupations free.
These are candidate restrictions only. A negative result certifies nothing.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


CHILD = ROOT / "results/compact_distance_20261223/n9/circuitPair1sdp"
TARGET = Q(10000, 1212201)
RADIUS = "strict_cosh_squared_radius"
PIECES = ("left", "right", "2", "3", "4", "5", "6", "tail")


def read(path):
    return json.loads(path.read_bytes())


def tilt(i):
    # Axis 0 is pure. The right tilt on (0,2) and left tilt on (2,4)
    # refer to the same third-axis marginal, in all five coordinates.
    return "right" if i == 0 else "left"


def restrictions(keys, states, target, no_shared):
    fixed = {k: Q(0) for k in keys if any(tag in k for tag in ("E8", "A1", "B9"))}
    fixed.update(N_D9=Q(1), E_D9=1-target, strict_cosh_squared_radius=1/target)
    if no_shared:
        fixed.update(shared_wall_D9_6_label4_mass=Q(0), shared_wall_D9_6_label5_mass=Q(0))
    law = [k for k in keys if k.startswith("law_D9_")]
    assert len(law) == 5 * 8 * 25
    for key in law:
        _, _, i, j, state, a, b = key.split("_")
        assert int(j) == int(i)+2 and state in PIECES and max(int(a), int(b)) <= 4
        if states == "single":
            keep = {tilt(int(i))}
        elif states == "both":
            keep = {"left", "right"}
        else:
            keep = {"left", "right", "tail"}
        if state not in keep:
            fixed[key] = Q(0)
    assert fixed.keys() <= keys
    return fixed


def section_seed(names, raw, maps, prepared, fixed, conic, section, pure):
    """Aggregate the checkpoint's angular moments before taking the D9 section."""
    start = dict(zip(names, raw, strict=True))
    old = {k: conic.value(f, start) for k, f in maps.items()}
    mass = old["N_D9"]
    active = list(names)
    subs = {k: {k: Q(1)} for k in names}
    eqs = [conic.plus(maps[k], {"": -v}) for k, v in fixed.items()]
    reduced = 0
    for eq in sorted(eqs, key=len):
        if eq and section.impose(eq, subs, active, conic) is not None:
            reduced += 1
    pivots = section.zero_faces(prepared, subs, active, conic)
    assert all(not pure.image(f, subs, conic) for f in eqs)
    # Keep neutral variables at their native values. The map can include
    # non-unit equilibration factors, so use the observable as the anchor.
    seed = {}
    for k in active:
        f = maps.get(k, {})
        if mass <= 0 or "D9" not in k or f.keys() - {""} != {k}:
            seed[k] = start[k]
            continue
        desired = old[k]
        if k.startswith("law_D9_"):
            _, _, i, j, state, a, b = k.split("_")
            if state == tilt(int(i)):
                desired = sum(old[f"law_D9_{i}_{j}_{s}_{a}_{b}"] for s in PIECES)
            else:
                desired = Q(0)
        seed[k] = (desired/mass - f.get("", Q(0))) / f[k]
    return active, subs, seed, dict(native_d9_mass=mass, fixed_original=len(fixed),
                                    affine_pivots=reduced, zero_diagonal_pivots=pivots,
                                    active_dimension=len(active))


def centered_blocks(model, maps, subs, intervals, centered, pure, conic):
    """Supplement the prepared cones with congruences of surviving original boxes."""
    boxes = [b for b in model["blocks"] if b["name"].startswith("conditional_box_")]
    assert len(boxes) == 392
    extra = []
    for block in boxes:
        kind, i, j, state, scope, mask = centered.PATTERN.fullmatch(block["name"]).groups()
        if kind != "D9":
            continue
        mass = maps[f"law_{kind}_{i}_{j}_{state}_0_0"]
        if not pure.image(mass, subs, conic) and scope == "original_table":
            continue
        flags = tuple(map(int, mask))
        box = [intervals[kind, axis] for axis in (int(i), int(j))[:len(flags)]]
        mat = centered.centered(block, box, flags, lambda f: pure.image(f, maps, conic), conic)
        if mat:
            extra.append(dict(name="centered_" + block["name"], entries=mat))
    return extra


def change_coordinates(extra, subs, seed, pure, conic):
    """Use exact centered box entries as coordinates for poorly scaled directions.

    Reusing the internal pivot name keeps the returned active ordering fixed.
    The original prepared coordinates are recovered only through subs.
    """
    rows = []
    for b in extra:
        if b["name"].endswith("_original_table_00"):
            mat = b["entries"]
            rows.extend(f for i, row in enumerate(mat) for f in row[i:])
    # A single pivot per direction suffices. Favor the largest coefficient
    # to control growth when expressing other entries in the new coordinates.
    remaining = set(seed)
    work = [pure.image(f, subs, conic) for f in rows]
    used = []
    while True:
        best = max(((abs(v), k, i) for i, f in enumerate(work)
                    for k, v in f.items() if k in remaining), default=None)
        if not best or best[0] <= 1:
            break
        _, k, i = best
        pivot = work[i]
        seed[k] = conic.value(pivot, seed)
        # New x_k equals pivot(old x). The old value is x_k minus
        # the other terms, divided by the old coefficient of x_k.
        diff = conic.times(1/pivot[k], conic.plus({k: Q(1)}, conic.times(-1, pivot)))
        for name, f in subs.items():
            if k in f:
                subs[name] = conic.plus(f, conic.times(f[k], diff))
        for j, f in enumerate(work):
            if k in f:
                work[j] = conic.plus(f, conic.times(f[k], diff))
        assert work[i] == {k: Q(1)}
        remaining.remove(k)
        used.append((k, i))
    assert all(pure.image(rows[i], subs, conic) == {k: Q(1)} for k, i in used)
    return used


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the scientific watchdog with --parent-lock and assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureD9Cap1")
    parser.add_argument("--target", type=Q, default=TARGET)
    parser.add_argument("--states", choices=("single", "both", "tail"), default="single")
    parser.add_argument("--no-shared", action="store_true", help="Set both labeled shared-wall masses to zero")
    parser.add_argument("--raw-boxes", action="store_true", help="Skip centered congruences and basis change")
    parser.add_argument("--seconds", type=int, default=75, help="Limit per numerical stage")
    parser.add_argument("--iterations", type=int, default=4000)
    args = parser.parse_args()
    assert 0 < args.target <= TARGET and 5 <= args.seconds <= 175 and 1 <= args.iterations <= 10000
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

    ready, run = CHILD/"ready1", CHILD/"native1"
    # Validate both solver_ready and the native checkpoint, including phase,
    # auxiliary coordinate, vector length, solution digest and job bindings.
    names, raw, maps, paths, digest, source = repair.checked_seed(CHILD, ready, run)
    assert source["backend"] == "SDPA"
    pre = gate.verify_native(ready/"input.dat-s", ready/"solver_ready.json")
    reg = read(CHILD/"result.json")
    assert reg["status"] == "REGISTERED_FIXED_NINE_CIRCUIT_PAIR"
    assert digest == reg["model_sha256"] == pre["frozen_input_sha256"]
    assert read(run/"result.json")["verified_preflight"] == pre
    paths.extend([Path(__file__), ready/"input.dat-s", CHILD/"result.json",
                  ROOT/"scripts/solve_compact_distance_lp.py"])
    paths.extend(Path(m.__file__) for m in (backend, backend.backend, section, centered, fit, pure,
                                            family, support, support.d9, support.flow))
    pins = fit.pin(paths)
    model = conic.read_model(CHILD/"model.json")
    prepared = conic.read_model(ready/"equilibrated.exact.json")
    assert not prepared["equations"] and prepared["variables"] == names
    assert len(model["equations"]) == reg["equations"] == 12375
    assert len(model["blocks"]) == reg["cones"] == 133002
    assert maps.keys() == set(model["variables"])
    assert family.ETA == TARGET
    deficit = {"": Q(1), **{k: Q(-1) for k in maps if k.startswith("E_")}}
    jung, = (b for b in model["blocks"] if b["name"] == "all_center_nine_contact_diameter_gap")
    assert jung["entries"] == [[conic.plus({"": Q(TARGET.numerator)},
                                           conic.times(-TARGET.denominator, deficit))]]
    added = {"circuit_pair_" + n: [[f]] for n, f in family.rows(maps).items()}
    assert len(added) == 11
    assert {b["name"]: b["entries"] for b in model["blocks"][-11:]} == added
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    fixed = restrictions(maps.keys(), args.states, args.target, args.no_shared)
    active, subs, seed, info = section_seed(names, raw, maps, prepared, fixed, conic, section, pure)
    extra = []
    if not args.raw_boxes:
        extra = centered_blocks(model, maps, subs, support.support(), centered, pure, conic)
        before = {k: conic.value(f, seed) for k, f in subs.items()}
        info["coordinate_pivots"] = change_coordinates(extra, subs, seed, pure, conic)
        assert before == {k: conic.value(f, seed) for k, f in subs.items()}
    info["additional_centered_congruences"] = len(extra)
    assert pure.image(pure.image(deficit, maps, conic), subs, conic) == {"": args.target}
    out.mkdir()
    report = dict(status="NO_EXACT_PURE_D9_FEASIBILITY_DECISION", target=args.target,
                  proved_global_upper_bound=TARGET, upper_bound_row=jung["name"],
                  verified_preflight=pre, original_model_sha256=digest, source_sha256=pins,
                  source_native=source, angular_states=args.states, no_shared=args.no_shared,
                  pure_section=info, numerical_stages={}, checks_by_stage={},
                  scientific_model_changed=False, accepted_bounds_changed=False)

    def check(tag, x):
        free = {k: conic.value(f, x) for k, f in subs.items()}
        pt = {k: conic.value(f, free) for k, f in maps.items()}
        assert all(pt[k] == v for k, v in fixed.items())
        assert set(pt) == set(model["variables"]) and conic.value(deficit, pt) == args.target
        assert pt[RADIUS] == 1/args.target and all(not conic.value(f, pt) for f in model["equations"])
        failed, methods, witnesses, scalar = repair.inspect(model, blocks, pt, 8, census=True)
        report["checks_by_stage"][tag] = dict(methods=methods, first_failures=witnesses, scalar=scalar)
        if failed:
            print(tag, "rejected", scalar["negative"], [b["name"] for b in failed], flush=True)
            return False
        path = out/"original_point.exact.json"
        conic.write_json(path, pt)
        again = {k: Q(v) for k, v in read(path).items()}
        assert again == pt and conic.value(deficit, again) == args.target
        assert all(not conic.value(f, again) for f in model["equations"])
        failed, counts, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and methods == counts and sum(counts.values()) == len(blocks)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", checks=counts, winning_candidate=tag,
                      original_equations=len(model["equations"]), original_cones=len(blocks),
                      original_point_sha256=gate.file_digest(path), reloaded_original_checked=True,
                      endpoint=repair.endpoint_diagnostics(again, jung["entries"][0][0]),
                      d9_mass=again["N_D9"], attains_global_upper=args.target == TARGET,
                      proved_sdp_optimum=TARGET if args.target == TARGET else None)
        return True

    last = seed
    if not check("native_projection", seed):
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
    print(report["status"], report.get("proved_sdp_optimum"), report.get("winning_candidate"), flush=True)


if __name__ == "__main__":
    main()
