"""Refit the pure exceptional section after adding ten wall-scale comparisons.

The old checkpoint supplies only an initial vector in observable units.
Both projection stages use the new preflight-bound model. All reported
violations are recomputed on the original, uncompressed coordinates.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import gc
import json
import os
import sys
import fit_compact_full_e8 as full
from fit_compact_full_e8 import FULL,ETA,PAIR,RADIUS,ROOT,inherited_lock,read,pack,restrict,complete


import fit_compact_full_e8_local as rescale


CHILD = FULL.parent / "jointWallScale1sdp"


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureE8Refit1")
    parser.add_argument("--seconds", type=int, default=180, help="Seconds per projection stage")
    parser.add_argument("--iterations", type=int, default=20000)
    parser.add_argument("--shift", type=float, default=1.e-6)
    parser.add_argument("--local-shift", type=float, default=2.e-11)
    parser.add_argument("--resume", help="Use an earlier child candidate and only the local stage")
    args = parser.parse_args()
    assert 0 <= args.local_shift <= 1
    assert 1 <= args.iterations <= 100000 and 1 <= args.seconds <= 300 and 0 <= args.shift <= 1.
    out = (CHILD / args.output).resolve()
    assert out.parent == CHILD and not out.exists()
    started = monotonic()
    out.mkdir()

    def log(stage, **kw):
        record = dict(stage=stage, elapsed=monotonic() - started, **kw)
        with (out / "progress.jsonl").open("a") as stream:
            stream.write(json.dumps(record) + "\n")
        print(record, flush=True)

    import numpy as np
    import fit_compact_cone_distance as fit
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic, solver_gate as gate, cone_reduction as cr

    ready = CHILD / "ready1"
    pre, data, layout, paths = fit.inputs(CHILD, ready, CHILD / "encoding1")
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    names = repair.variable_order(matrix)
    assert data["A"].shape[1] == len(names)
    del data, layout
    digest = pre["frozen_input_sha256"]
    assert digest == read(CHILD / "result.json")["model_sha256"]
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (matrix, mapfile, CHILD / "registration/result.json", CHILD / "model.json"):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    source = (CHILD / args.resume).resolve() if args.resume else FULL / "pureE8Local1"
    assert source.parent == (CHILD if args.resume else FULL)
    previous = read(source / "candidate.json")
    saved = source / "active_candidate.npz"
    assert gate.file_digest(saved) == previous["candidate_sha256"]
    old_ready = source.parent / "ready1"
    old_map = old_ready / mapfile.name
    assert previous["source_sha256"][str(old_map.relative_to(ROOT))] == gate.file_digest(old_map)
    if args.resume:
        assert previous["verified_preflight"] == pre
    else:
        assert gate.file_digest(FULL / "model.json") == read(CHILD / "registration/result.json")[
            "parent_input_sha256"] == previous["verified_preflight"]["frozen_input_sha256"]
    paths.extend([Path(__file__), Path(full.__file__), Path(rescale.__file__), Path(cr.__file__),
                  Path(cr.feasibility.__file__), Path(repair.exact.__file__), CHILD / "result.json",
                  matrix, mapfile, old_map, saved, source / "candidate.json", ready / "input.dat-s",
                  ROOT / "scripts/register_compact_edge_dominance.py"])
    pins = fit.pin(paths)
    log("verified", digest=digest)
    maps = {k: {n: Q(v) for n, v in f.items()} for k, f in read(mapfile).items()}
    reduced, sub, updates, moments, deferred = restrict(matrix, names, maps, None, conic, cr, log)
    active = reduced["variables"]
    order = conic.digest_bytes(conic.canonical(active))
    identity = dict(verified_preflight=pre, target=None, active_order_sha256=order)
    with np.load(saved, allow_pickle=False) as archive:
        raw = archive["x"]
    assert order == previous["active_order_sha256"]
    older = read(old_map)
    def convert(k, v):
        old, new = older[k], maps[k]
        assert old.keys() - {""} == new.keys() - {""} == {k}
        observable = Q(old[k])*Q.from_float(float(v)) + Q(old.get("", 0))
        return float((observable-new.get("", 0))/new[k])
    seed = np.array([convert(k, v) for k, v in zip(active, raw, strict=True)])
    del older
    assert seed.shape == (len(active),) and np.isfinite(seed).all()
    ordered = [b["name"] for b in sorted(reduced["blocks"],key=lambda b:len(b["entries"]))]
    packed = pack(reduced, fit)
    del reduced
    gc.collect()
    fit_info = {}
    if not args.resume:
        seed, fit_info["projection"] = full.project(packed, seed, args, fit, log)
    local_args = type(args)(**dict(vars(args), shift=args.local_shift))
    result, fit_info["local"] = rescale.local(packed, seed, local_args, fit, log, ordered)
    del packed
    gc.collect()
    saved = out / "active_candidate.npz"
    np.savez_compressed(saved, x=result)
    candidate = dict(**identity, candidate_sha256=gate.file_digest(saved), numerical_fit=fit_info,
                     source_sha256=pins, fit_seconds=args.seconds, iteration_limit=args.iterations,
                     initial_shift=args.shift, local_shift=args.local_shift, source_directory=str(source.relative_to(ROOT)), scientific_model_changed=False)
    conic.write_json(out / "candidate.json", candidate)
    exact = {k: Q.from_float(float(v)) for k, v in zip(active, result, strict=True)}
    free = {k: conic.value(q, exact) for k, q in updates.items()}
    completion = complete(free, moments, deferred, conic)
    prepared = {k: conic.value(q, free) for k, q in sub.items()}
    point = {k: conic.value(q, prepared) for k, q in maps.items()}
    assert point["N_D9"] == point["N_B9"] == 0 and point["N_E8"] == point["N_A1"] == 1
    deficit = 1 - sum(v for k, v in point.items() if k.startswith("E_"))
    assert deficit == point[PAIR + "1_1"] == completion["deficit"]
    log("original", deficit=float(deficit), failed_deferred=list(completion["failed_deferred_blocks"]))
    model = conic.read_model(CHILD / "model.json")
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    assert len(blocks) == 237303 and len(model["equations"]) == 17249
    assert set(point) == set(model["variables"]) and len(point) == 54369
    assert all(conic.value(row, point) == 0 for row in model["equations"])
    new_slacks = {b["name"]: conic.value(b["entries"][0][0], point) for b in model["blocks"][-10:]}
    assert len(new_slacks) == 10 and all(k.startswith("wall_scale_difference_") for k in new_slacks)
    log("wall_scale", slacks={k:float(v) for k,v in new_slacks.items()})
    failed, counts, witnesses, scalars = repair.inspect(model, blocks, point, 16, census=True)
    report = dict(**candidate, status="NO_EXACT_PURE_E8_FEASIBILITY_DECISION", completion=completion,
                  original_model_sha256=digest, original_cones=len(blocks), original_equations=len(model["equations"]),
                  new_slacks=new_slacks, scalar_check=scalars, checks=counts, witnesses=witnesses, accepted_bounds_changed=False)
    if not failed:
        assert not completion["failed_deferred_blocks"] and 0 < deficit <= ETA
        assert point[RADIUS] * deficit >= 1
        saved = out / "original_point.exact.json"
        conic.write_json(saved, point)
        again = {k: Q(v) for k, v in read(saved).items()}
        assert again == point and all(conic.value(row, again) == 0 for row in model["equations"])
        failed, recount, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and recount == counts and sum(counts.values()) == len(blocks)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", original_point_sha256=gate.file_digest(saved),
                      reloaded_original_checked=True, deficit=deficit, radius=point[RADIUS])
    assert fit.pin(paths) == pins
    conic.write_json(out / "result.json", report)
    log("done", status=report["status"], negative_scalars=scalars["negative"])


if __name__ == "__main__":
    main()
