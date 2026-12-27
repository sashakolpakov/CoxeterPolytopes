"""Evaluate the scale difference forms on the three full-model recovery checkpoints."""
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_wall_scale_difference import ROOT, OUT as HULL, read, inherited_lock

OUT = ROOT / "results/compact9_wall_scale_checkpoints_20261226.json"


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    import numpy as np
    from research.global_formulation import conic, solver_gate as gate, cone_reduction as cr
    import fit_compact_full_e8 as full
    import repair_compact_native_active_faces as repair

    assert not OUT.exists()
    pins = {}
    def bind(path, expected=None):
        key = str(path.resolve().relative_to(ROOT))
        if key not in pins:
            pins[key] = gate.file_digest(path)
        assert expected is None or pins[key] == expected, key
        return pins[key]

    bind(Path(__file__))
    bind(HULL)
    hull = read(HULL)
    assert hull["status"] == "EXACT_WALL_SCALE_INTERPOLATION_SEPARATION"
    assert Q(hull["maximum_S_on_five_anchor_hull"]) < -Q(1, 100)
    for name, digest in hull["source_sha256"].items():
        bind(ROOT / name, digest)
    rows = {key: {k: Q(v) for k, v in form.items()} for key, form in hull["rows"].items()}
    ready = full.FULL / "ready1"
    pre = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    bind(full.FULL / "model.json", pre["frozen_input_sha256"])
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    for file in (matrix, mapfile):
        bind(file, read(ready / "solver_ready.json")["bound_artifacts"][str(file.relative_to(ROOT))])
    for module in (full, repair, conic, cr, gate):
        bind(Path(module.__file__))
    maps = {k: {n: Q(v) for n, v in f.items()} for k, f in read(mapfile).items()}
    reduced, sub, updates, moments, deferred = full.restrict(
        matrix, repair.variable_order(matrix), maps, None, conic, cr, lambda *a, **kw: None)
    active = reduced["variables"]
    order = conic.digest_bytes(conic.canonical(active))
    assert len(active) == 8938
    del reduced
    results = {}
    for tag in ("pureE8Full1", "pureE8Polish1", "pureE8Local1"):
        directory = full.FULL / tag
        for filename in ("result.json", "candidate.json"):
            bind(directory / filename)
        record = read(directory / "result.json")
        meta = read(directory / "candidate.json")
        assert all(record[k] == v for k, v in meta.items())
        assert meta["verified_preflight"] == pre and meta["target"] is None
        assert meta["active_order_sha256"] == order
        assert record["status"] == "NO_EXACT_PURE_E8_FEASIBILITY_DECISION"
        for name, digest in meta["source_sha256"].items():
            bind(ROOT / name, digest)
        saved = directory / "active_candidate.npz"
        digest = bind(saved, meta["candidate_sha256"])
        with np.load(saved, allow_pickle=False) as archive:
            exact = {k: Q.from_float(float(v)) for k, v in zip(active, archive["x"], strict=True)}
        free = {k: conic.value(q, exact) for k, q in updates.items()}
        completion = full.complete(free, moments, deferred, conic)
        assert conic.plain(completion) == record["completion"]
        prepared = {k: conic.value(q, free) for k, q in sub.items()}
        point = {k: conic.value(q, prepared) for k, q in maps.items()}
        assert len(point) == 54369 and point["N_D9"] == 0 and point["N_E8"] == 1
        assert 1 - sum(v for k, v in point.items() if k.startswith("E_")) == completion["deficit"]
        data = {k: point[k] for form in rows.values() for k in form}
        values = {k: conic.value(form, data) for k, form in rows.items()}
        results[tag] = dict(candidate_sha256=digest, deficit=completion["deficit"],
                            original_coordinates_used=data, slacks=values,
                            inherited_scalar_failures=record["scalar_check"]["negative"])
        print(tag, {k: float(x) for k, x in values.items()}, flush=True)
    assert all(gate.file_digest(ROOT / k) == d for k, d in pins.items())
    conic.write_json(OUT, dict(status="EXACT_WALL_SCALE_CHECKPOINT_PRICES",
        source_sha256=pins, active_order_sha256=order, checkpoints=results,
        scientific_model_changed=False, full_feasibility_decided=False, accepted_bounds_changed=False))


if __name__ == "__main__":
    main()
