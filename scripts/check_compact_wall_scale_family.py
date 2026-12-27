"""Check a common-radius mixed point and the projection of all three radius blocks."""
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_wall_scale_repair import OUTPUT, EPS, HULL
from check_compact_wall_scale_interpolation import BASE, T, K, H, scale_forms
from check_compact_axis_residual_budget import ROOT, inherited_lock, read


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, solver_gate as gate
    import repair_compact_native_active_faces as repair

    out = BASE / "linearFamily1"
    assert not out.exists()
    source = read(OUTPUT / "result.json")
    assert source["status"] == "EXACT_LINEAR_WALL_SCALE_REPAIR" and Q(source["margin"]) == EPS
    pins = dict(source["source_sha256"])
    def pin(p):
        path = str(p.resolve().relative_to(ROOT))
        digest = gate.file_digest(p)
        assert pins.setdefault(path, digest) == digest
        return digest
    for p in (OUTPUT / "result.json", Path(__file__), HULL,
              ROOT / "research/global_formulation/compact_circuit_interpolation.md"):
        pin(p)
    ready = BASE / "ready1"
    pre = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    assert pre == source["verified_preflight"]
    assert pin(BASE / "model.json") == pre["frozen_input_sha256"]
    model = conic.read_model(BASE / "model.json")
    keys = set(model["variables"])
    assert len(keys) == 17349 and len(model["equations"]) == 12375 and len(model["blocks"]) == 133012
    d = {"": Q(1), **{k: Q(-1) for k in keys if k.startswith("E_")}}
    t = {T: Q(1)}
    a = {"flow_D9_mass": Q(1)}
    b = {"flow_E8_1_mass": Q(1)}
    forms = {
        T: [[d, {"": Q(1)}], [{"": Q(1)}, t]],
        "typed_reciprocal_arrow": [
            [t, a, b], [a, dict(a, flow_D9_energy=Q(-1)), {}], [b, {}, dict(b, flow_E8_1_energy=Q(-1))]],
        "circuit_pair_radius": [[conic.plus(t, {"": -1/K, "N_D9": 1/K-1/H})]]}
    price = conic.plus({"": K, "N_D9": H-K}, conic.times(-1, d))
    assert not any(T in eq for eq in model["equations"])
    dependent = [x for x in model["blocks"] if any(T in f for row in x["entries"] for f in row)]
    assert len(dependent) == 3 and {x["name"]: x["entries"] for x in dependent} == forms
    assert [x["entries"] for x in model["blocks"] if x["name"] == "circuit_pair_deficit"] == [[[price]]]
    record = source["attempts"][str(EPS)]
    increments = {k: {v: Q(c) for v,c in f.items()} for k,f in record["increments"].items()}
    assert set(increments) == {"wall_scale_D9_1", *(f"wall_scale_E8_{i}" for i in range(1,8))}
    assert all(T not in f for f in increments.values())
    sample_d = Q(1, 1000)
    sample = dict.fromkeys(keys, Q(0))
    for m, cap, tag, limit in ((0, K, "pureE8Cap1", "pureE8Limit2"), (1, H, "pureD9Cap1", "pureD9Limit1")):
        for name, s, w in ((tag, cap, sample_d/cap), (limit, Q(0), 1-sample_d/cap)):
            info = record["anchors"][name]
            path = OUTPUT / f"{name}_{EPS.denominator}.exact.json"
            assert pin(path) == info["sha256"] and not info["failures"]
            assert sum(info["checks"].values()) == (133012 if s else 133009)
            x = {k: Q(v) for k,v in read(path).items()}
            assert x.keys() == keys and conic.value(d, x) == s and x[T] == (1/s if s else 0)
            assert x["N_D9"] == x["flow_D9_mass"] == m and x["flow_E8_1_mass"] == 1-m
            assert x["flow_D9_energy"] == m*(1-s) and x["flow_E8_1_energy"] == (1-m)*(1-s)
            for k in keys:
                sample[k] += w*x[k]/2
    sample[T] = 1/sample_d
    old_sample = ROOT / read(ROOT / "results/compact9_circuit_interpolation1_20261226.json")["mixed_sample"]["point"]
    pin(ROOT / "results/compact9_circuit_interpolation1_20261226.json")
    assert pin(old_sample) == read(ROOT / "results/compact9_circuit_interpolation1_20261226.json")["mixed_sample"]["point_sha256"]
    old = {k: Q(v) for k,v in read(old_sample).items()}
    assert old.keys() == keys
    assert all(sample[k] == old[k] + conic.value(increments.get(k, {}), old) for k in keys)
    assert sample["N_D9"] == Q(1, 2) and conic.value(d, sample) == sample_d
    assert all(not conic.value(eq, sample) for eq in model["equations"])
    failed, checks, witnesses, _ = repair.inspect(model, model["blocks"], sample, 2)
    assert not failed and sum(checks.values()) == 133012, witnesses
    slacks = {k: conic.value(f, sample) for k, f in scale_forms().items()}
    assert min(slacks.values()) >= EPS/2
    out.mkdir()
    saved = out / "mixed.exact.json"
    conic.write_json(saved, sample)
    assert {k: Q(v) for k,v in read(saved).items()} == sample
    assert all(gate.file_digest(ROOT / k) == v for k,v in pins.items())
    conic.write_json(out / "result.json", dict(status="EXACT_WALL_SCALE_FAMILY_CHECKS",
        source_sha256=pins, verified_preflight=pre, radius_blocks=forms, upper_row=price,
        sample=dict(deficit=sample_d, radius=sample[T], mass=sample["N_D9"], slacks=slacks,
                    equations=12375, checks=checks, point_sha256=gate.file_digest(saved)),
        scientific_model_changed=False, accepted_bounds_changed=False))
    print("EXACT_WALL_SCALE_FAMILY_CHECKS", checks, flush=True)


if __name__ == "__main__":
    main()
