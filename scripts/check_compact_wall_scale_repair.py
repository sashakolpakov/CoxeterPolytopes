"""Test one linear change of mean scales on all five parent anchors."""
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_wall_scale_interpolation import BASE, PARENT, T, K, H, scale_forms
from check_compact_axis_residual_budget import ROOT, inherited_lock, read

HULL = ROOT / "results/compact9_wall_scale_difference_20261226.json"
OUTPUT = BASE / "linearRepair1"
EPS = Q(1, 4096)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, solver_gate as gate
    import repair_compact_native_active_faces as repair

    pins = {}
    def bind(p, expected=None):
        key = str(p.resolve().relative_to(ROOT))
        actual = gate.file_digest(p)
        assert expected is None or expected == actual, key
        assert pins.setdefault(key, actual) == actual
        return actual

    for p in [Path(__file__), Path(conic.__file__), Path(gate.__file__), Path(repair.__file__),
              Path(repair.exact.__file__), ROOT / "scripts/check_compact_wall_scale_interpolation.py",
              ROOT / "research/global_formulation/compact_wall_scale_model.md", HULL]:
        bind(p)
    source = read(HULL)
    assert source["status"] == "EXACT_WALL_SCALE_INTERPOLATION_SEPARATION"
    for name, digest in source["source_sha256"].items():
        bind(ROOT / name, digest)
    ready = BASE / "ready1"
    pre = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    digest = bind(BASE / "model.json", pre["frozen_input_sha256"])
    registration = BASE / "registration/result.json"
    bind(registration)
    gate.check_registered_input(digest, registration)
    bind(PARENT / "model.json", read(registration)["parent_input_sha256"])
    model = conic.read_model(BASE / "model.json")
    forms = scale_forms()
    assert len(model["blocks"]) == 133012 and len(model["equations"]) == 12375
    assert model["blocks"][-10:] == [dict(name="wall_scale_difference_"+k, entries=[[f]])
                                    for k, f in sorted(forms.items())]
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    assert all(T not in e for e in model["equations"])
    independent = [b for b in blocks if not any(T in f for row in b["entries"] for f in row)]
    assert len(independent) == 133009
    assert {b["name"] for b in blocks if any(T in f for row in b["entries"] for f in row)} == {
        T, "typed_reciprocal_arrow", "circuit_pair_radius"}
    partial = dict(model, blocks=independent)
    OUTPUT.mkdir()
    report = {}
    for margin in (EPS, Q(0)):
        changes = {}
        for label, row in forms.items():
            if label in {"E8_0", "E8_4"}:
                continue
            key, = [k for k in row if k.startswith("wall_scale_")]
            mass, = [k for k in row if k.startswith("N_")]
            assert key not in changes and row[key] > 0
            changes[key] = conic.times(1/row[key], conic.plus({mass: margin}, conic.times(-1, row)))
        assert len(changes) == 8
        results = {}
        report[str(margin)] = dict(increments=changes, anchors=results)
        for tag, d, m in (("pureE8Limit2", 0, 0), ("pureE8Cap1", K, 0), ("pureE8Fit1", Q(1, 200), 0),
                          ("pureD9Limit1", 0, 1), ("pureD9Cap1", H, 1)):
            path = PARENT / tag / "original_point.exact.json"
            assert str(path.relative_to(ROOT)) in source["source_sha256"]
            pt = {k: Q(x) for k, x in read(path).items()}
            assert set(pt) == set(model["variables"])
            assert pt["N_D9"] == m and pt["N_E8"] == 1-m
            assert pt["flow_D9_mass"] == m and pt["flow_E8_1_mass"] == 1-m
            assert pt["flow_D9_energy"] == m*(1-d) and pt["flow_E8_1_energy"] == (1-m)*(1-d)
            assert pt[T] == (1/d if d else 0) and 1-sum(x for k,x in pt.items() if k.startswith("E_")) == d
            assert all(conic.value(f, pt) == Q(source["slacks"][tag][k]) for k,f in forms.items())
            delta = {k: conic.value(f, pt) for k, f in changes.items()}
            assert min(delta.values()) >= 0
            new = {k: x+delta.get(k, 0) for k,x in pt.items()}
            slacks = {k: conic.value(f, new) for k, f in forms.items()}
            assert all(x >= margin*(m if k == "D9_1" else 1-m) for k,x in slacks.items())
            assert all(not conic.value(eq, new) for eq in model["equations"])
            tested = blocks if d else independent
            failed, counts, witness, _ = repair.inspect(model if d else partial, tested, new, 2)
            results[tag] = dict(deficit=d, D9_mass=m, changes=delta, slacks=slacks,
                                equations=12375, checks=counts, failures=witness)
            print(margin, tag, counts, [b["name"] for b in failed], flush=True)
            if failed:
                break
            assert sum(counts.values()) == len(tested)
            saved = OUTPUT / (tag+"_"+str(margin.denominator)+".exact.json")
            conic.write_json(saved, new)
            assert {k: Q(v) for k,v in read(saved).items()} == new
            results[tag]["sha256"] = bind(saved)
        else:
            break
    success = len(results) == 5 and not failed
    assert all(gate.file_digest(ROOT / k) == v for k,v in pins.items())
    conic.write_json(OUTPUT / "result.json", dict(
        status="EXACT_LINEAR_WALL_SCALE_REPAIR" if success else "LINEAR_REPAIR_UNRESOLVED",
        margin=margin if success else None, attempts=report, source_sha256=pins, verified_preflight=pre,
        zero_deficit_feasible=False, accepted_bounds_changed=False, scientific_model_changed=False))


if __name__ == "__main__":
    main()
