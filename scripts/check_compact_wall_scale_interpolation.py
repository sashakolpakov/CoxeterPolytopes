"""Certify the endpoint interpolation and reciprocal radius in the wall scale SDP."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import NINE, ROOT, inherited_lock, read, verified_point


BASE = NINE / "wallScale1sdp"
PARENT = NINE / "circuitPair1sdp"
T = "strict_cosh_squared_radius"
K = Q(2, 375)
H = Q(10000, 1212201)
STATUS = "EXACT_WALL_SCALE_INTERPOLATION_CHECKS"


def scale_forms():
    """Reconstruct the ten scalar forms directly from the wall scale inequalities."""
    def row(kind, axis, c):
        return {f"wall_scale_{kind}_{axis}": c, f"N_{kind}": -c,
                f"Y_{kind}_{axis}": 2*c, f"normal_product_{kind}_{axis}_{axis}": Q(-1)}

    forms = {f"E8_{i}": row("E8", i, Q(5, 4)) for i in range(8)}
    forms["D9_1"] = row("D9", 1, Q(1))
    forms["long_refined"] = dict(forms["E8_4"], transverse_E8_4_3=-Q(4, 5))
    return forms


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions and --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, solver_gate as gate
    import repair_compact_native_active_faces as repair

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--e8", "--e8-limit", default="pureE8Limit1")
    parser.add_argument("--d9", "--d9-limit", default="pureD9Limit1")
    parser.add_argument("--e8-cap", default="pureE8Cap1")
    parser.add_argument("--d9-cap", default="pureD9Cap1")
    args = parser.parse_args()
    out = args.out.resolve()
    sample = out.with_name(out.stem + "_mixed.exact.json")
    assert out.parent == ROOT / "results" and not out.exists() and not sample.exists()
    for tag in (args.e8, args.d9, args.e8_cap, args.d9_cap):
        assert tag.isalnum() and (BASE / tag).resolve().parent == BASE

    pins = {}

    def bind(path, expected=None):
        key = str(path.resolve().relative_to(ROOT))
        digest = gate.file_digest(path)
        assert expected is None or digest == expected, key
        assert pins.setdefault(key, digest) == digest, key
        return digest

    for module in (conic, gate, repair, repair.exact):
        bind(Path(module.__file__))
    bind(Path(__file__))
    bind(ROOT / "scripts/check_compact_axis_residual_budget.py")
    bind(ROOT / "scripts/register_compact_edge_dominance.py")
    bind(ROOT / "scripts/register_compact_wall_scale.py")
    bind(ROOT / "research/global_formulation/compact_wall_scale_rows.py")
    for note in ("wall_scale_model", "wall_scale_difference", "circuit_interpolation"):
        bind(ROOT / "research/global_formulation" / f"compact_{note}.md")

    ready = BASE / "ready1"
    checked = gate.verify_native(ready / "input.dat-s", ready / "solver_ready.json")
    digest = bind(BASE / "model.json", checked["frozen_input_sha256"])
    registration = BASE / "registration/result.json"
    bind(registration)
    record = read(registration)
    assert record["new_input_sha256"] == digest and record["all_parent_constraints_retained"]
    parent_sha = bind(PARENT / "model.json", record["parent_input_sha256"])
    bind(PARENT / "result.json")
    parent = read(PARENT / "result.json")
    assert parent["model_sha256"] == parent_sha and parent["cones"] == 133002
    model = conic.read_model(BASE / "model.json")
    eqs = model["equations"]
    names = set(model["variables"])
    assert len(names) == parent["variables"] == 17349
    assert len(eqs) == parent["equations"] == 12375 and all(T not in e for e in eqs)
    assert len(model["blocks"]) == 133012
    added = model["blocks"][parent["cones"]:]
    rows = scale_forms()
    assert added == [dict(name="wall_scale_difference_" + key, entries=[[row]])
                     for key, row in sorted(rows.items())]

    one = {"": Q(1)}
    d = {"": Q(1), **{n: Q(-1) for n in names if n.startswith("E_")}}
    t = {T: Q(1)}
    mass = {"N_D9": Q(1)}
    u = {"flow_D9_mass": Q(1)}
    v = {"flow_E8_1_mass": Q(1)}
    forms = {
        T: [[d, one], [one, t]],
        "typed_reciprocal_arrow": [
            [t, u, v], [u, dict(u, flow_D9_energy=Q(-1)), {}],
            [v, {}, dict(v, flow_E8_1_energy=Q(-1))]],
        "circuit_pair_radius": [[conic.plus(t, {"": -1/K}, conic.times(1/K - 1/H, mass))]]}
    price = [[conic.plus({"": K}, conic.times(H-K, mass), conic.times(-1, d))]]
    blocks = []
    matched = set()
    hits = 0
    for block in model["blocks"]:
        name, entries = block["name"], block["entries"]
        if name == "circuit_pair_deficit":
            assert entries == price
            hits += 1
        if any(T in entry for row in entries for entry in row):
            assert name not in matched and entries == forms[name]
            matched.add(name)
        else:
            blocks.append(block)
    assert hits == 1 and matched == set(forms) and len(blocks) == 133009
    reduced = dict(model, blocks=blocks)

    def check_flow(p, m, deficit):
        assert set(p) == names and conic.value(d, p) == deficit
        assert p["N_D9"] == p["flow_D9_mass"] == m
        assert p["N_E8"] == p["flow_E8_1_mass"] == 1-m
        assert p["flow_D9_energy"] == m*(1-deficit)
        assert p["flow_E8_1_energy"] == (1-m)*(1-deficit)
        slacks = {key: conic.value(row, p) for key, row in rows.items()}
        assert min(slacks.values()) >= 0
        return slacks

    anchors = {}
    points = {}
    for m, cap, tag, limit in ((0, K, args.e8_cap, args.e8), (1, H, args.d9_cap, args.d9)):
        pt, cert, paths = verified_point(BASE / tag, gate)
        assert cert["verified_preflight"] == checked and cert["reloaded_original_checked"]
        for path in paths:
            bind(path)
        cap_slacks = check_flow(pt, m, cap)
        assert pt[T] == 1/cap

        edge = BASE / limit / "original_point.exact.json"
        bind(edge.parent / "result.json")
        limit_record = read(edge.parent / "result.json")
        assert limit_record["verified_preflight"] == checked
        limit_sha = bind(edge, limit_record["original_point_sha256"])
        z = {k: Q(x) for k, x in read(edge).items()}
        limit_slacks = check_flow(z, m, Q(0))
        assert z[T] == 0  # Placeholder only. The product constraint excludes D = 0.
        failed, methods, witnesses, _ = repair.inspect(reduced, blocks, z, 1)
        assert not failed and sum(methods.values()) == 133009, witnesses
        anchors[tag] = dict(cap=cap, mass=m, limit=limit, limit_checks=methods,
                            limit_equations=len(eqs), limit_point_sha256=limit_sha,
                            attaining_point_sha256=cert["original_point_sha256"],
                            cap_scale_slacks=cap_slacks, limit_scale_slacks=limit_slacks,
                            zero_deficit_is_feasible=False)
        points[m] = z, pt, cap

    # Interpolate the two sections at one common deficit, then restore t separately.
    sample_d = Q(1, 1000)
    mixed = {k: sum((1-sample_d/cap)*z[k] + (sample_d/cap)*p[k]
                    for z, p, cap in points.values()) / 2 for k in names if k != T}
    mixed[T] = 1/sample_d
    slacks = check_flow(mixed, Q(1, 2), sample_d)
    failed, counts, witnesses, _ = repair.inspect(model, model["blocks"], mixed, 3)
    assert not failed and sum(counts.values()) == 133012, witnesses
    conic.write_json(sample, mixed)
    assert {k: Q(x) for k, x in read(sample).items()} == mixed
    assert all(gate.file_digest(ROOT / k) == v for k, v in pins.items())
    conic.write_json(out, dict(status=STATUS, source_sha256=pins, parent_sha256=parent_sha,
        verified_preflight=checked, anchors=anchors, all_radius_blocks=forms, deficit_price=price,
        wall_scale_rows=rows, mixed_sample=dict(D=sample_d, radius=mixed[T], mass=mixed["N_D9"],
            equations=len(eqs), checks=counts, scale_slacks=slacks,
            point=str(sample.relative_to(ROOT)), point_sha256=gate.file_digest(sample)),
        scientific_model_changed=False, accepted_bounds_changed=False))
    print(STATUS, counts, flush=True)


if __name__ == "__main__":
    main()
