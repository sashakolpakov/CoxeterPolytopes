"""Check the scale difference inequalities on the saved circuit interpolation hull."""
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT, NINE, inherited_lock, read, verified_point


BASE = NINE / "circuitPair1sdp"
RECEIPT = ROOT / "results/compact9_circuit_interpolation1_20261226.json"
OUT = ROOT / "results/compact9_wall_scale_difference_20261226.json"


def controls():
    # phi > 8/5, sqrt(3) < 7/4. The two D7 rows give (1/ell, h/ell).
    assert Q(11, 5)**2 < 5 and 2 / Q(8, 5) == Q(5, 4)
    assert 3 < Q(7, 4)**2 and 3*Q(5, 29) + Q(2, 5)*Q(7, 4) < Q(5, 4)
    for offset, k2 in [(Q(1), Q(1, 2)), (Q(1, 2), Q(1, 8))]:
        assert k2 / offset**2 == Q(1, 2) > 1 - Q(64, 79)
        assert k2 < offset**2  # 1 + sqrt(k2) < 2g + offset for g >= 1/2
    # Coefficients of h^2, ha, a^2 after substituting ell=h+a, using phi >= 8/5.
    b = Q(8, 5)
    assert (4*(1+b)-4*(1+b), 8*b-4*(1+b), 4*b-(1+b)) == (0, 4*(b-1), 3*b-1)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, solver_gate as gate

    assert not OUT.exists()
    controls()
    pins = {}
    def bind(path, expected=None):
        key = str(path.resolve().relative_to(ROOT))
        digest = gate.file_digest(path)
        assert expected is None or digest == expected, key
        assert pins.setdefault(key, digest) == digest
    bind(Path(__file__))
    bind(RECEIPT)
    source = read(RECEIPT)
    assert source["status"] == "EXACT_CIRCUIT_INTERPOLATION_CHECKS"
    for name, digest in source["source_sha256"].items():
        bind(ROOT / name, digest)
    for name in ("wall_scale_difference.md", "diameter_pair.md", "joint_angles.md",
                 "e8_opening_rows.md", "e8_long_tip_transverse_budget.md", "d9_opening_rows.md",
                 "d9_second_disjoint_gap.md", "wall_scales.py", "transverse.py"):
        bind(ROOT / "research/global_formulation" / ("compact_" + name))

    def row(kind, i, c):
        return {f"wall_scale_{kind}_{i}": c, f"N_{kind}": -c,
                f"Y_{kind}_{i}": 2*c, f"normal_product_{kind}_{i}_{i}": Q(-1)}
    rows = {f"E8_{i}": row("E8", i, Q(5, 4)) for i in range(8)}
    rows["D9_1"] = row("D9", 1, Q(1))
    rows["long_refined"] = conic.plus(rows["E8_4"], {"transverse_E8_4_3": -Q(4, 5)})
    rows["S"] = conic.plus(rows["E8_4"], rows["D9_1"])
    assert all("strict_cosh_squared_radius" not in r for r in rows.values())

    prices = {}
    def price(tag, point, mass, deficit):
        assert point["N_D9"] == mass and point["N_E8"] == 1-mass
        assert 1-sum(x for k, x in point.items() if k.startswith("E_")) == deficit
        values = {name: conic.value(r, point) for name, r in rows.items()}
        assert values["S"] == values["E8_4"] + values["D9_1"]
        prices[tag] = values
        print(tag, {k: float(x) for k, x in values.items() if x < 0}, flush=True)

    for mass, kind, cap, limit in [(0, "E8", Q(2, 375), "pureE8Limit2"),
                                     (1, "D9", Q(10000, 1212201), "pureD9Limit1")]:
        tag = "pure" + kind + "Cap1"
        assert source["anchors"][tag]["limit"] == limit
        for key, deficit in [(tag, cap), (limit, Q(0))]:
            path = BASE / key / "original_point.exact.json"
            assert str(path.relative_to(ROOT)) in source["source_sha256"]
            price(key, {k: Q(x) for k, x in read(path).items()}, mass, deficit)
    pt, cert, paths = verified_point(BASE / "pureE8Fit1", gate)
    assert cert["verified_preflight"] == source["verified_preflight"]
    for path in paths:
        bind(path)
    price("pureE8Fit1", pt, 0, Q(1, 200))
    maximum = max(v["S"] for v in prices.values())
    assert maximum < 0, maximum
    sample = source["mixed_sample"]
    path = ROOT / sample["point"]
    bind(path, sample["point_sha256"])
    price("mixed_sample", {k: Q(x) for k, x in read(path).items()}, Q(1, 2), Q(1, 1000))
    for key, val in prices["mixed_sample"].items():
        expected = Q(0)
        for kind, limit, cap in [("E8", "pureE8Limit2", Q(2, 375)),
                                 ("D9", "pureD9Limit1", Q(10000, 1212201))]:
            w = Q(1, 1000)/cap
            expected += ((1-w)*prices[limit][key] + w*prices["pure"+kind+"Cap1"][key])/2
        assert val == expected <= maximum if key == "S" else val == expected
    assert all(gate.file_digest(ROOT / k) == d for k, d in pins.items())
    conic.write_json(OUT, dict(status="EXACT_WALL_SCALE_INTERPOLATION_SEPARATION",
        source_sha256=pins, rows=rows, slacks=prices, maximum_S_on_five_anchor_hull=maximum,
        scientific_model_changed=False, accepted_bounds_changed=False))


if __name__ == "__main__":
    main()
