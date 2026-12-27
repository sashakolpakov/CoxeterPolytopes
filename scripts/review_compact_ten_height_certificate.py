"""Read the published model arrays and reconstruct the dimension-ten dual."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
import os

from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    inherited_lock()
    base = ROOT / "results/compact_distance_20261223/n10"
    final = base / "height1lp"
    inputs = {}

    def read(path):
        data = path.read_bytes()
        inputs[str(path.relative_to(ROOT))] = sha256(data).hexdigest()
        return json.loads(data)

    model = read(final / "model.json")
    parent = read(base / "wall95lp/model.json")
    registration = read(final / "registration/result.json")
    assert registration["new_input_sha256"] == inputs[str((final / "model.json").relative_to(ROOT))]
    assert registration["parent_input_sha256"] == inputs[str((base / "wall95lp/model.json").relative_to(ROOT))]
    assert model["variables"] == parent["variables"]
    assert model["equations"] == parent["equations"]
    labels = model["metadata"]["equality_labels"]
    assert labels == parent["metadata"]["equality_labels"] and len(labels) == len(set(labels))
    equations = dict(zip(labels, model["equations"], strict=True))
    blocks = {b["name"]: b["entries"] for b in model["blocks"]}
    assert len(blocks) == len(model["blocks"])
    extra = dict(blocks)
    for b in parent["blocks"]:
        assert extra.pop(b["name"]) == b["entries"]
    expected = {}
    for small in range(3):
        group = f"0_{small}"
        row = {f"bin_{group}": "-1", f"slot_{group}_2": "1"}
        if small:
            row[f"slot_{group}_1"] = "1"
        expected[f"opposite_distance_10000_{group}"] = [[row]]
    assert extra == expected

    dual = read(final / "lower.json")
    total = defaultdict(Fraction)

    def add(row, weight):
        for key, value in row.items():
            total[key] += weight * Fraction(value)

    for name, weight, test in dual["cone_terms"]:
        assert test is None and Fraction(weight) >= 0
        ((row,),) = blocks[name]
        add(row, Fraction(weight))
    for name, weight in dual["equality_multipliers"].items():
        add(equations[name], Fraction(weight))
    energies = [v for v in model["variables"] if v.startswith("E_")]
    assert "" not in model["variables"] and "radius_mass" not in model["variables"]
    assert {k: v for k, v in total.items() if v} == {"": -1, **dict.fromkeys(energies, 1)}
    # Homogenize the constant and add M - sum(T_D) - 1 from the unit centre.
    total["radius_mass"] = total.pop("")
    add({"radius_mass": 1, "": -1, **dict.fromkeys(energies, -1)}, 1)
    scaled = {k: str(v) for k, v in total.items() if v}
    assert scaled == {"": "-1"} == read(final / "scaled.json")["scaled_sum"]

    ambient_path = ROOT / "results/compact_energy10galea2_20261225.json"
    ambient = json.loads(read(ambient_path)["stdout"])
    expected_types = {"A10", "B10", "D10", "A9:1", "B9:1", "D9:1"}
    for large in ("A8", "B8", "D8", "E8"):
        expected_types.update(f"{large}:{m}" for m in (3, 4, 5, 7, 8, 9))
    assert set(ambient["covered"]) == expected_types
    assert not ambient["uncovered"] and not ambient["unattempted"]
    parent_proof = json.loads(read(ROOT / "results/compact_cwscope3_20261223.json")["stdout"])
    assert set(parent_proof["covered"]) == expected_types
    radius = Fraction(parent_proof["energy_per_10000"], 10000)
    assert radius == Fraction(19, 20)
    diameter_cosh = (11 / (1 - radius) - 1) / 10
    assert diameter_cosh == Fraction(219, 10)
    assert ambient["centre"] == "near_diameter"
    assert Fraction(ambient["ambient_floor_per_10000"], 10000) < 1 - 1 / diameter_cosh**2
    marked = read(ROOT / "results/compact_mr10h420v4_data_20261225.json")
    assert marked["height_per_1000"] == ambient["height_per_1000"] == 420
    assert not marked["uncovered"] and not marked["unattempted"]
    direct, ridge = set(marked["covered"]), set(marked["ridge_prices"])
    assert direct.isdisjoint(ridge) and len(direct | ridge) == marked["cases"] == 5037
    print(json.dumps(dict(
        status="EXACT_DIMENSION_TEN_AGGREGATION_REVIEW",
        original_variables=len(model["variables"]), original_cones=len(blocks),
        extra_cones=sorted(extra), scaled_sum=scaled, ambient_types=len(expected_types),
        direct_marked=len(direct), ridge_marked=len(ridge), diameter_cosh_lower=str(diameter_cosh),
        source_sha256=inputs,
    ), sort_keys=True))


if __name__ == "__main__":
    main()
