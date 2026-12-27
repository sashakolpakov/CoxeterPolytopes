"""Check four diameter counts along a segment of previously verified count points."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

import probe_compact_diameter_counts as count
from probe_compact_diameter_counts import ROOT, UNIT, read


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--prices", type=Path, required=True)
    p.add_argument("--measurements", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    from research.global_formulation import compact_angular_paired_balance as pairs
    out = (ROOT/args.output).resolve()
    sub = (ROOT/args.prices).resolve()
    assert all(p.is_relative_to(ROOT/"results") for p in (out, sub)) and not out.exists()
    files = {}

    def bind(path):
        f = (ROOT/path).resolve()
        h = gate.file_digest(f)
        assert files.setdefault(str(f.relative_to(ROOT)), h) == h
        return h

    bind(__file__)
    bind(sub/"result.json")
    bind(args.measurements)
    local = read(ROOT/args.measurements)
    assert local["status"] == "ANGULAR_EXTENSION_MEASUREMENTS_PASSED"
    assert local["modules"] == ["paired_balance"]
    assert all(bind(k) == h for k, h in local["source_bindings"].items())
    result = read(sub/"result.json")
    assert result["status"] == "EXTENDED_COUNT_PRICES_REPLAYED" and result["scope"] == 10
    for key in ("points.json", "source.json", "prices.json"):
        assert bind(sub/key) == result["files"][key]
    source = read(sub/"source.json")
    assert all(bind(k) == h for k, h in source["bindings"].items())
    probe = ROOT/source["arguments"][source["arguments"].index("--probe")+1]
    assert probe.resolve().parent == sub.parent
    assert bind(probe/"selection.json") == read(probe/"result.json")["files"]["selection.json"]
    sel = read(probe/"selection.json")
    assert len(sel["features"]) == 26 and set(sel["features"]) <= set(sel["equation"])
    path = sub.parent/"model.json"
    assert bind(path) == result["original"] == source["original"]
    assert gate.check_registered_input(result["original"], sub.parent/"registration/result.json")
    rows = list(pairs.rows(10))
    assert conic.digest_bytes(conic.canonical(rows)) == local["arrays"]["10"]["paired_balance"]["sha256"]
    counts = [k for kind, k, row in rows if k.startswith("diameter_count_")]
    assert len(rows) == 7 and len(counts) == 4 and all(k == "ge" for k, _, _ in rows)
    points = {k: {v: Q(a) for v, a in x.items()} for k, x in read(sub/"points.json").items()}
    for key, x in points.items():
        assert result["searches"][key]["verified"]["exact_dual_verified"]
        assert all(v > 0 for v in x.values()) and x.get("face_units_10", 0) <= 1
        if result["searches"][key]["verified"]["exact_optimum_verified"]:
            assert x.get(key, 0) == Q(result["verified_upper"][key])

    def evaluate(x):
        residuals = {tag: sum((a*x.get(v, 0) for v, a in row.items()), Q(0)) for _, tag, row in rows}
        unit = x.get(UNIT, Q(0))
        return dict(unit=unit, facets=x.get("face_units_1", 0), vertices=x.get("face_units_10", 0),
                    residuals=residuals, positive_with_four_counts=unit>0 and all(residuals[k]>=0 for k in counts))

    details = {key: evaluate(pt) for key, pt in points.items()}
    left, right = Q(0), Q(1)
    edge = "face_single_9_D9"
    candidate, replay, interval = None, None, None
    if UNIT in points and edge in points:
        for key in counts:
            a, b = (details[t]["residuals"][key] for t in (UNIT, edge))
            if a < 0 and b < 0:
                left, right = Q(1), Q(0)
                break
            if a < 0:
                left = max(left, -a/(b-a))
            if b < 0:
                right = min(right, a/(a-b))
        interval = dict(low=left, high=right, empty=left>right)
        if left <= right:
            t = left if details[UNIT]["unit"] >= details[edge]["unit"] else right
            x, y = points[UNIT], points[edge]
            if t in (0, 1):
                candidate = UNIT if t == 0 else edge
            else:
                mixed = {v: (1-t)*x.get(v, 0)+t*y.get(v, 0) for v in sorted(x.keys() | y.keys())}
                details["mixture"] = evaluate(mixed)
                candidate = "mixture"
                replay = count.evaluate(path, source["original"], {"mixture": mixed}, sel)
            assert all(details[candidate]["residuals"][k] >= 0 for k in counts)
    for key, row in details.items():
        print(key, row["unit"], row["vertices"], row["facets"], row["positive_with_four_counts"], flush=True)
    assert all(gate.file_digest(ROOT/k) == h for k, h in files.items())
    conic.write_json(out, dict(status="COUNT_PRICE_POINTS_CHECKED_ON_PAIRED_ROWS", observations=details,
        segment_parameter_on_edge_solution=interval, best_on_segment=candidate,
        endpoint_zero_fill_failures=result["original_replay"]["failed"], mixture_replay=replay,
        source_bindings=files, selected_rows_only=True, accepted_bounds_changed=False))


if __name__ == "__main__":
    main()
