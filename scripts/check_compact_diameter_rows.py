"""Evaluate the proposed paired and diameter rows on saved exact count points."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_bytes())


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument("--probes", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    from research.global_formulation import compact_angular_paired_balance as paired
    out = (ROOT/args.output).resolve()
    assert out.is_relative_to(ROOT/"results") and not out.exists()
    sources = {}

    def bind(path):
        p = (ROOT/path).resolve()
        key = str(p.relative_to(ROOT))
        digest = gate.file_digest(p)
        assert sources.setdefault(key, digest) == digest
        return digest

    bind(__file__)
    bind(args.measurements)
    local = read(ROOT/args.measurements)
    assert local["status"] == "ANGULAR_EXTENSION_MEASUREMENTS_PASSED"
    assert local["modules"] == ["paired_balance"]
    assert all(bind(k) == v for k, v in local["source_bindings"].items())
    reports = {}
    for probe in args.probes:
        p = (ROOT/probe).resolve()
        assert p.is_relative_to(ROOT/"results") and str(probe) not in reports
        bind(p/"result.json")
        result = read(p/"result.json")
        assert result["status"] == "SELECTED_COUNT_DIAGNOSTIC_CHECKED"
        for fname in ("points.json", "source.json", "selection.json", "positive/result.json", "ray/result.json"):
            assert bind(p/fname) == result["files"][fname]
        source = read(p/"source.json")
        assert all(bind(k) == v for k, v in source["sources"].items())
        assert bind(p.parent/"model.json") == result["original"] == source["original"]
        n = result["scope"]
        assert n in (9, 10) and p.parent.parent.name == f"n{n}"
        rows = list(paired.rows(n))
        assert conic.digest_bytes(conic.canonical(rows)) == local["arrays"][str(n)]["paired_balance"]["sha256"]
        counts = {k for kind, k, row in rows if k.startswith("diameter_count_")}
        assert len(counts) == 4 and len(rows) == 7 and all(kind == "ge" for kind, _, _ in rows)
        selection = read(p/"selection.json")
        assert len(selection["features"]) == 26 and set(selection["features"]) <= set(selection["equation"])
        assert result["original_replay"]["rows"] == selection["source_inequalities"]+selection["source_equations"]
        observed = {}
        points = read(p/"points.json")
        assert points.keys() == result["selected_points"].keys()
        for tag, point in points.items():
            x = {k: Q(v) for k, v in point.items()}
            assert all(a > 0 for a in x.values())
            assert 0 <= x.get(f"face_units_{n}", 0) <= 1
            if tag != "combined":
                assert result["searches"][tag]["verified"]["exact_primal_verified"]
            else:
                assert {"positive", "ray"} <= set(points)
            residual = {k: sum((x.get(v, 0)*a for v, a in row.items()), Q(0)) for _, k, row in rows}
            unit = x.get(paired.parent.UNIT, Q(0))
            assert unit == Q(result["selected_points"][tag]["unit"])
            assert residual["diameter_count_edges"] == Q(result["selected_points"][tag]["edges"])-2*unit
            passes = unit > 0 and min(residual[k] for k in counts) >= 0
            observed[tag] = dict(unit=unit, residuals=residual, positive_and_all_four_counts=passes,
                                 original_zero_fill_failures=result["original_replay"]["failed"][tag])
            print(n, tag, "positive and all counts", passes, "unit", unit, flush=True)
        reports[str(probe)] = dict(scope=n, observed=observed,
            selection_only=True, unmeasured_coordinates_set_to_zero=True)
    assert all(gate.file_digest(ROOT/key) == h for key, h in sources.items())
    conic.write_json(out, dict(status="SAVED_COUNT_POINTS_RECHECKED_ON_NEW_ROWS",
        source_bindings=sources, reports=reports, full_feasibility_claimed=False, accepted_bounds_changed=False))


if __name__ == "__main__":
    main()
