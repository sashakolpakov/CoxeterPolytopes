"""Join marked facet LP records made at different lower height thresholds.

The same original F, greatest wall and maximizing vertex work at every
smaller threshold. Match the whole labelled incidence type, including
the marked node. An incomplete record contributes only its finished cases.
"""
from argparse import ArgumentParser
from functools import lru_cache
from pathlib import Path
import json
import os
import re

import check_compact_energy_scope as energy
import check_compact_marked_heavy as ridge
import check_compact_marked_scope as mark
import check_compact_wall_scope as wall

ROOT = wall.ROOT


def location(path):
    path = path.resolve()
    assert path.is_relative_to(ROOT/"results")
    return str(path.relative_to(ROOT))


def sources():
    names = [Path(p.__file__) for p in (energy, ridge, mark, wall)] + [Path(__file__)]
    descriptions = ("compact_marked_wall.md", "compact_walls/marked_ridges.md",
                    "compact_walls/projections.md", "compact_walls/simple_pair.md",
                    "compact_walls/gale_prices.md")
    names.extend(ROOT/"research/global_formulation"/s for s in descriptions)
    return {str(p.resolve().relative_to(ROOT)): wall.digest(p) for p in names}


def lifts(control, inputs, count):
    """Require the new positive lift when its checker is present."""
    text = json.loads(control.read_bytes())["stdout"].splitlines()
    for suffix, pattern in (
        ("gale_price.hpp", r"GALE_LIFT 41 corners [1-9]\d* missing [1-9]\d* rays [1-9]\d* LPs "
                            r"[1-9]\d* pivots [1-9]\d* prices [1-9]\d* first"),
        ("continuation_lp.hpp", r"TURN_LIFT 328 axes [1-9]\d* rows [1-9]\d* retained")):
        if wall.HERE+suffix in inputs:
            assert sum(bool(re.fullmatch(pattern, row)) for row in text) == count


def project(n, h, bundles, freeze=False):
    initial = sources()
    table = lru_cache(None)(mark.table)
    expected = table(n, h)
    covered, proofs, attempted, logs = {}, [], set(), {}
    assert bundles
    for k, (height, archive, example, *paths) in enumerate(bundles):
        assert 354 <= height <= h and paths
        if freeze and k+1 == len(bundles):
            inputs = wall.hashes()
            count = energy.control(example, inputs)
            lifts(example, inputs, count)
            wall.snapshot(archive, inputs)
        ref = mark.project(n, height, paths, archive, example)
        lifts(example, ref["inputs"], ref["positive_lifts"])
        assert len(ref["logs"]) == len(paths)
        for key, sha in ref["logs"].items():
            assert key not in logs
            logs[key] = sha
        assert set(expected) <= table(n, height).keys()
        for name in expected:
            assert expected[name] == table(n, height)[name]
        for name, entry in ref["covered"].items():
            if name in expected and name not in covered:
                covered[name] = [height, *entry]
        attempted.update(set(expected)-set(ref["unattempted"]))
        proofs.append(dict(threshold=height, archive=location(archive),
                           archive_sha256=wall.digest(archive), control=ref["control"],
                           control_sha256=ref["control_sha256"], logs=sorted(ref["logs"]),
                           lifts=ref["positive_lifts"], libraries=ref["libraries"]))
    skipped = {}
    for name in sorted(expected.keys()-covered.keys()):
        reason = ridge.restrictions(name, n, h)
        if reason:
            skipped[name] = reason
    todo = expected.keys()-covered.keys()-skipped.keys()
    assert len(expected) == len(covered)+len(skipped)+len(todo)
    assert sources() == initial
    assert all(wall.digest(ROOT/p) == sha for p, sha in logs.items())
    return dict(status="PARTIAL_COVERAGE" if todo else "FULL_FAMILY_COVERAGE",
                dimension=n, height_per_1000=h, floor7_per_1000=800, floor8_per_10000=8500,
                cases=len(expected), covered=covered, ridge_prices=skipped, uncovered=sorted(todo),
                unattempted=sorted(todo-attempted), logs=logs, versions=proofs, sources=initial,
                positive_lifts=min(p["lifts"] for p in proofs),
                source_review="pending", accepted_bounds_changed=False)


def verify(report):
    bundles = [(v["threshold"],ROOT/v["archive"],ROOT/v["control"],*(ROOT/p for p in v["logs"]))
               for v in report["versions"]]
    actual = project(report["dimension"], report["height_per_1000"], bundles)
    assert actual == report
    return actual


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--dimension",type=int,required=True,choices=[9,10])
    ap.add_argument("--height",type=int,required=True)
    ap.add_argument("--bundle",action="append",nargs="+",required=True)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--freeze-last",action="store_true")
    args = ap.parse_args()
    out = args.output.resolve()
    where = location(out)
    assert not out.exists()
    bundles = [(int(v[0]),*map(Path,v[1:])) for v in args.bundle]
    report = project(args.dimension, args.height, bundles, args.freeze_last)
    with out.open("x") as file:
        json.dump(report,file,sort_keys=True,indent=2)
        file.write("\n")
    assert json.loads(out.read_bytes()) == report
    print(json.dumps(dict(output=where, sha256=wall.digest(out), status=report["status"],
                          dimension=args.dimension, height=args.height, cases=report["cases"],
                          local=len(report["covered"]), ridge=len(report["ridge_prices"]),
                          uncovered=len(report["uncovered"]), first=report["uncovered"][:18])))


if __name__ == "__main__":
    main()
