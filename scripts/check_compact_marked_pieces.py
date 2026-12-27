"""Verify complete subdivisions of two isolated marks on unmarked D diagrams."""
import argparse
import json
import os
import re
from pathlib import Path

import check_compact_energy_scope as energy
import check_compact_marked_scope as mark
import check_compact_marked_union as full
import check_compact_wall_scope as wall

ROOT = wall.ROOT
LOC = full.location
LEAVES = {"D8+A1.9": (7, 8), "D7+A1+A1.8": (6, 7)}
OPTIONS = set("""phase facet facet_level facet_two facet_full facet_power rotation
    b7 b8 labels slices jumps steps step_rounds step_width step_margin seconds
    fan memo depth thin fast sparse_shift interim budget cap_rounds high""".split())


def source_files():
    files = [Path(__file__), ROOT/wall.HERE/"crossing_the_mark.md",
             ROOT/wall.HERE/"marked_rays.md"]
    return full.sources() | {str(f.resolve().relative_to(ROOT)): wall.digest(f) for f in files}


def inherited(path):
    job = json.loads(path.read_bytes())
    assert job["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    cmd = job["command"]
    assert ROOT/cmd[0] == Path(full.__file__).resolve()
    assert job["checker_sha256"] == wall.digest(ROOT/cmd[0])
    summary = json.loads(job["stdout"])
    data = ROOT/summary["output"]
    assert LOC(data) == summary["output"] == cmd[cmd.index("--output")+1]
    assert wall.digest(data) == summary["sha256"]
    table = full.verify(json.loads(data.read_bytes()))
    assert table["dimension"] == 9 and table["height_per_1000"] == summary["height"]
    assert table["cases"] == summary["cases"] and summary["status"] == table["status"]
    assert len(table["uncovered"]) == summary["uncovered"]
    return table, {LOC(path): wall.digest(path), LOC(data): wall.digest(data)}


def cases(path, inputs, expected, h):
    record = json.loads(path.read_bytes())
    assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    cmd = record["command"]
    assert cmd[0] == wall.DRIVER and record["checker_sha256"] == inputs[wall.DRIVER]
    lines = record["stdout"].splitlines()
    meta = json.loads(lines[0])
    assert meta["input_sha256"] == inputs and meta["arguments"] == cmd[1:]
    names = cmd[1].split(",")
    assert len(set(names)) == len(names) > 0 and set(names) <= LEAVES.keys()
    options = {}
    for item in cmd[2:]:
        key, value = item.split("=", 1)
        assert key not in options
        if key != "region":
            assert key in OPTIONS and re.fullmatch(r"[0-9]+", value)
            value = int(value)
        options[key] = value
    assert options["phase"] == 5 and options["facet"] == h
    assert options["facet_power"] == 2 and options["facet_full"] == 0
    assert all(options.get(k, 0) in (0, 1) for k in ("facet_level", "facet_two"))
    assert 0 <= options.get("rotation", 0) <= 3
    assert options.get("b7", 607) <= 800 and options.get("b8", 6975) <= 8500
    assert options.get("high", 4096) <= 2**24 and 1 <= options.get("slices", 4) <= 65536
    cutoff = options.get("labels", 9)
    assert 6 <= cutoff <= 20
    code = options["region"]
    steps = wall.parse_region(code, 9, cutoff)
    assert steps and all("T" not in name for name, bit in steps)
    assert lines[-1] == "Completed geometric checks. Inspect each scope for open boxes."
    starts = [i for i, text in enumerate(lines) if text.startswith("marked ")]
    assert len(starts) == len(names) and starts[0] == 1
    starts.append(len(lines)-1)
    for name, start, stop in zip(names, starts, starts[1:]):
        axis = int(name.split(".")[1])
        assert all(not t.startswith(str(axis)) for t, b in steps)
        mask = 511 ^ (1 << (axis-1))
        a, b = LEAVES[name]
        assert lines[start] == (f"marked {name} rank 9 axis {axis} test {h}/1000 remaining "
                                f"{mask} bonds "+expected[name]).rstrip()
        assert lines[start+1] == f"facet condition {code} ordered {a} {b}"
        assert re.fullmatch(r"facet prices \d+ rays \d+ gains \d+ departures \d+ continuations",
                            lines[stop-3])
        match = re.fullmatch(
            r"facet profiles (\d+) active (\d+)/(\d+) nodes (\d+) boxes (\d+) open (\d+) "
            r"tests (\d+) shifted (\d+) exact (\d+) seconds ([0-9.e+-]+)", lines[stop-2])
        assert match
        if lines[stop-1] == "FACET_PART_COVERED":
            assert stop == start+5 and not int(match[6])
            yield name, cutoff, steps, dict(path=LOC(path), region=code, height=h,
                                             nodes=int(match[4]), boxes=int(match[5]))
        else:
            assert lines[stop-1] == "FACET_PART_STOPPED"


def project(parent, h, bundles, freeze=False):
    sources = source_files()
    base, receipts = inherited(parent)
    h0 = base["height_per_1000"]
    assert h0 <= h <= 550 and bundles
    tables = {z: mark.table(9, z) for z in {h0, h, *(k[0] for k in bundles)}}
    expected = tables[h]
    assert all(h0 <= z <= h and all(t[k] == v for k, v in expected.items())
               for z, t in tables.items())
    covered = {key: note for key, note in base["covered"].items() if key in expected}
    versions, logs = list(base["versions"]), dict(base["logs"])
    groups = {}
    for i, (test, archive, control, *paths) in enumerate(bundles):
        assert paths
        if freeze and i+1 == len(bundles):
            current = wall.hashes()
            energy.control(control, current)
            wall.snapshot(archive, current)
        inputs = wall.archived_hashes(archive)
        count = energy.control(control, inputs)
        full.lifts(control, inputs, count)
        text = json.loads(control.read_bytes())["stdout"].splitlines()
        for pattern in (r"FACET_RAY_LIFT [1-9]\d* prices", r"FACET_ORDER_LIFT [1-9]\d* pairs",
                        r"RELEASE_LIFT [1-9]\d* tested [1-9]\d* shadows"):
            assert sum(bool(re.fullmatch(pattern, s)) for s in text) == count
        group = dict(threshold=test, archive=LOC(archive), archive_sha256=wall.digest(archive),
                     control=LOC(control), control_sha256=wall.digest(control), lifts=count,
                     logs=sorted(map(LOC, paths)), pieces=True)
        versions.append(group)
        for path in paths:
            assert LOC(path) not in logs
            logs[LOC(path)] = wall.digest(path)
            for name, cut, steps, note in cases(path, inputs, tables[test], test):
                key = (name, group["archive_sha256"], cut)
                groups.setdefault(key, {}).setdefault(steps, note)
    pieces = {}
    for (name, code, cut), records in groups.items():
        if name not in expected or name in covered:
            continue
        joined = wall.join_regions(records)
        pieces.setdefault(name, []).extend(records.values())
        if joined:
            covered[name] = dict(archive_sha256=code, cutoff=cut, regions=joined)
    ridge = {}
    for name in sorted(expected.keys()-covered.keys()):
        reason = full.ridge.restrictions(name, 9, h)
        if reason:
            ridge[name] = reason
    todo = sorted(expected.keys()-covered.keys()-ridge.keys())
    assert len(expected) == len(covered)+len(ridge)+len(todo)
    assert sources == source_files()
    assert all(wall.digest(ROOT/key) == digest for key, digest in (receipts | logs).items())
    return dict(status="PARTIAL_COVERAGE" if todo else "FULL_FAMILY_COVERAGE",
                dimension=9, height_per_1000=h, cases=len(expected), covered=covered,
                floor7_per_1000=800, floor8_per_10000=8500, ridge_prices=ridge,
                uncovered=todo, completed_pieces=pieces, parent=LOC(parent),
                receipts=receipts, logs=logs, versions=versions, sources=sources,
                positive_lifts=min(v["lifts"] for v in versions),
                source_review="pending", accepted_bounds_changed=False)


def verify(report):
    bundles = [(v["threshold"], ROOT/v["archive"], ROOT/v["control"], *(ROOT/p for p in v["logs"]))
               for v in report["versions"] if v.get("pieces")]
    actual = project(ROOT/report["parent"], report["height_per_1000"], bundles)
    assert actual == report
    return actual


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parent", type=Path, required=True)
    ap.add_argument("--height", type=int, required=True)
    ap.add_argument("--bundle", action="append", nargs="+", required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--freeze-last", action="store_true")
    args = ap.parse_args()
    out = args.output.resolve()
    where = LOC(out)
    assert not out.exists()
    bundles = [(int(v[0]), *map(Path, v[1:])) for v in args.bundle]
    report = project(args.parent, args.height, bundles, args.freeze_last)
    with out.open("x") as file:
        json.dump(report, file, sort_keys=True, indent=2)
        file.write("\n")
    assert json.loads(out.read_bytes()) == report
    print(json.dumps(dict(output=where, sha256=wall.digest(out), status=report["status"],
                          dimension=9, height=args.height, cases=report["cases"],
                          local=len(report["covered"]), ridge=len(report["ridge_prices"]),
                          uncovered=len(report["uncovered"]), first=report["uncovered"][:18])))


if __name__ == "__main__":
    main()
