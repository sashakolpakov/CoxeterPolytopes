"""Test higher B5 floors on the actual first two openings at the selected D9 end."""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import re
import subprocess

import check_compact_nine_singleton_slices as slices
from check_compact_wall_scope import ROOT, digest, parse_region
from solve_compact_distance_lp import inherited_lock

reg = slices.previous
read = reg.scope.read
energy = reg.scope.energy


def cases(table):
    regions = {name: (info["region"] + "," + cut)
               for name, info, cut, _ in reg.regions(table) if name.startswith("D9")}
    yield "four", regions["D9_order_4"] + ",1P1"
    for name, parent, cut, _ in slices.slices():
        if name in ("pure_D9_2", "pure_D9_3", "pure_D9_4"):
            yield name, regions[parent] + "," + cut + ",1P1"


def checked_log(log, region, target, prior):
    lines = log.splitlines()
    for entry in ["FACE EXTENSION 1 ambient 9 marked 16",
                  "FACE ALLOWANCE 3090 2679 /10000",
                  f"dimension 5 energy < {target}/10000 pure side 0 cap 0 face 0 simple 0",
                  "ORIGINAL H9 WALL HEIGHT 420/1000 ON D4 SECTION",
                  "NEAR DIAMETER 9 energy > 9917/10000",
                  "geometric subdomain "+region, f"INHERITED ENERGY {prior}/10000"]:
        assert lines.count(entry) == 1, (entry, lines[:10])
    assert any(s.startswith("B5 side 0 axis profiles ") for s in lines)
    assert lines[-1] in ("REGION_COVERED", "STOPPED", "INCOMPLETE")
    m = re.fullmatch(r"conditional scope 31 axis (\d+) restriction 0 roots (\d+) "
                     r"nodes (\d+) complete (\d+) boxes (\d+) open (\d+) checks (\d+) exact (\d+) .*",
                     lines[-2])
    assert m, lines[-2][:170]
    axis, roots, nodes, full, boxes, opened, checks, exact = map(int, m.groups())
    assert 1 <= axis <= 5 and full <= nodes and exact <= checks
    if lines[-1] == "REGION_COVERED":
        assert opened == 0 and not any(s.startswith("OPEN ") for s in lines)
        initial, = [s for s in lines if s.startswith("individual profiles ")]
        sizes = initial.split(" sizes ",1)[1].split(" checks ",1)[0].split()
        assert len(sizes) == 5 and int(sizes[axis-1].split("/")[0]) == roots <= nodes
        assert [int(s.split()[1]) for s in lines if s.startswith("root ")] == list(range(1, roots+1))
    return dict(status=lines[-1], nodes=nodes, boxes=boxes, exact_prices=exact,
                open_boxes=opened, axis=axis, roots=roots)


def inputs():
    frozen = reg.cover.hashes()
    src = ROOT/"results/compact_nine_coverage_ledger_20261226.json"
    table = read(src)
    parent = ROOT/"results/compact_nine_singleton_slices_20261227/result.json"
    ref = read(parent)
    assert ref["input_sha256"] == frozen and ref["source_sha256"][str(src.relative_to(ROOT))] == digest(src)
    assert all(digest(ROOT/k) == h for k,h in ref["source_sha256"].items())
    assert table["covered"] == 29 and table["uncovered"] == ["D9","E8:1"]
    info = table["cases"]["D9"]["proposed_searches"]
    source = info["second_finite_lower"]["face_source"]
    assert info["second_disjoint"]["face_source"] == source
    assert all(v["local5"] == 8900 for v in info.values())
    assert table["source_sha256"][source] == digest(ROOT/source)
    face = read(ROOT/source)
    assert face["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert face["command"][:2] == [reg.scope.wall.DRIVER,"B5"]
    opts = dict(opt.split("=",1) for opt in face["command"][2:])
    assert opts["fold"] == "1" and opts["energy"] == "8900" and opts["labels"] == "10"
    assert opts["region"] == "1L50,1L80,1F0"
    assert energy.lift_rule("D9",5) == (1,9,16)
    assert energy.projected_mask("D9",9,5) == 480
    plans = dict(cases(table))
    gram, keep, drop = energy.projected_mask("D9",9,5,coordinates=True)
    assert keep == list(range(5)) and drop == [5,6,7,8]
    assert all(gram[i][j] == 0 for i in (0,1,2) for j in drop)
    for name,code in plans.items():
        assert energy.included(opts["region"],code)
        # The generic test handles arbitrary openings. Here both *given*
        # columns vanish on the deleted D4 by the opening reductions.
        tests = parse_region(code,5,10)
        assert all(k[0] in "12" and (k[1] in "PFLY" or k[1:] in ("C1","C3"))
                   for k,_ in tests)
        assert ("1P",1) in tests and ("1F",0) in tests
        if name == "four":
            assert {("2F",1),("2C3",1),("2L3",0),("2L4",1)} <= set(tests)
        else:
            assert {("2F",0),("2P",1)} <= set(tests)
    pins = [src,parent,ROOT/source,Path(__file__).resolve(),Path(slices.__file__).resolve(),
            Path(reg.__file__).resolve(),Path(energy.__file__).resolve(),
            ROOT/"research/global_formulation/compact_d9_sections.md",
            ROOT/"research/global_formulation/compact_d9_opening_rows.md",
            ROOT/"research/global_formulation/compact_d9_shared_opening_atoms.md"]
    return frozen, plans, opts, {str(p.relative_to(ROOT)):digest(p) for p in pins}


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the serial scientific watchdog")
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seconds", type=int, default=12)
    parser.add_argument("--targets", type=int, nargs="+", required=True)
    parser.add_argument("--only", nargs="+")
    args = parser.parse_args()
    out = args.output.resolve()
    assert out.parent == ROOT/"results" and not out.exists()
    frozen, plans, opts, pins = inputs()
    keys = args.only or list(plans)
    assert len(keys) == len(set(keys)) and set(keys) <= plans.keys()
    assert 1 <= args.seconds and args.seconds*len(keys)*len(args.targets) <= 720
    assert all(8900 < k <= 10000 for k in args.targets) and len(set(args.targets)) == len(args.targets)
    out.mkdir()
    results = {}
    floors = {}
    with reg.cover.compiled(frozen) as exe:
        for key in keys:
            region = plans[key]
            best = 8900
            for target in args.targets:
                if target <= best:
                    continue
                tag = f"{key}_{target}"
                options = dict(opts, region=region, energy=str(target), prior=str(best), seconds=str(args.seconds))
                call = ["B5", *(f"{k}={v}" for k,v in options.items())]
                path = out/(tag+".stdout")
                print("Starting",tag,region,flush=True)
                with path.open("xb") as f:
                    subprocess.run([exe,*call],check=True,stdout=f)
                data = checked_log(path.read_text(),region,target,best)
                results[tag] = dict(**data, arguments=call, log_sha256=digest(path),
                                    region=region, prior=best, target=target)
                print(tag,data,flush=True)
                if data["status"] == "REGION_COVERED":
                    best = target
            floors[key] = best
    assert reg.cover.hashes() == frozen and all(digest(ROOT/k) == h for k,h in pins.items())
    with (out/"result.json").open("x") as f:
        json.dump(dict(status="D9_SECTIONAL_CHECKS", input_sha256=frozen, source_sha256=pins,
                       results=results, floors=floors, independent_author_review="pending",
                       accepted_bounds_changed=False), f, indent=2)
    print("Sectional floors",floors,flush=True)


if __name__ == "__main__":
    main()
