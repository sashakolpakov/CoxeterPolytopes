"""Check D9 subregions using the simultaneous comparisons and the B3 ellipsoid."""
from argparse import ArgumentParser
from contextlib import contextmanager
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import check_compact_d9_prism as prism
from check_compact_wall_scope import ROOT, digest, parse_region
from solve_compact_distance_lp import inherited_lock

DOC = prism.DOC
EXTRA = DOC / "compact_d9_four_radius.inc"
cover = prism.cover
reg = prism.reg


def source():
    base = (cover.SOURCE / "cover.cpp").read_text()
    site = "    initial_lifts(base);"
    assert base.count(site) == 1 and base.startswith('#include "wall.hpp"\n')
    rows = prism.ROWS.read_text().rstrip()
    assert rows.endswith("\n}")
    code = base.replace('#include "wall.hpp"\n','#include "wall.hpp"\n#include "forms.hpp"\n',1)
    return code.replace(site,site + "\n" + rows[:-1] + EXTRA.read_text() + "\n}\n")


@contextmanager
def compiled(frozen):
    with tempfile.TemporaryDirectory() as d:
        active = Path(d)/"active.o"
        exe = Path(d)/"radius"
        cpp = Path(d)/"radius.cpp"
        cpp.write_text(source())
        flags = ["-O3", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra"]
        subprocess.run(["/usr/bin/clang",*flags,"-c",cover.ACTIVE,"-o",active],check=True)
        subprocess.run(["/usr/bin/clang++","-std=c++20",*flags,"-I",cover.SOURCE,cpp,
                        active,"-o",exe],check=True)
        assert cover.hashes() == frozen
        yield exe,digest(cpp)


def section_floor(previous, frozen, pins, costs, b5, region):
    history = prism.read(previous)
    assert history["status"] == "ORDER_FOUR_PRISM_SEARCH" and history["input_sha256"] == frozen
    assert history["angular_input"] == costs
    for k,v in history["source_sha256"].items():
        assert pins.setdefault(k,v) == v == digest(ROOT/k)
    best = 8900
    for key,r in history["results"].items():
        if not key.startswith("B5_"):
            continue
        path = previous.parent/(key+".stdout")
        assert digest(path) == r["log_sha256"]
        target = int(key.split("_")[1])
        secs = dict(a.split("=",1) for a in r["arguments"][1:])["seconds"]
        opts = dict(b5,region=region,energy=str(target),prior=str(best),seconds=secs)
        assert r["arguments"] == ["B5",*(f"{k}={v}" for k,v in opts.items())]
        log = path.read_text()
        checked = prism.section.checked_log(log,region,target,best)
        assert all(r[k] == v for k,v in checked.items())
        assert r["prior"] == best and r["region"] == region
        assert log.splitlines().count(f"D9 prism floor {best} rows {r['rows']}") == 1
        if checked["status"] == "REGION_COVERED":
            best = target
    assert best == history["section_floor"] < 10000
    return best


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--ambient", nargs="+",required=True,help="literal list or all, followed by :seconds")
    args = p.parse_args()
    out = args.output.resolve()
    assert out.parent == ROOT/"results" and not out.exists()
    jobs = [(s,int(t)) for s,t in (opt.split(":") for opt in args.ambient)]
    assert len(dict(jobs)) == len(jobs) and all(t>0 for s,t in jobs) and sum(t for s,t in jobs) <= 715
    frozen,plans,b5,pins = prism.section.inputs()
    data = prism.projection_inputs(pins)
    previous = ROOT/"results/compact_nine_prism_20261227/result.json"
    base = plans["four"]
    best = section_floor(previous,frozen,pins,data,b5,base)
    for file in (Path(__file__).resolve(),Path(prism.__file__).resolve(),previous,
                 EXTRA,DOC/"compact_d9_four_radius.md",DOC/"compact_d9_pure_leaf_chord.md",
                 DOC/"compact_high_second_hub.md",DOC/"compact_walls/projections.md"):
        pins[str(file.relative_to(ROOT))] = digest(file)
    old = prism.read(ROOT/"results/compact_nine_residual_long_20261227/result.json")
    assert old["input_sha256"] == frozen
    ref = old["results"]["D9_order_4"]
    assert ref["region"]+",1P1" == base and ref["arguments"][0] == "D9"
    d9 = dict(a.split("=",1) for a in ref["arguments"][1:])
    assert d9["prior"] == "9917" and d9["energy"] == "10000"
    out.mkdir()
    results = {}
    payload = "\n".join([str(best),*(" ".join(map(str,row)) for row in data)])+"\n"
    with compiled(frozen) as (exe,sha):
        for cut,seconds in jobs:
            region = base
            if cut != "all":
                parts = parse_region(cut,9,10)
                assert all((k[0] in "456789" and k[1] in "FPYCL")
                           or (k[0] in "1234567" and k[1] == "T") for k,_ in parts)
                region += ","+cut
            key = "D9_"+cut.replace(",","_")
            opts = dict(d9,region=region,seconds=str(seconds),local5=str(best),marks="8500",report="3")
            call = ["D9",*(f"{k}={v}" for k,v in opts.items())]
            path = out/(key+".stdout")
            print("Starting",key,flush=True)
            with path.open("xb") as stream:
                subprocess.run([exe,*call],input=payload.encode(),stdout=stream,check=True)
            log = path.read_text()
            match, = re.findall(r"^D9 prism floor (\d+) rows (\d+)$",log,re.M)
            count, = re.findall(r"^D9 radius rows (\d+)$",log,re.M)
            assert int(match[0]) == best and 0<int(match[1])<=45 and 0<int(count)<=19
            checked = reg.check_log(log,"D9",region,best)
            results[key] = dict(**checked,region=region,arguments=call,prior=best,
                                log_sha256=digest(path),rows=int(match[1]),radius_rows=int(count))
            print(key,checked,flush=True)
            if checked["status"] == "REGION_COVERED" and cut == "all":
                break
    assert cover.hashes() == frozen and all(digest(ROOT/k) == v for k,v in pins.items())
    with (out/"result.json").open("x") as stream:
        json.dump(dict(status="ORDER_FOUR_RADIUS_SEARCH",input_sha256=frozen,source_sha256=pins,
                       translation_unit_sha256=sha,angular_input=data,results=results,
                       section_floor=best,independent_author_review="pending",
                       accepted_bounds_changed=False),stream,indent=2)
    print("Covered",[k for k,v in results.items() if v["status"]=="REGION_COVERED"],flush=True)


if __name__ == "__main__":
    main()
