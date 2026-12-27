"""Run the B5 and D9 order-four covers with the simultaneous prism rows."""
from argparse import ArgumentParser
from contextlib import contextmanager
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import check_compact_d9_sections as section
from check_compact_wall_scope import ROOT, digest, parse_region
from solve_compact_distance_lp import inherited_lock

reg = section.reg
read = section.read
cover = reg.cover
DOC = ROOT/"research/global_formulation"
ROWS = DOC/"compact_d9_prism.inc"


def projection_inputs(pins):
    for name, status in (
        ("four_face", "EXACT_D9_FOUR_FACE_ARITHMETIC"),
        ("four_opposite", "EXACT_D9_FOUR_OPPOSITE_ARITHMETIC"),
        ("d9_four_d8", "D9_ORDER_FOUR_D8_EDGE_OUTER_BOUNDS"),
    ):
        path = ROOT/"results"/f"compact9_{name}_20261227.json"
        result = read(path)
        assert result["status"] == status
        pins[str(path.relative_to(ROOT))] = digest(path)
        for k, v in result["source_sha256"].items():
            assert pins.setdefault(k, v) == v == digest(ROOT/k)
    def down(value):
        return int(Q(value)*1_000_000)
    data = []
    for i in range(3,9):
        key = str(i)
        a,b = map(down,result["tanh_squared_lower"][key])
        p = down(result["product_lower"][key])
        loss = result["mean_loss_millionths"][key]
        assert min(a,b)>700000 and p>708000 and 161000<=loss<1000000
        data.append([a,b,p,loss])
    assert data[-1] == data[-2]  # Need a shared lower bound for the spin-axis mean.
    return data


@contextmanager
def compiled(frozen):
    # A private translation unit adds the prism rows exactly once.
    # All checked-in worker files and all inherited inequalities are unchanged.
    with tempfile.TemporaryDirectory() as d:
        active = Path(d)/"active.o"
        exe = Path(d)/"prism"
        source = Path(d)/"prism.cpp"
        base = (cover.SOURCE/"cover.cpp").read_text()
        site = "    initial_lifts(base);"
        assert base.count(site)==1 and base.startswith('#include "wall.hpp"\n')
        code = base.replace('#include "wall.hpp"\n','#include "wall.hpp"\n#include "forms.hpp"\n',1)
        code = code.replace(site,site+"\n"+ROWS.read_text())
        source.write_text(code)
        flags = ["-O3", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra"]
        subprocess.run(["/usr/bin/clang",*flags,"-c",cover.ACTIVE,"-o",active],check=True)
        subprocess.run(["/usr/bin/clang++","-std=c++20",*flags,"-I",cover.SOURCE,source,
                        active,"-o",exe],check=True)
        assert cover.hashes()==frozen
        yield exe,digest(source)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    inherited_lock()
    p=ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--sections",type=int,nargs="*",default=[])
    p.add_argument("--face-seconds",type=int,default=12)
    p.add_argument("--ambient-seconds",type=int,default=30)
    p.add_argument("--ambient",nargs="*",default=[])
    p.add_argument("--previous",type=Path)
    args=p.parse_args()
    out=args.output.resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    assert min(args.face_seconds,args.ambient_seconds)>0
    assert 1 <= len(args.sections)*args.face_seconds + len(args.ambient)*args.ambient_seconds <= 715
    assert len(set(args.sections))==len(args.sections) and len(set(args.ambient))==len(args.ambient)
    frozen,plans,b5,pins=section.inputs()
    for src in (Path(__file__).resolve(),Path(section.__file__).resolve(),ROWS,DOC/"compact_d9_prism.md"):
        pins[str(src.relative_to(ROOT))]=digest(src)
    data=projection_inputs(pins)
    base=plans["four"]
    saved=ROOT/"results/compact_nine_residual_long_20261227/result.json"
    pins[str(saved.relative_to(ROOT))]=digest(saved)
    parent=read(saved)
    assert parent["input_sha256"]==frozen
    ref=parent["results"]["D9_order_4"]
    assert ref["region"]+",1P1"==base and ref["arguments"][0]=="D9"
    d9=dict(v.split("=",1) for v in ref["arguments"][1:])
    assert d9["energy"]=="10000" and d9["prior"]=="9917" and d9["local5"]=="8900"
    best=8900
    if args.previous:
        prev=args.previous.resolve()
        assert prev.parent.parent==ROOT/"results" and prev.name=="result.json"
        history=read(prev)
        assert history["status"]=="ORDER_FOUR_PRISM_SEARCH" and history["input_sha256"]==frozen
        assert history["source_sha256"]==pins and history["angular_input"]==data
        for key,v in history["results"].items():
            if v["arguments"][0]!="B5":
                continue
            path=prev.parent/(key+".stdout")
            assert digest(path)==v["log_sha256"]
            target=int(key.split("_")[1])
            assert v["prior"]==best and v["region"]==base
            log=path.read_text()
            assert re.findall(r"^D9 prism floor (\d+) rows (\d+)$",log,re.M) == [
                (str(best),str(v["rows"]))]
            assert 0 < v["rows"] <= 45
            opts=dict(b5,region=base,energy=str(target),prior=str(best),
                      seconds=dict(i.split("=",1) for i in v["arguments"][1:])["seconds"])
            assert v["arguments"] == ["B5",*(f"{k}={val}" for k,val in opts.items())]
            checked=section.checked_log(log,base,target,best)
            assert all(v[k] == val for k,val in checked.items())
            if checked["status"]=="REGION_COVERED":
                best=target
        assert best==history["section_floor"]
        pins[str(prev.relative_to(ROOT))]=digest(prev)
    out.mkdir()
    results={}
    with compiled(frozen) as (exe,sha):
        if args.previous:
            assert history["translation_unit_sha256"]==sha
        def run(key,frame,params,region):
            call=[frame,*(f"{k}={v}" for k,v in params.items())]
            payload="\n".join([str(best),*(" ".join(map(str,row)) for row in data)])+"\n"
            path=out/(key+".stdout")
            print("Starting",key,"floor",best,region,flush=True)
            with path.open("xb") as f:
                subprocess.run([exe,*call],input=payload.encode(),stdout=f,check=True)
            log=path.read_text()
            match,=re.findall(r"^D9 prism floor (\d+) rows (\d+)$",log,re.M)
            assert int(match[0])==best and 0<int(match[1])<=45
            checked=(section.checked_log(log,region,int(params["energy"]),best) if frame=="B5" else
                     reg.check_log(log,frame,region,best))
            results[key]=dict(**checked,region=region,arguments=call,prior=best,
                              log_sha256=digest(path),rows=int(match[1]))
            print(key,checked,flush=True)
            return checked["status"]=="REGION_COVERED"

        for target in args.sections:
            assert 8900<target<=10000
            if target<=best:
                continue
            opts=dict(b5,region=base,energy=str(target),prior=str(best),seconds=str(args.face_seconds))
            if run(f"B5_{target}","B5",opts,base):
                best=target
        if best<10000:
            for cut in args.ambient:
                if cut=="all":
                    code=base
                else:
                    parts=parse_region(cut,9,10)
                    assert all((k[0] in "4567" and k[1:] in ("F","P")) or
                               (k[0] in "1234567" and k[1]=="T" and int(k[2:])<10000)
                               for k,_ in parts)
                    code=base+","+cut
                opts=dict(d9, region=code, local5=str(best), seconds=str(args.ambient_seconds),
                          marks="8500",report="3")
                if run("D9_"+cut.replace(",","_"),"D9",opts,code) and cut=="all":
                    break
    assert cover.hashes()==frozen and all(digest(ROOT/k)==v for k,v in pins.items())
    with (out/"result.json").open("x") as f:
        json.dump(dict(status="ORDER_FOUR_PRISM_SEARCH",input_sha256=frozen,source_sha256=pins,
                       translation_unit_sha256=sha,angular_input=data,results=results,
                       section_floor=best,independent_author_review="pending",
                       accepted_bounds_changed=False),f,indent=2)
    print("Section floor",best,"covered",[k for k,v in results.items()
          if v["status"]=="REGION_COVERED"],flush=True)


if __name__=="__main__":
    main()
