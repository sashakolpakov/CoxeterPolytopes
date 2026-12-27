"""Check E8 singleton and D9 pure opening slices at the same energy-one target."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import isqrt
import os
from pathlib import Path
import subprocess

import check_compact_nine_residual_regions as previous
from check_compact_wall_scope import ROOT, digest, parse_region
from solve_compact_distance_lp import inherited_lock


def brackets(q):
    unit = 1 << 48
    i = isqrt(q*unit*unit//1)
    lo, hi = Q(i,unit), Q(i+1,unit)
    assert 0 <= lo and lo*lo <= q < hi*hi
    return lo, hi


def slices():
    edges = [Q(20,61)**2, Q(1,4), Q(25,64), Q(9,16), Q(60,79)]
    def y1(v):
        return 1-v/(4-v)
    assert y1(edges[-1])==Q(49,64)
    for index,(lo,hi) in enumerate(zip(edges,edges[1:])):
        assert 0 < lo < hi < 1 and 0 < y1(hi) < y1(lo) < 1
        band = previous.dyadic(1,y1(hi),y1(lo))+","+previous.dyadic(2,lo,hi)
        yield f"pure_D9_{index+1}","D9_disjoint_pure",band,[str(lo),str(hi)]
    half = Q(1,2)
    two, five = brackets(Q(2)), brackets(Q(5))
    c4, c5 = two[0]/2, (1+five[0])/4
    d5 = tuple((1+x)/2 for x in five)
    d8 = tuple(1+x for x in two)
    y = Q(15155,16384)
    assert d8[1]*(1/y**2-1) < half
    h = Q(263,1000)
    assert (1-c5*c5)/5 < h*h
    assert 2*h*brackets(d5[1])[1]/(1-h*h) < c5
    h4 = Q(317,1000)
    assert (1-c4*c4)/5 < h4*h4
    for b,b2,height,target in [(c4,half,h4,half),(half,half*half,Q(21,50),c4)]:
        assert (2*height*brackets(d5[1]+b2)[1]-(1+height**2)*b)/(1-height**2) < target
    for m, interval, cases in (
        (5,d5,[(3,2),(4,2)]), (8,d8,[(3,2)])):
        parent = "E8_five_mixed" if m == 5 else "E8_eight_mixed"
        for j,k in cases:
            def square(d):
                return d/(d+(half if j == 4 else half**2))
            lo,hi = map(square,interval)
            band = previous.dyadic(9,lo,hi)
            a,b = (int(v[2:-1]) for v in band.split(","))
            assert b == a+1 and (m != 8 or a >= 15155)
            middle = ",7F0" if (m,j,k)==(5,3,2) else ""
            yield f"perpendicular_{m}_{j}_{k}",parent,"1C20,1C91,"+band+middle,[str(lo),str(hi)]
        cmax = (1+five[1])/4 if m == 5 else brackets(2+two[1])[1]/2
        D = (2*cmax+Q(3,2))**2-Q(1,4)
        hi = D/(D+c5*c5)
        upper = 1+isqrt(hi*previous.DEN**2//1)
        assert hi < Q(upper,previous.DEN)**2 < 1
        yield f"attached_{m}",parent,f"1C21,1C90,9Y{upper}1",["0",str(hi)]


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run through the serial scientific watchdog")
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seconds", type=int, default=30)
    args = parser.parse_args()
    out = args.output.resolve()
    assert out.parent == ROOT/"results" and not out.exists()
    parent = ROOT/"results/compact_nine_residual_regions_20261226"
    receipt = ROOT/"results/compact9_rp_regions1_20261226.json"
    read = previous.scope.read
    audit = read(receipt)
    assert audit["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert audit["checker_sha256"] == digest(Path(previous.__file__))
    original = read(parent/"result.json")
    frozen = previous.cover.hashes()
    assert original["input_sha256"] == frozen
    assert all(digest(ROOT/k)==v for k,v in original["source_sha256"].items())
    src = ROOT/"results/compact_nine_coverage_ledger_20261226.json"
    assert original["source_sha256"][str(src.relative_to(ROOT))] == digest(src)
    proposals = {name:(info,tail) for name,info,tail,_ in previous.regions(read(src))}
    pins = [Path(__file__).resolve(),Path(previous.__file__).resolve(),src,receipt,parent/"result.json"]
    exclusion = ROOT/"results/compact9_e8_five_middle_20261227.json"
    middle = read(exclusion)
    assert middle["status"]=="EXACT_E8_PERPENDICULAR_FIVE_MIDDLE_AND_REVERSED_EIGHT"
    assert middle["excluded"]==["5_3_3"] and middle["dotted_middle_required"]==["5_3_2"]
    assert all(digest(ROOT/k)==v for k,v in middle["source_sha256"].items())
    pins.extend([exclusion,*(ROOT/k for k in middle["source_sha256"])])
    diagonal = ROOT/"results/compact9_pure_simple_20261227.json"
    proof = read(diagonal)
    assert proof["status"]=="EXACT_D9_PURE_SIMPLE_PAIR_ARITHMETIC"
    assert all(digest(ROOT/k)==v for k,v in proof["source_sha256"].items())
    pins.extend([diagonal,*(ROOT/k for k in proof["source_sha256"])])
    pins.extend(ROOT/"research/global_formulation"/file for file in (
        "compact_e8_first_masks.md","compact_e8_two_end.md","compact_e8_singleton_slices.md",
        "compact_surviving_openings.md","compact_walls/diameter_walls.md","compact_nine_sectional.md",
        "compact_d9_pure_slices.md"))
    saved = {str(p.relative_to(ROOT)):digest(p) for p in pins}
    plans = list(slices())
    assert len(plans)==9 and 1<=args.seconds<=75
    out.mkdir()
    records = {}
    with previous.cover.compiled(frozen) as exe:
        for tag,name,cut,bounds in plans:
            info,tail = proposals[name]
            old = original["results"][name]
            base = info["region"]+(","+tail if tail else "")
            assert base == old["region"] and old["status"]=="STOPPED"
            driver,frame,*options = info["worker_command"]
            assert frame == ("D9" if name.startswith("D9") else "E8:1")
            assert driver == "scripts/check_compact_wall_cover.py"
            opts = dict(item.split("=",1) for item in options)
            opts.update(region=base,seconds="10")
            assert [frame,*(f"{k}={v}" for k,v in opts.items())] == old["arguments"]
            region = base+","+cut
            parse_region(region,9,10)
            opts.update(region=region,seconds=str(args.seconds))
            call = [frame,*(f"{k}={v}" for k,v in opts.items())]
            print("Starting", tag, region, flush=True)
            log = out/(tag+".stdout")
            with log.open("xb") as outlog:
                subprocess.run([exe,*call],stdout=outlog,check=True)
            checked = previous.check_log(log.read_text(),frame,region,info["local5"])
            records[tag] = dict(**checked,arguments=call,region=region,log_sha256=digest(log),
                                parameter_square_outer_bounds=bounds,parent=name)
            print(tag, checked, flush=True)
            with (out/(tag+".json")).open("x") as f:
                json.dump(records[tag],f,indent=2)
    assert previous.cover.hashes()==frozen and all(digest(ROOT/k)==v for k,v in saved.items())
    complete = [tag for tag,data in records.items() if data["status"]=="REGION_COVERED"]
    with (out/"result.json").open("x") as f:
        json.dump(dict(status="SINGLETON_SLICE_CHECKS",source_sha256=saved,input_sha256=frozen,
                       results=records,complete_slices=complete,excluded_analytically=middle["excluded"],
                       independent_author_review="pending",
                       accepted_bounds_changed=False),f,indent=2)
    print("Covered slices",complete,flush=True)


if __name__ == "__main__":
    main()
