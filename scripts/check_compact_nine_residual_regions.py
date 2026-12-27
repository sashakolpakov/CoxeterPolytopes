"""Serial energy-one wall tests on the two remaining marked H9 frames.

Each record keeps its native log. Only completely checked regions pass.
The finite second-wall specialization uses the additional diameter lemmas.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import isqrt
import os
from pathlib import Path
import re
import subprocess

import check_compact_nine_coverage_ledger as scope
import check_compact_wall_cover as cover
from check_compact_wall_scope import ROOT, digest, parse_region
from solve_compact_distance_lp import inherited_lock


DEN = 16384


def finite_fork(order):
    """Enclose the unique first parameter using exact polynomial bisection."""
    polynomials = {
        4: lambda x: 2*x*x-1,
        5: lambda x: 4*x*x-2*x-1,
        7: lambda x: 8*x**3-4*x*x-4*x+1,
        8: lambda x: 8*x**4-8*x*x+1,
        9: lambda x: 8*x**3-6*x-1,
    }
    poly = polynomials[order]
    lo, hi = (Q(7,10) if order == 4 else Q(4,5)), Q(1)
    assert poly(lo) < 0 < poly(hi)
    for _ in range(48):
        mid = (lo+hi)/2
        if poly(mid) < 0:
            lo = mid
        else:
            hi = mid
    def y2(c):
        return 1 - 1/(2*(2*c+1)**2-1)
    a = isqrt(y2(lo)*DEN**2//1)
    b = 1 + isqrt(y2(hi)*DEN**2//1)
    assert poly(lo) < 0 < poly(hi)
    assert 15564 <= a < b <= 15909 and b == a+1
    assert Q(a,DEN)**2 < y2(lo) < y2(hi) < Q(b,DEN)**2
    assert y2(Q(1)) == Q(16,17) < Q(15909,DEN)**2
    return f"2C31,2L{order-1}0,2L{order}1,1Y{a}0,1Y{b}1", dict(
        order=order, cosine=[str(lo),str(hi)], first_parameter_numerators=[a,b], denominator=DEN)


def dyadic(axis, lo2, hi2):
    a = isqrt(lo2*DEN**2//1)
    b = 1 + isqrt(hi2*DEN**2//1)
    assert 0 < a < b < DEN
    assert Q(a,DEN)**2 <= lo2 <= hi2 < Q(b,DEN)**2
    return f"{axis}Y{a}0,{axis}Y{b}1"


def regions(table):
    cases = table["cases"]
    assert table["uncovered"] == ["D9","E8:1"]
    d = cases["D9"]["proposed_searches"]
    e = cases["E8:1"]["proposed_searches"]
    # The independent projection argument forces the second wall, if finite,
    # onto the long attachment and y1^2 < 16/17. It misses the upper cell.
    for m in (9, 8, 7, 5, 4):
        suffix, proof = finite_fork(m)
        yield "D9_order_"+str(m),d["second_finite_lower"],suffix,proof
    # With pure second opening y2=2/C. With attachment y2=2/A.
    yield "D9_disjoint_pure",d["second_disjoint"],"2P1,"+dyadic(2,Q(20,61)**2,Q(60,79)),{}
    low, high = Q(1513,500), Q(15,2)
    second = dyadic(2,(2/high)**2,(2/low)**2)
    first = dyadic(1,1-1/(2*low*low-1),1-1/(2*high*high-1))
    yield "D9_disjoint_attached",d["second_disjoint"],"2C31,"+first+","+second,dict(
        A=[str(low),str(high)], perpendicular=True)
    for name in ("through_four","five_mixed","six_or_seven","eight_upper",
                 "finite_from_nine","first_disjoint"):
        if name == "eight_upper":
            yield "E8_eight_mixed",e[name],"1P0",{}
            yield "E8_eight_pure",e[name],"1P1,7F0",{}
        else:
            yield "E8_"+name,e[name],"",{}


def check_log(log, frame, region, floor):
    lines = log.splitlines()
    assert lines[-1] in ("STOPPED","INCOMPLETE","REGION_COVERED"), lines[-3:]
    assert lines.count("dimension 9 energy < 10000/10000 pure side 1 cap 1 face 1 simple 1") == 1
    assert "NEAR DIAMETER 9 energy > 9917/10000" in lines
    assert "TRIAL FACE COSTS 715/1000 800/1000 8500/10000" in lines
    assert "INHERITED ENERGY 9917/10000" in lines and "TRIAL HEIGHT ONLY 420/1000" in lines
    assert "geometric subdomain "+region in lines
    assert any(s.startswith(frame+" side ") for s in lines)
    mask = scope.energy.projected_mask(frame,9,5)
    assert [s for s in lines if s.startswith("INCIDENT FACE ")] == [
        f"INCIDENT FACE 5 mask {mask} floor {floor}/10000"]
    match = re.fullmatch(r"conditional scope 511 axis (\d+) restriction 0 roots (\d+) "
                         r"nodes (\d+) complete (\d+) boxes (\d+) open (\d+) checks (\d+) exact (\d+) .*", lines[-2])
    assert match, lines[-2][:180]
    axis, roots, nodes, full, boxes, opened, checks, exact = map(int,match.groups())
    assert 1 <= axis <= 9 and full <= nodes and exact <= checks
    if lines[-1] == "REGION_COVERED":
        assert opened == 0 and not any(s.startswith("OPEN ") for s in lines)
        initial, = [s for s in lines if s.startswith("individual profiles ")]
        sizes = initial.split(" sizes ",1)[1].split(" checks ",1)[0].split()
        assert len(sizes) == 9 and int(sizes[axis-1].split("/")[0]) == roots <= nodes
        assert [int(s.split()[1]) for s in lines if s.startswith("root ")] == list(range(1,roots+1))
    return dict(status=lines[-1], nodes=nodes, boxes=boxes, exact_prices=exact,
                open_boxes=opened, axis=axis, roots=roots)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the serial scientific watchdog")
    inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--ledger", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--seconds", type=int, default=10)
    p.add_argument("--only", nargs="+")
    args = p.parse_args()
    src, out = args.ledger.resolve(),args.output.resolve()
    assert src.parent == out.parent == ROOT/"results" and not out.exists()
    receipt = ROOT/"results/compact9_rp_ledger1_20261226.json"
    prior = scope.read(receipt)
    assert prior["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert prior["checker_sha256"] == digest(Path(scope.__file__))
    assert json.loads(prior["stdout"])["sha256"] == digest(src)
    table = scope.read(src)
    assert table["status"] == "PARTIAL_COVERAGE" and table["covered"] == 29
    assert table["total"] == 31 and table["energy_per_10000"] == 10000
    frozen = cover.hashes()
    assert all(digest(ROOT/k) == h for k,h in table["source_sha256"].items())
    last = json.loads(scope.read(ROOT/scope.TEMPLATES["E8:1"])["stdout"].splitlines()[0])
    assert last["input_sha256"] == frozen
    plans = list(regions(table))
    if args.only:
        plans = [job for job in plans if job[0] in args.only]
        assert len(plans) == len(set(args.only))
    assert 1 <= args.seconds and args.seconds*len(plans) <= 700
    pins = [src, receipt, Path(__file__).resolve(), Path(scope.__file__).resolve()]
    for file, status in (
        ("compact9_simple_second","EXACT_D9_SIMPLE_PAIR_LONG_ATTACHMENT_ARITHMETIC"),
        ("compact9_long_disjoint","EXACT_D9_LONG_DISJOINT_MIDPOINT_ARITHMETIC"),
        ("compact_e8_eight_middle","EXACT_E8_PURE_EIGHT_FINITE_MIDDLE_EXCLUSION")):
        path = ROOT/"results"/(file+"_20261226.json")
        prior = scope.read(path)
        assert prior["status"] == status
        assert all(digest(ROOT/k) == h for k,h in prior["source_sha256"].items())
        pins.extend([path, *(ROOT/k for k in prior["source_sha256"])])
    pins.extend(ROOT/"research/global_formulation"/name for name in (
        "compact_d9_opening_rows.md","compact_d9_second_disjoint_gap.md",
        "compact_circuit_review.md","compact_fork_pair.md","compact_nine_energy_attempt.md",
        "compact_second_pair.md","compact_hub_circuit.md","compact_fork_leaf_circuit.md",
        "compact_high_second_hub.md","compact_hub_ridge.md","compact_vertex_ridge.md",
        "compact_diameter_pair.md"))
    saved = {str(p.relative_to(ROOT)):digest(p) for p in pins}
    out.mkdir()
    results = {}
    with cover.compiled(frozen) as exe:
        for tag, proposal, suffix, proof in plans:
            driver, frame, *options = proposal["worker_command"]
            assert driver == "scripts/check_compact_wall_cover.py" and frame in ("D9","E8:1")
            region = proposal["region"] + (","+suffix if suffix else "")
            parse_region(region,9,10)
            opts = dict(s.split("=",1) for s in options)
            assert opts["region"] == proposal["region"] and int(opts["local5"]) == proposal["local5"]
            opts.update(region=region,seconds=str(args.seconds))
            call = [frame, *(f"{k}={v}" for k,v in opts.items())]
            log = out/(tag+".stdout")
            print("Starting",tag,region,flush=True)
            with log.open("xb") as f:
                subprocess.run([exe,*call],check=True,stdout=f)
            checked = check_log(log.read_text(),frame,region,proposal["local5"])
            results[tag] = dict(**checked,region=region,arguments=call,proof=proof,
                                log_sha256=digest(log),sectional_floor_source=proposal["face_source"])
            with (out/(tag+".json")).open("x") as f:
                json.dump(results[tag],f,indent=2)
            print(tag,checked,flush=True)
    assert cover.hashes() == frozen and all(digest(ROOT/k) == h for k,h in saved.items())
    passed = [k for k,v in results.items() if v["status"]=="REGION_COVERED"]
    with (out/"result.json").open("x") as f:
        json.dump(dict(status="REGIONAL_WALL_CHECKS",input_sha256=frozen,source_sha256=saved,
                       inherited_complete_types=29, results=results, complete_regions=passed,
                       independent_author_review="pending", accepted_bounds_changed=False,
                       unreviewed_new_type_exclusions_credited=0),f,indent=2)
    print("Complete regions",passed,flush=True)


if __name__ == "__main__":
    main()
