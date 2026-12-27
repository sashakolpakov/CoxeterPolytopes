"""Reconcile the order-four worker logs with the geometry and watchdog records."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import re

import check_compact_d9_prism as prism
import check_compact_d9_four_radius as radius
import check_compact_nine_energy_results as audit
from check_compact_wall_scope import ROOT, digest, parse_region, join_regions
from solve_compact_distance_lp import inherited_lock


base = ROOT / "results"
bind, load = audit.bind, audit.load
section = prism.section
reg = section.reg


def job(receipt):
    w = load(base / ("compact9_rp_" + receipt + "_20261227.json"))
    assert w["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    command = w["command"]
    bind(ROOT / command[0], w["checker_sha256"])
    return command, w["stdout"]


def sources(record):
    for k, h in record["source_sha256"].items():
        bind(ROOT / k, h)


def leaf():
    from flint import ctx, arb as R, fmpq
    ctx.prec = 192
    def q(s):
        a = Q(str(s))
        return R(fmpq(a.numerator,a.denominator))
    bind(prism.DOC/"compact_d9_leaf_contact.md")
    m = q("1.829")
    assert (q("1.18").sqrt()+q(".96").sqrt()+q(".3")*R(3).sqrt())/R(2).sqrt() < m
    assert q(".3")/(2*R(6).sqrt()) < 1/(4*R(5).sqrt())
    assert 4/q("4.5").sqrt()>m and 9/R(18).sqrt()>m
    def G(t):
        return (18*t+14).sqrt()-2*m*(t+1).sqrt()
    assert G(q(".707"))>q(".38") and (2*(1-q(".707"))/5).sqrt()<q(".35")
    assert G(q("2.53"))>q(".84")
    assert ((4-m*m)/(2*m))**2 > q(".136")/(2*q("2.136"))
    assert q(".685")**2*q("2.136")>1 and q(".816")**2<q("2/3")
    cmd, stdout = job("leafgrid1")
    assert cmd[3:] == ["--range","550","900","2","4"]
    record = load(ROOT/cmd[2])
    sources(record)
    assert record["status"]=="ORDER_FOUR_PURE_LEAF_GRID"
    assert [record[k] for k in ("lower","upper","step","depth")] == [550,900,2,4]
    cells = record["region_covered"]
    assert len(cells) == 175 and all(len(row)==175 and set(row)<={"0","1"} for row in cells)
    assert all(cells[i][j]==cells[j][i] for i in range(175) for j in range(175))
    assert sum(row.count("1") for row in cells)==record["covered_cells"]
    for a,b in record["complete_squares"]:
        assert 550<=a<b<=900 and a%2==b%2==0
        assert all(cells[(i-550)//2][(j-550)//2]=="1"
                   for i in range(a,b,2) for j in range(a,b,2))
    assert f"covered {record['covered_cells']} 30625 {record['complete_squares']}" in stdout
    cmd, _ = job("leafshared1")
    data=load(ROOT/cmd[2])
    sources(data)
    assert data["status"]=="D9_SHARED_LEAF_ARITHMETIC"
    assert data["dyadic_outer_hub"]==[10250,10300] and data["dyadic_outer_leaf"]==[10469,10503]
    return dict(covered=record["covered_cells"],total=30625,squares=record["complete_squares"],
                continuous_contact_gap=["1.136","2.53"],simple_contact_also_allowed=True)


def common_edge():
    cmd, stdout = job("commonedge1")
    assert cmd[0]=="scripts/check_compact_nine_common_edge.py" and cmd[1]=="--out"
    data=load(ROOT/cmd[2])
    sources(data)
    assert data["status"]=="RANK_EIGHT_CHORD_TEST" and data["denominator"]==10**9
    frames=data["frames"]
    for key,v in frames.items():
        assert key+" "+str(v) in stdout
        assert v["rho"][1]-v["rho"][0]==1
    assert frames["D9_four"]["strict_feasible_all_m_at_actual_length"]
    assert frames["D9_pure"]["strict_feasibility_y2_threshold"][1]<763000000
    exceptional=frames["E8_singleton"]
    assert exceptional["forced_common_through_tanh"]>=162810078
    assert [i for i,v in enumerate(exceptional["weights"]) if v]==[4,6,7]
    assert exceptional["strict_feasibility_tanh_threshold"][1]<166000000
    return frames


def order_four(complete):
    """A sufficient covering tree using both orientations, without any pruning by symmetry."""
    prior = ["D9_4F1","D9_4F0_8F1","D9_4F0_9F1"]
    assert set(prior)<=set(complete)
    # Third test has no restriction on 8. It applies after taking the dotted branch there.
    prefix = "D9_4F0_8F0_9F0_"
    proofs={}
    for name in complete:
        if name.startswith(prefix):
            code = name.removeprefix(prefix).replace("_",",")
            path = parse_region(code,9,10)
            if all(k[1] in "PY" and k[0] in "89" for k,s in path):
                proofs[path]=name
    def cuts(i):
        return [((str(i)+"Y9984",1),), ((str(i)+"Y9984",0),(str(i)+"Y11264",1)),
                ((str(i)+"Y11264",0),)]
    pure=(("8P",1),("9P",1))
    # The high branch itself does not require Y>=9984 in the archived command.
    # On the high branch this weaker precondition is automatic.
    selected = {}
    missing = []
    for i in (0,1):
        for j in (0,1):
            path=(("8P",i),("9P",j))
            for left in (cuts(8) if path==pure else [()]):
                for right in (cuts(9) if path==pure else [()]):
                    wanted=path+left+right
                    key=",".join(k+str(bit) for k,bit in wanted)
                    extra=()
                    for axis in ("8","9"):
                        if (axis+"Y11264",0) in wanted:
                            extra+=((axis+"Y9984",0),)
                    actual=next((v for k,v in proofs.items() if set(k)<=set(wanted+extra)),None)
                    selected[key]=actual
                    if not actual:
                        missing.append(key)
    # An independently assembled binary tree, expanding upper branches and
    # the direct complement of each completed 3 x 3 cell.
    leaves={}
    for k,v in selected.items():
        if v is None:
            continue
        path=parse_region(k,9,10)
        full=[]
        for tag,side in path:
            if tag.endswith("Y11264") and side==0:
                full.append((tag[0]+"Y9984",0))
            full.append((tag,side))
        leaves[tuple(full)]=v
    tree=join_regions(leaves)
    assert bool(tree)==(not missing)
    return dict(preliminary=prior,selected=selected,unresolved=missing,
                full_cover_by_this_tree=bool(tree),pure_leaf_cover=all(
                    v for k,v in selected.items() if k.startswith("8P1,9P1")))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--workers", nargs="+", required=True)
    p.add_argument("--arithmetic", nargs="+", required=True)
    args = p.parse_args()
    dest = args.out.resolve()
    assert dest.parent == base and not dest.exists()
    for src in (__file__, audit.__file__, prism.__file__, section.__file__, reg.__file__, radius.__file__):
        bind(Path(src))
    table = load(base / "compact_nine_coverage_ledger_20261226.json")
    assert len(table["cases"]) == 31 and table["covered"] == 29
    sources(table)
    frozen, plans, b5, pins = section.inputs()
    for k, h in frozen.items():
        bind(ROOT / k, h)
    costs = prism.projection_inputs(pins)
    arithmetic = {}
    for receipt in args.arithmetic:
        cmd, stdout = job(receipt)
        assert len(cmd) == 3 and cmd[1] == "--out"
        data = load(ROOT / cmd[2])
        sources(data)
        assert not data["accepted_bounds_changed"]
        arithmetic[Path(cmd[2]).stem] = data["status"]
    for tag in ("9_four_face", "9_four_opposite", "9_d9_four_d8",
                "_e8_long_order_cap", "_e8_singleton_chord"):
        assert "compact" + tag + "_20261227" in arithmetic
    angle = load(base / "compact_e8_long_order_cap_20261227.json")
    chord = load(base / "compact_e8_singleton_chord_20261227.json")
    assert angle["finite_max_order"] == 99
    assert Q(chord["strict_tanh_lower"]) == Q(".08")
    assert Q(chord["finite_long_strict_tanh_lower"]) == Q(".09")
    leaf_record = leaf()
    frame_record = common_edge()
    # Reconstruct the temporary source independently of the compile step.
    code = (reg.cover.SOURCE / "cover.cpp").read_text()
    site = "    initial_lifts(base);"
    assert code.count(site) == 1
    src = code.replace('#include "wall.hpp"\n', '#include "wall.hpp"\n#include "forms.hpp"\n', 1)
    src = src.replace(site, site + "\n" + prism.ROWS.read_text())
    sha = hashlib.sha256(src.encode()).hexdigest()
    info, cut = next((info, cut) for name, info, cut, _ in reg.regions(table) if name == "D9_order_4")
    driver, frame, *opts = info["worker_command"]
    assert frame == "D9" and info["local5"] == 8900
    initial = info["region"] + "," + cut
    assert plans["four"] == initial + ",1P1"
    d9 = dict(arg.split("=", 1) for arg in opts)
    floor = {}
    logs = {}
    complete = []
    for receipt in args.workers:
        command, stdout = job(receipt)
        directory = (ROOT / command[command.index("--output") + 1]).resolve()
        assert directory.parent == base
        result = load(directory / "result.json")
        sources(result)
        assert result["input_sha256"] == frozen
        ellipsoid = Path(command[0]).name == "check_compact_d9_four_radius.py"
        special = Path(command[0]).name == "check_compact_d9_prism.py" or ellipsoid
        pure = Path(command[0]).name == "check_compact_d9_sections.py"
        if special:
            unit = hashlib.sha256(radius.source().encode()).hexdigest() if ellipsoid else sha
            assert result["translation_unit_sha256"] == unit and result["angular_input"] == costs
            assert result["status"] == ("ORDER_FOUR_RADIUS_SEARCH" if ellipsoid else "ORDER_FOUR_PRISM_SEARCH")
        elif not pure:
            assert Path(command[0]).name == Path(reg.__file__).name
            assert list(result["results"]) == ["D9_order_4"]
        priors = dict.fromkeys(plans, 8900)
        if "--previous" in command:
            priors["four"] = floor[(ROOT / command[command.index("--previous") + 1]).resolve()]
        if ellipsoid:
            priors["four"] = floor[base/"compact_nine_prism_20261227/result.json"]
            seconds = dict(opt.split(":") for opt in command[command.index("--ambient")+1:])
            assert list(result["results"]) == ["D9_"+k.replace(",","_") for k in seconds]
        rows = {}
        for name, r in result["results"].items():
            path = directory / (name + ".stdout")
            bind(path, r["log_sha256"])
            log = path.read_text()
            face = r["arguments"][0] == "B5"
            key = name.rsplit("_", 1)[0] if pure else "four"
            old = priors[key]
            region = plans[key] if pure or special else initial
            if special:
                assert 0 < r["rows"] <= 45 and r["prior"] == old
                assert re.findall(r"^D9 prism floor (\d+) rows (\d+)$", log, re.M) == [
                    (str(old), str(r["rows"]))]
                if ellipsoid:
                    assert 0 < r["radius_rows"] <= 19 and not face
                    assert re.findall(r"^D9 radius rows (\d+)$", log, re.M) == [str(r["radius_rows"])]
            if face:
                target = int(name.rsplit("_", 1)[1])
                assert 8900 <= old < target <= 10000 and r["prior"] == old
                arg = "--face-seconds" if special else "--seconds"
                options = dict(b5, energy=str(target), region=region, prior=str(old),
                               seconds=command[command.index(arg) + 1])
                checked = section.checked_log(log, region, target, old)
                kind = "B5"
            else:
                kind = "D9"
                if special:
                    literal = name.removeprefix("D9_").replace("_", ",")
                    assert literal in (seconds if ellipsoid else command)
                    if literal != "all":
                        assert parse_region(literal, 9, 10)
                        region += "," + literal
                    time = seconds[literal] if ellipsoid else command[command.index("--ambient-seconds") + 1]
                    options = dict(d9, region=region, local5=str(old), marks="8500", report="3", seconds=time)
                else:
                    options = dict(d9, region=region, seconds=command[command.index("--seconds") + 1])
                    assert load(directory / (name + ".json")) == r
                checked = reg.check_log(log, kind, region, old)
            assert r["arguments"] == [kind, *(f"{k}={v}" for k,v in options.items())]
            assert region == r["region"] and all(r[k] == v for k,v in checked.items())
            assert name + " " + str(checked) in stdout
            if checked["status"] == "REGION_COVERED":
                if face:
                    priors[key] = target
                else:
                    complete.append(name)
            rows[name] = checked
        if special:
            assert priors["four"] == result["section_floor"]
            floor[directory / "result.json"] = priors["four"]
        if pure:
            assert all(priors[k] == v for k,v in result["floors"].items())
        logs[receipt] = dict(priors=priors, checked=rows)
    assert floor[base/"compact_nine_prism_20261227/result.json"]==9100
    band="D9_4F0_8F0_9F0_8P1_9P1_8Y104690_8Y105031_9Y104690_9Y105031"
    assert {"D9_4F1","D9_2T59001","D9_4F0_8F1","D9_4F0_9F1","D9_4F0_4Y120000",
            "D9_4F0_2T76000","D9_4F0_5T98000","D9_4F0_7F0_7C81_7C91",band,
            band+"_7F0_7C81_7C91_7Y102500_7Y103001"} <= set(complete)
    assert all(digest(ROOT / k) == v for k,v in audit.SOURCES.items())
    union = order_four(complete)
    with dest.open("x") as stream:
        json.dump(dict(status="AUDITED_PRISM_REGIONS", source_sha256=audit.SOURCES, logs=logs,
                       completed_ambient=complete, arithmetic=arithmetic, angular_input=costs, leaf=leaf_record,
                       order_four=union,common_edge_frames=frame_record,
                       independent_author_review="pending", accepted_bounds_changed=False),
                  stream, indent=2)
    print("Checked",sum(len(v["checked"]) for v in logs.values()),"logs. Order four",union)


if __name__ == "__main__":
    main()
