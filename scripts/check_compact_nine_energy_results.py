"""Reconcile the H9 regional logs, exact interpolation tests and native point."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

import check_compact_nine_residual_regions as wall
import check_compact_nine_singleton_slices as single
from check_compact_wall_scope import ROOT, digest
from solve_compact_distance_lp import inherited_lock


RESULTS = ROOT/"results"
SOURCES = {}


def bind(path, expected=None):
    key = str(path.resolve().relative_to(ROOT))
    value = digest(path)
    assert SOURCES.setdefault(key,value) == value
    assert expected is None or value == expected, key
    return value


def load(path,sha=None):
    bind(path,sha)
    return json.loads(path.read_bytes())


def check_prices():
    home = RESULTS/"compact_distance_20261223/n9/residualProjection1sdp"
    reg = load(home/"registration/result.json")
    assert reg["all_parent_constraints_retained"]
    def registered(p):
        return load(p,reg["bound_artifacts"][str(p.relative_to(ROOT))])
    info = registered(home/"local_lifts.json")
    prices = info["exact_parent_prices"]
    assert set(prices)=={"pureD9Cap1","pureD9Limit1","pureE8Cap1","pureE8Limit2","pureE8Fit1"}
    blocks = {b["name"]:b["entries"] for b in info["registered_blocks"]}
    def psd(a):
        if len(a)==1:
            return a[0][0] >= 0
        assert len(a)==2 and a[1][0]==a[0][1]
        return a[0][0]>=0 and a[1][1]>=0 and a[0][0]*a[1][1]>=a[0][1]**2
    sums = {}
    for tag,expected in prices.items():
        p = home.parent/"wallScale1sdp/linearRepair1"/(tag+"_4096.exact.json")
        x = registered(p)
        assert digest(p)==expected["sha256"]
        x[""] = "1"
        slack = {}
        for name,entries in blocks.items():
            if name=="projection_radius" and "Limit" in tag:
                continue
            a = [[sum(Q(v)*Q(x[k]) for k,v in row.items()) for row in line] for line in entries]
            if len(a)==2:
                assert psd(a)
            else:
                slack[name] = a[0][0]
        assert slack=={k:Q(v) for k,v in expected["slacks"].items()}
        first = slack["projection_D9_hub"]+slack["projection_E8_long"]
        second = slack["projection_D9_next"]+slack["projection_E8_middle"]
        assert first < -Q(1,10000)
        assert second < (-Q(1,20) if "D9" in tag else -Q(13,100))
        sums[tag]=dict(hub_and_long=str(first),next_and_middle=str(second))
    point = load(home/"literal1/result.json")
    assert point["status"]=="LITERAL_SDPA_POINT_REJECTED"
    for k,v in point["source_sha256"].items():
        bind(ROOT/k,v)
    assert len(blocks)==23 and set(blocks)==point["new_matrices"].keys()
    assert all(psd([[Q(x) for x in line] for line in a]) for a in point["new_matrices"].values())
    assert point["projection_control_count"]==98 and point["checked_equations"]==12379
    assert sum(point["cone_counts"].values())==133035
    return dict(anchor_slack_sums=sums, new_blocks_passed_at_rejected_native_point=23,
                subsequent_D9_geometric_tests=fork_tests(home,point),
                literal_point_cone_counts=point["cone_counts"])


def fork_tests(home,point):
    """Diagnostic only. These consequences were derived after the frozen solve."""
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic
    for path in (Path(repair.__file__), Path(conic.__file__),
                 ROOT/"research/global_formulation/compact_d9_tilted_second_support.md",
                 ROOT/"research/global_formulation/compact_d9_opening_rows.md"):
        bind(path)
    def verified(file):
        p = home/file
        bind(p,point["source_sha256"][str(p.relative_to(ROOT))])
        return p
    names = repair.variable_order(verified("ready1/equilibrated.exact.json"))
    vector, phase = conic.native_vector(verified("native1/native.result"))
    assert phase == point["origin"]["phase"] and vector.pop()==Q(point["origin"]["native_margin"])
    free = dict(zip(names,vector,strict=True))
    maps = json.loads(verified("ready1/equilibrated_substitutions.exact.json").read_bytes())
    def value(key):
        return conic.value({k:Q(v) for k,v in maps[key].items()},free)
    m = value("N_D9")
    assert m == Q(point["frame_masses"]["N_D9"]) > 0
    t = value("time_product_D9_0_1")
    unshared = value("flow_D9_wall_2_0_mass")
    shared = value("flow_D9_wall_6_0_mass")
    dotted = value("flow_D9_wall_2_1_mass")
    assert m==unshared+shared+dotted
    b0,b2 = (value(f"law_D9_1_3_left_{i}_0") for i in (0,2))
    V = value("normal_product_D9_1_1")
    # Use a rational enclosure for the positive root, with no rounded equality.
    a = Q(7071067811865475244,10**19)
    b = a+Q(1,10**19)
    assert a*a < Q(1,2) < b*b
    errors = dict(unshared_finite=unshared, tilted_minus_shared=b0-shared,
                  normal_square_minus_twice_h_plus_half_shared=V-2*b2+shared/2)
    slacks = dict(second_square_max=Q(15,16)*m-value("time_product_D9_1_1"),
                  first_square_min=value("time_product_D9_0_0")-Q(8,15)*m)
    # Perpendicular order five is now excluded, and six gives an affine chain.
    # The order-seven cosine exceeds .9 by the increasing cubic on [.9,1].
    c,h = Q(9,10),Q(1716,10000)
    assert 8*c**3-4*c*c-4*c+1 < 0 and 24*c*c-8*c-4 > 0
    assert (3-h)**2 < 8 and Q(1733,1000)**2 > 3
    assert max(1/(4*c*c),4*h*h+Q(32,25)*Q(1733,1000)*h/2) < Q(309,1000)
    e8 = value("N_E8")
    assert e8==1-m
    long_tip = (value("time_product_E8_4_4")-value("normal_product_E8_4_4")
                -Q(691,1000)*e8-Q(32,25)*value("transverse_E8_4_3"))
    return dict(mass=str(m),first_time_product=str(t),positive_root_bracket=[str(a),str(b)],
                product_error_interval=[str(t-b*m),str(t-a*m)],
                product_error_approx=float(t-a*m),rational_row_errors={k:str(v) for k,v in errors.items()},
                rational_row_errors_approx={k:float(v) for k,v in errors.items()},
                updated_square_slacks={k:str(v) for k,v in slacks.items()},
                later_E8_long_slack=str(long_tip),later_E8_long_slack_approx=float(long_tip),
                these_rows_were_in_native_solve=False)


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    inherited_lock()
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    dest = args.output.resolve()
    assert dest.parent==RESULTS and not dest.exists()
    bind(Path(__file__))
    ledger = RESULTS/"compact_nine_coverage_ledger_20261226.json"
    table = load(ledger)
    assert table["covered"]==29 and len(table["cases"])==31
    for k,v in table["source_sha256"].items():
        bind(ROOT/k,v)
    old = {name:(info,suffix) for name,info,suffix,_ in wall.regions(table)}
    slices = {name:(base,tail,limits) for name,base,tail,limits in single.slices()}
    histories = {k:[] for k in [*old,*slices]}
    batches = [
        ("regions1_20261226","compact_nine_residual_regions_20261226",wall),
        ("regions2_20261227","compact_nine_residual_long_20261227",wall),
        ("slices1_20261227","compact_nine_singleton_slices_20261227",single),
    ]
    for receipt,folder,worker in batches:
        watch = load(RESULTS/("compact9_rp_"+receipt+".json"))
        assert watch["status"]=="PASS_BOUNDED_RESEARCH_CHECK"
        bind(Path(worker.__file__),watch["checker_sha256"])
        cmd = watch["command"]
        out = RESULTS/folder
        assert (ROOT/cmd[cmd.index("--output")+1]).resolve()==out
        seconds = cmd[cmd.index("--seconds")+1]
        data = load(out/"result.json")
        if worker == single:
            assert data["excluded_analytically"] == ["5_3_3"]
        assert data["input_sha256"]==wall.cover.hashes()
        for key in ("input_sha256","source_sha256"):
            for k,v in data[key].items():
                bind(ROOT/k,v)
        wanted = set(cmd[cmd.index("--only")+1:]) if "--only" in cmd else set(slices if worker==single else old)
        assert set(data["results"])==wanted
        passed=[]
        for name,result in data["results"].items():
            assert load(out/(name+".json"))==result
            base,tail = name,""
            if worker==single:
                base,tail,bounds=slices[name]
                assert result["parameter_square_outer_bounds"]==bounds and result["parent"]==base
            info,suffix=old[base]
            _,frame,*options=info["worker_command"]
            region = ",".join(x for x in (info["region"],suffix,tail) if x)
            opts = dict(arg.split("=",1) for arg in options)
            opts.update(seconds=seconds,region=region)
            assert result["arguments"]==[frame,*(f"{k}={v}" for k,v in opts.items())]
            assert result["region"]==region
            log = out/(name+".stdout")
            bind(log,result["log_sha256"])
            checked = wall.check_log(log.read_text(),frame,region,info["local5"])
            assert all(result[k]==v for k,v in checked.items())
            assert name+" "+str(checked) in watch["stdout"]
            if checked["status"]=="REGION_COVERED":
                passed.append(name)
            histories[name].append(dict(batch=folder,**checked))
        assert set(passed)==set(data["complete_slices" if worker==single else "complete_regions"])
    done = {k for k,v in histories.items() if any(job["status"]=="REGION_COVERED" for job in v)}
    for base in {v[0] for v in slices.values()}:
        if all(k in done for k,v in slices.items() if v[0]==base):
            done.add(base)
    missing = {frame:sorted(k for k in old if k.startswith(frame+"_") and k not in done)
               for frame in ("D9","E8")}
    assert {"D9_order_5","D9_order_7","D9_order_8","D9_order_9","D9_disjoint_attached"} <= done
    assert {"pure_D9_1","perpendicular_5_3_2","perpendicular_5_4_2"} <= done
    estimates=check_prices()
    assert all(digest(ROOT/k)==v for k,v in SOURCES.items())
    result = dict(status="CONDITIONAL_REGIONAL_AUDIT",inherited_complete=29,
                  covered_base_regions=sorted(set(old)&done),open_base_regions=missing,
                  covered_slices=sorted(set(slices)&done),
                  open_slices=sorted(set(slices)-done),records=histories,
                  exact_comparisons=estimates,source_sha256=SOURCES,
                  independent_author_review="pending",accepted_bounds_changed=False)
    with dest.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True)
    assert json.loads(dest.read_bytes())==result
    print("Pending regions",missing,"covered slices",result["covered_slices"],digest(dest),flush=True)


if __name__=="__main__":
    main()
