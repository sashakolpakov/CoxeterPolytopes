"""Test the entire open diameter interval with the same scalar and diagonal rows."""
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial research watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    from flint import fmpq as R
    from research.global_formulation import conic, solver_gate as gate, cone_reduction as cr
    from research.global_formulation import projected_lp_solver as exact, projected_soplex

    home = ROOT/"results/compact_distance_20261223/n9/pureOpenings1sdp"
    cap = home/"linear1"
    folder = home/"linearInterval1"
    pins = {}
    def bind(p, expected=None):
        key = str(p.resolve().relative_to(ROOT))
        h = gate.file_digest(p)
        assert (expected is None or h==expected) and pins.setdefault(key,h)==h
        return p
    def load(p, expected=None):
        return json.loads(bind(p,expected).read_bytes())
    bind(Path(__file__))
    result = load(cap/"result.json")
    assert result["exact_bounds"]["exact_optimum_verified"]
    assert result["exact_bounds"]["lower_bound"]=="2/375"
    assert result["masses"]=={"N_D9":"1","N_E8":"0"}
    control = load(cap/"input.json", result["lp_input_sha256"])
    for key,h in control["source_sha256"].items():
        bind(ROOT/key,h)
    assert gate.verify_native(home/"ready1/input.dat-s",home/"ready1/solver_ready.json")==control["verified_native_preflight"]
    gate.check_registered_input(result["original_sha256"],home/"registration/result.json")
    shape = load(ROOT/"results/compact_nine_pure_structure_20261227.json")
    assert shape["source_sha256"][str((home/"model.json").relative_to(ROOT))]==result["original_sha256"]
    assert shape["radius"]["all_entries_matched"]
    lp = conic.read_model(bind(cap/"soplex/problem.exact.json"))
    assert exact._digest(lp)==control["diagnostic_lp_sha256"]
    dual = load(cap/"soplex/result.json",result["lp_report_sha256"])["dual"]["scalar_multipliers"]
    weights = [(b["name"], Q(c)) for b,c in zip(lp["blocks"],dual,strict=True) if Q(c)]
    assert len(weights)==2 and all(w==1 for _,w in weights)
    maps = load(home/"pass2/substitutions.exact.json")
    def expression(k):
        return {j:Q(c) for j,c in maps[k].items()}
    delta = {k:Q(c) for k,c in control["maximize"].items()}
    objective = conic.plus(expression("N_D9"),conic.times(-1,delta))
    assert objective.keys()<=set(lp["variables"])|{""}
    work=folder/"soplex"
    folder.mkdir(exist_ok=True)
    if not (work/"result.json").exists():
        assert not work.exists()
        projected_soplex.solve_lp(lp,objective,seconds=240,output=work)
    rep=load(work/"result.json")
    check=exact.verify_solution(lp,objective,rep)
    print("Second objective",check,flush=True)
    assert check["exact_primal_verified"] and Q(check["lower_bound"])==1
    values={k:R(v) for k,v in rep["primal"]["values"].items()}
    zero=R(0)
    def at(row,point):
        return sum((R(c)*point[k] if k else R(c) for k,c in row.items()),zero)
    for k,row in maps.items():
        if row=={k:"1"} and k not in values:
            values[k]=zero
    assert at(control["maximize"],values)==0
    bottom={k:at(r,values) for k,r in maps.items()}
    top={k:R(x) for k,x in load(cap/"witness.json",result["witness_sha256"]).items()}
    model=load(home/"model.json",result["original_sha256"])
    dual_rows=[]
    for tag,w in weights:
        _,i,j=tag.split("_")
        b=model["blocks"][int(i)]
        r={k:Q(x) for k,x in b["entries"][int(j)][int(j)].items()}
        assert cr.substitute(r,{k:expression(k) for k in r if k})==next(
            row["entries"][0][0] for row in lp["blocks"] if row["name"]==tag)
        dual_rows.append(b["name"])
    assert set(dual_rows)=={"projection_flow_D9_support","projection_flow_E8_1_support"}
    radius="strict_cosh_squared_radius"
    endpoints=[]
    for point,d in ((bottom,zero),(top,R(2,375))):
        assert set(model["variables"])==point.keys()
        assert point["N_D9"]==point["flow_D9_mass"]==1
        assert point["N_E8"]==point["flow_E8_1_mass"]==point["flow_E8_1_energy"]==0
        assert point["flow_D9_energy"]==1-d==sum(x for k,x in point.items() if k.startswith("E_"))
        assert all(at(row,point)==0 for row in model["equations"])
        assert all(at(row[j],point)>=0 for b in model["blocks"] for j,row in enumerate(b["entries"]))
        endpoints.append(dict(D=str(d),mass_D9=1,scalar_and_diagonal_pass=True))
    # The radius is replaced by 1/D in the open interval. At D=0 it is only a placeholder.
    if not (folder/"limit.json").exists():
        conic.write_json(folder/"limit.json",{k:str(x) for k,x in bottom.items()})
    assert {k:R(x) for k,x in load(folder/"limit.json").items()}==bottom
    assert all(gate.file_digest(ROOT/k)==h for k,h in pins.items())
    conic.write_json(folder/"result.json",dict(status="EXACT_PURE_D9_LINEAR_INTERVAL",source_sha256=pins,
        upper_rows=dual_rows,upper_weights=[1,1],limit_objective=check,endpoints=endpoints,
        original_equations=len(model["equations"]),original_diagonals=sum(len(b["entries"]) for b in model["blocks"]),
        strict_interval="0 < D < 2/375",radius_on_strict_interval="1/D",radius_coordinate=radius,
        full_sdp_feasibility_verified=False,accepted_bounds_changed=False))
    print("Verified",dual_rows,endpoints)


if __name__=="__main__":
    main()
