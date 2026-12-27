"""Check a pure retained D9 point on the full joint diameter/opening SDP."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import isqrt
import os
from pathlib import Path
import sys

from complete_compact_diameter_pair import completion
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    parser=ArgumentParser(description=__doc__)
    for k in ("retained","model","point","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args=parser.parse_args()
    src,target,path,out=((ROOT/k).resolve() for k in (args.retained,args.model,args.point,args.output))
    base=ROOT/"results/compact_distance_20261223/n9"
    if src.parent!=base or target.parent!=base or not path.is_relative_to(base) or out.parent!=target or out.exists():
        raise ValueError("Use frozen H9 inputs, a candidate in the H9 tree, and a fresh output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as full
    from research.global_formulation.compact_nine_traces import trace_forms
    from research.global_formulation.compact_nine_strict import RADIUS
    def read(p):return json.loads(p.read_bytes())
    files=[Path(__file__),ROOT/"scripts/complete_compact_diameter_pair.py",Path(conic.__file__),Path(gate.__file__),
           Path(full.__file__),ROOT/"research/global_formulation/compact_nine_traces.py",ROOT/"research/global_formulation/compact_nine_strict.py",
           path,src/"model.json",src/"registration/result.json",target/"model.json",target/"registration/result.json",target/"result.json"]
    def bind():return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in files}
    pins=bind()
    for k in (src,target):gate.check_registered_input(gate.file_digest(k/"model.json"),k/"registration/result.json")
    record=read(target/"result.json")
    assert record["both_original_arrays_reconstructed"] and (ROOT/record["retained_source"]).resolve()==src
    parent=conic.read_model(src/"model.json")
    model=conic.read_model(target/"model.json")
    assert model["variables"][:len(parent["variables"])]==parent["variables"]
    point={k:Q(v) for k,v in read(path).items()}
    check=conic.check_point(parent,point)
    digest=check["candidate_sha256"]
    del parent,check
    assert point["flow_D9_mass"]==1 and point["flow_E8_1_mass"]==0
    assert all(point[k]==0 for k in ("N_E8","N_A1","E_E8","E_A1","T_A1_0","W_A1_0","Y_A1_0","time_product_A1_0_0","angle_third_A1_0"))
    tag="diameter_D9_D9"
    A=full.metric("D9")
    Ai=trace_forms()[2]["D9"]
    c=full.cell(tag,A,Ai,A,Ai,True,("D9","D9"))
    h=[point[f"flow_D9_height_{i}"] for i in range(9)]
    H=[[point[f"flow_D9_square_{min(i,j)}_{max(i,j)}"] for j in range(9)] for i in range(9)]
    E=point["E_D9"]
    assert E==point["flow_D9_energy"]==sum(Ai[i][j]*H[i][j] for i in range(9) for j in range(9))
    obs,L=completion(h,H,A,E,"product_with_residual",c)
    conic.psd_pivots(L)
    coord=c["coord"]
    candidate={k:point[k] if k in point else obs.get(k,Q(0)) for k in model["variables"]}
    assert all(name in candidate for name in obs) and candidate[coord(0,0)]==1
    d=1-E
    U=Q(1,11)
    assert 0<d<=U*U
    grid=10**10
    lower=Q(isqrt(d.numerator*grid**2//d.denominator),grid)
    roots=isqrt(d.numerator),isqrt(d.denominator)
    if roots[0]**2==d.numerator and roots[1]**2==d.denominator:lower=Q(*roots)
    out.mkdir()
    report=dict(status="NO_EXACT_COMPLETION",source_bindings=pins,source_retained_point=digest,
                frame="D9",energy=E,original_retained_radius=point[RADIUS],attempts=[],accepted_bounds_changed=False)
    for factor in (Q(1),Q(9,10),Q(1,2),Q(1,8),Q(1,1024),Q(1,10**8)):
        x=lower*factor
        w=Q(1) if x==U else (d-x*x)/(U*U-x*x)
        assert 0<=w<=1 and w*U*U+(1-w)*x*x==d
        a=w*U+(1-w)*x
        b=w/U+(1-w)/x
        T=w/(U*U)+(1-w)/(x*x)
        for j in range(c["size"]):
            if j!=1:candidate[coord(1,j)]=a*candidate[coord(0,j)]
        candidate[tag+"_cosh"]=b
        candidate[tag+"_cosh_squared"]=candidate[RADIUS]=T
        errors=[label for label,row in zip(model["metadata"]["equality_labels"],model["equations"],strict=True)
                if conic.value(row,candidate)]
        errors.extend(bl["name"] for bl in model["blocks"] if len(bl["entries"])==1 and conic.value(bl["entries"][0][0],candidate)<0)
        if errors:
            report["attempts"].append(dict(lower_atom=x,upper_mass=w,failed_original_rows=errors))
            continue
        try:
            verified=conic.check_point(model,candidate)
        except ValueError as exc:
            report["attempts"].append(dict(lower_atom=x,upper_mass=w,first_exact_failure=str(exc)))
            continue
        conic.write_json(out/"original_point.exact.json",candidate)
        saved={k:Q(v) for k,v in read(out/"original_point.exact.json").items()}
        again=conic.check_point(model,saved)
        assert again["candidate_sha256"]==verified["candidate_sha256"] and saved["flow_D9_mass"]==1
        conic.write_json(out/"original_check.json",again)
        report.update(status="EXACT_ORIGINAL_DIAMETER_RETAINED_SDP_FEASIBLE",point_sha256=again["candidate_sha256"],
                      frame_mass=1,radius=T,lower_radius_atom=x,upper_radius_atom=U,upper_atom_mass=w,
                      original_cones=len(again["blocks"]),original_equations=again["equalities_checked"])
        break
    assert bind()==pins
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":main()
