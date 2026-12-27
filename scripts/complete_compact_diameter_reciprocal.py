"""Repair reciprocal diameter moments by a rational positive two-point distribution."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import isqrt
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(100000)
    parser=ArgumentParser(description=__doc__)
    for k in ("parent","model","point","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args=parser.parse_args()
    src,target,path,out=((ROOT/k).resolve() for k in (args.parent,args.model,args.point,args.output))
    base=ROOT/"results/compact_distance_20261223/n9"
    if src.parent!=base or target.parent!=base or not path.is_relative_to(src) or out.parent!=target or out.exists():
        raise ValueError("Use registered H9 models, a pure verified parent point, and a fresh target output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_diameter_pair as full,compact_diameter_reciprocal as rec,conic,solver_gate as gate
    from research.global_formulation.compact_nine_traces import trace_forms
    from research.global_formulation.compact_nine_strict import RADIUS,prefix
    def read(p):return json.loads(p.read_bytes())
    files=[Path(__file__),Path(full.__file__),Path(rec.__file__),Path(conic.__file__),Path(gate.__file__),
           ROOT/"research/global_formulation/compact_nine_traces.py",ROOT/"research/global_formulation/compact_nine_strict.py",
           path,src/"model.json",target/"model.json",src/"registration/result.json",target/"registration/result.json"]
    def bind():return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in files}
    pins=bind()
    for k in (src,target):gate.check_registered_input(gate.file_digest(k/"model.json"),k/"registration/result.json")
    assert read(target/"registration/result.json")["parent_input_sha256"]==gate.file_digest(src/"model.json")
    parent=conic.read_model(src/"model.json")
    model=conic.read_model(target/"model.json")
    assert model["variables"][:-6]==parent["variables"] and model["equations"][:-1]==parent["equations"]
    assert model["blocks"][:-6]==parent["blocks"]
    point={k:Q(v) for k,v in read(path).items()}
    checked=conic.check_point(parent,point)
    parent_digest=checked["candidate_sha256"]
    del parent,checked
    t,=[k for k in full.TYPES if point[prefix(k)+"mass"]==1]
    tag="diameter_"+t.replace(":","_")+"_"+t.replace(":","_")
    A=full.metric(t)
    Ai=trace_forms()[2][t]
    cell=full.cell(tag,A,Ai,A,Ai,True,(t,t))
    coord=cell["coord"]
    assert point[coord(0,0)]==1
    d=point[coord(1,1)]
    initial_mean=point[coord(0,1)]
    U=rec.UPPER
    assert 0<d<=U*U and point[RADIUS]*d>=1
    report=dict(status="NO_EXACT_COMPLETION",source_bindings=pins,parent_point_sha256=parent_digest,
                frame_type=t,energy=1-d,parent_radius=point[RADIUS],parent_inverse_cosh_mean=initial_mean,
                parent_inverse_cosh_second=d,accepted_bounds_changed=False,attempts=[])
    if U*initial_mean==d and U!=initial_mean:
        report["unchanged_parent_point_obstruction"]="The reciprocal interval matrix has a zero second diagonal and a nonzero off-diagonal for every choice of the new moments."
    out.mkdir()
    grid=10**10
    lower=Q(isqrt(d.numerator*grid**2//d.denominator),grid)
    assert 0<lower and lower*lower<=d
    roots=(isqrt(d.numerator),isqrt(d.denominator))
    if roots[0]**2==d.numerator and roots[1]**2==d.denominator:
        lower=Q(*roots)
    for factor in (Q(1),Q(99,100),Q(9,10),Q(3,4),Q(1,2),Q(1,4),Q(1,16),Q(1,1024),Q(1,10**8)):
        x=lower*factor
        w=Q(1) if x==U else (d-x*x)/(U*U-x*x)
        assert 0<=w<=1 and w*U*U+(1-w)*x*x==d
        a=w*U+(1-w)*x
        b=w/U+(1-w)/x
        T=w/(U*U)+(1-w)/(x*x)
        p={**point,**dict.fromkeys(model["variables"][-6:],Q(0))}
        for j in range(cell["size"]):
            name=coord(1,j)
            if name in p and j!=1:p[name]=a*point[coord(0,j)]
        p[tag+"_cosh"]=b
        p[tag+"_cosh_squared"]=T
        p[RADIUS]=T
        bad=next((bl["name"] for bl in model["blocks"] if len(bl["entries"])==1 and conic.value(bl["entries"][0][0],p)<0),None)
        if bad:
            report["attempts"].append(dict(lower_atom=x,upper_mass=w,failed_scalar=bad))
            continue
        try:
            control=conic.check_point(model,p)
        except ValueError as exc:
            report["attempts"].append(dict(lower_atom=x,upper_mass=w,first_failure=str(exc)))
            continue
        conic.write_json(out/"original_point.exact.json",p)
        saved={k:Q(v) for k,v in read(out/"original_point.exact.json").items()}
        replay=conic.check_point(model,saved)
        assert replay["candidate_sha256"]==control["candidate_sha256"] and saved[prefix(t)+"mass"]==1
        conic.write_json(out/"original_check.json",replay)
        report.update(status="EXACT_ORIGINAL_RECIPROCAL_SDP_FEASIBLE",point_sha256=replay["candidate_sha256"],
                      lower_atom=x,upper_atom=U,upper_mass=w,inverse_cosh_mean=a,cosh_mean=b,radius=T,
                      original_cones=len(replay["blocks"]),original_equations=replay["equalities_checked"])
        break
    assert bind()==pins
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":main()
