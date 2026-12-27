"""Extend an exact D9 diameter witness by adjusting its reciprocal-radius moments."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt
import os
from pathlib import Path
import sys

from complete_compact_diameter_pair import completion
from extract_compact_nine_pure import RADIUS, read
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(100000)
    parser=ArgumentParser(description=__doc__)
    for key in ("parent","model","point","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    parent,target,path,out=((ROOT/k).resolve() for k in (args.parent,args.model,args.point,args.output))
    scope=ROOT/"results/compact_distance_20261223/n9"
    if parent.parent!=scope or target.parent!=scope or not path.is_relative_to(parent) or out.parent!=target or out.exists():
        raise ValueError("Use registered H9 input, an exact parent point, and a new model child for the output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_diameter_pair as full, compact_nine_traces as traces, conic, solver_gate as gate
    files={Path(__file__),ROOT/"scripts/complete_compact_diameter_pair.py",ROOT/"scripts/extract_compact_nine_pure.py",
           Path(full.__file__),Path(traces.__file__),Path(conic.__file__),Path(gate.__file__),path}
    for folder in (parent,target):
        model=folder/"model.json"
        reg=folder/"registration/result.json"
        gate.check_registered_input(gate.file_digest(model),reg)
        files.update((model,reg))
    def pins():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in sorted(files)}
    initial=pins()
    old=conic.read_model(parent/"model.json")
    problem=conic.read_model(target/"model.json")
    assert problem["variables"]==old["variables"], "The contact extension must use the registered original observations"
    assert problem["blocks"][:len(old["blocks"])]==old["blocks"]
    assert problem["equations"][:len(old["equations"])]==old["equations"]
    assert problem["metadata"]["intrinsic_feature_coordinates"]==26
    base={k:Q(v) for k,v in read(path).items()}
    parent_check=conic.check_point(old,base)
    old_digest=parent_check["candidate_sha256"]
    del parent_check,old
    assert base["flow_D9_mass"]==1 and base["flow_E8_1_mass"]==0
    n=9
    A=full.metric("D9")
    C=traces.trace_forms()[2]["D9"]
    E=base["flow_D9_energy"]
    assert E==base["E_D9"]
    h=[base[f"flow_D9_height_{i}"] for i in range(n)]
    H=[[base[f"flow_D9_square_{min(i,j)}_{max(i,j)}"] for j in range(n)] for i in range(n)]
    tag="diameter_D9_D9"
    c=full.cell(tag,A,C,A,C,True,("D9","D9"))
    coord=c["coord"]
    template,_=completion(h,H,A,E,"product_with_residual",c)
    # All inherited non-radius pair moments must match this precise constructor.
    rkeys={coord(1,j) for j in range(c["size"])}
    assert all(base[k]==v for k,v in template.items() if k not in rkeys)
    d=1-E
    U=Q(1,11)
    assert 0<d<U*U and base[coord(1,1)]==d
    grid=10**12
    max_a=Q(isqrt(d.numerator*grid**2//d.denominator),grid)
    assert (d/U)<max_a and max_a*max_a<=d
    # Use independent radius moments E[r X]=a E[X] except the fixed second
    # power d. The two atoms x,U realize every interior mean in this interval.
    radius_slope={coord(1,j):base[coord(0,j)] for j in range(c["size"]) if j!=1}
    nonaffine={RADIUS,tag+"_cosh",tag+"_cosh_squared"}
    covariance={}
    tr=sum(C[i][i] for i in range(n))
    off=sum(sum(row) for row in C)-tr
    S=[[Q(1) if i==j else -tr/off for j in range(n)] for i in range(n)]
    assert not sum(C[i][j]*S[i][j] for i in range(n) for j in range(n))
    for k in range(n):
        for i in range(n):
            for j in range(n):
                name=coord(c["f"][k],c["z"][i][j])
                delta=S[k][i]*h[j]
                assert name not in covariance or covariance[name]==delta
                covariance[name]=delta
    # E[g_k Z_ij] receives the transpose through the symmetric coordinate
    # registry. For each transport equality, contraction of S in C is zero.
    assert not covariance.keys() & radius_slope.keys()
    scalars=[(b["name"],b["entries"][0][0],False) for b in problem["blocks"] if len(b["entries"])==1]
    equations=[(n,f,True) for n,f in zip(problem["metadata"]["equality_labels"],problem["equations"],strict=True)]
    rows=[]
    for name,form,equality in [*scalars,*equations]:
        if nonaffine.intersection(form):
            continue
        a=sum(v*radius_slope[k] for k,v in form.items() if k in radius_slope)
        b=sum(v*covariance[k] for k,v in form.items() if k in covariance)
        constant=conic.value(form,base)-sum(v*base[k] for k,v in form.items() if k in radius_slope)
        if a or b or (constant!=0 if equality else constant<0):
            rows.append((name,a,b,constant,equality))
    out.mkdir()
    report=dict(status="NO_EXACT_CONTACT_COMPLETION",parent_point_sha256=old_digest,source_bindings=initial,
                attempts=[],energy=E,accepted_bounds_changed=False)
    conic.write_json(out/"source_bindings.json",initial)
    for eps in [Q(0),*(Q(1,10**k) for k in range(8,1,-1)),Q(1,50)]:
        lo,hi=d/U,max_a
        lower_name,upper_name="radius_support_infimum","radius_support_upper"
        impossible=[]
        for name,a,b,c0,equality in rows:
            value=c0+eps*b
            if not a:
                if (value!=0 if equality else value<0):
                    impossible.append(name)
                continue
            cut=-value/a
            if (a>0 or equality) and cut>lo:
                lo,lower_name=cut,name
            if (a<0 or equality) and cut<hi:
                hi,upper_name=cut,name
        attempt=dict(trace_zero_adjustment=eps,mean_interval=[lo,hi],active_interval_rows=[lower_name,upper_name],
                     incompatible_fixed_rows=impossible[:16],checks=[])
        report["attempts"].append(attempt)
        if impossible or lo>hi or hi<=d/U:
            continue
        for frac in (Q(1,2),Q(1,10),Q(9,10),Q(1),Q(0)):
            a=lo+frac*(hi-lo)
            if a<=d/U:
                continue
            x=(a*U-d)/(U-a)
            if not (0<x<U and x*x<=d):
                continue
            w=(d-x*x)/(U*U-x*x)
            assert 0<=w<=1 and w*U+(1-w)*x==a and w*U*U+(1-w)*x*x==d
            b=w/U+(1-w)/x
            T=w/(U*U)+(1-w)/(x*x)
            point=dict(base)
            point.update({k:a*v for k,v in radius_slope.items()})
            if eps:
                point.update({k:base[k]+eps*v for k,v in covariance.items()})
            point[tag+"_cosh"]=b
            point[RADIUS]=point[tag+"_cosh_squared"]=T
            try:
                checked=conic.check_point(problem,point)
            except ValueError as exc:
                attempt["checks"].append(dict(mean=a,first_original_failure=str(exc)))
                continue
            dst=out/"original_point.exact.json"
            conic.write_json(dst,point)
            saved={k:Q(v) for k,v in read(dst).items()}
            check2=conic.check_point(problem,saved)
            assert checked==check2 and saved["flow_D9_mass"]==1
            conic.write_json(out/"original_check.json",check2)
            report.update(status="EXACT_ORIGINAL_D9_CONTACT_SDP_FEASIBLE",point_sha256=check2["candidate_sha256"],
                          original_cones=len(check2["blocks"]),original_equations=check2["equalities_checked"],
                          lower_radius_atom=x,upper_radius_atom=U,upper_mass=w,radius_mean=a,
                          trace_zero_adjustment=eps,strict_radius=T)
            break
        if report["status"]=="EXACT_ORIGINAL_D9_CONTACT_SDP_FEASIBLE":
            break
    assert pins()==initial
    conic.write_json(out/"result.json",report)
    print(report["status"],len(report["attempts"]),"covariance passes",flush=True)


if __name__=="__main__":
    main()
