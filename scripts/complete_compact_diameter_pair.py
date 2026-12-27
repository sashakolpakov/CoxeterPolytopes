"""Test rational mixed moments extending a pure H9 parent point to either diameter SDP."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock


def completion(heights,squares,A,E,family,c):
    n=len(A)
    d=1-E
    er=11*d
    if E<=0 or er*er>d:
        raise ValueError("Parent energy does not permit the proposed inverse-diameter moments")
    L=[[A[i][j]-squares[i][j]/E for j in range(n)] for i in range(n)]
    names=[("one",),("r",),*[("f",i) for i in range(n)],*[("g",i) for i in range(n)],
           *[("z",i,j) for i in range(n) for j in range(n)]]
    def mean(x):
        if x[0]=="one": return Q(1)
        if x[0]=="r": return er
        if x[0]=="z": return heights[x[1]]*heights[x[2]]/E
        return heights[x[1]]
    def moment(x,y):
        a,b=x[0],y[0]
        if a=="one" or b=="one": return mean(x)*mean(y)
        if a==b=="r": return d
        if a=="r" or b=="r": return mean(x)*mean(y)
        if a==b=="z":
            i,j=x[1:]
            k,l=y[1:]
            if family=="independent_cross":
                return mean(x) if (i,j)==(k,l) else mean(x)*mean(y)
            return squares[i][k]*squares[j][l]/(E*E)+d*L[i][k]*L[j][l]/(n-1)
        if b=="z":
            i,j=y[1:]
            if family=="independent_cross": return mean(x)*mean(y)
            return squares[x[1]][i]*heights[j]/E if a=="f" else heights[i]*squares[x[1]][j]/E
        if a=="z": return moment(y,x)
        return squares[x[1]][y[1]] if a==b else mean(x)*mean(y)
    point={}
    for i,x in enumerate(names):
        for j in range(i+1):
            k=c["coord"](i,j)
            v=moment(x,names[j])
            if k in point: assert point[k]==v
            point[k]=v
    return point,L


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    # Recorded exact LDL pivots of an order-101 matrix can exceed Python's
    # default conversion length even when every source coefficient is short.
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(100000)
    parser=ArgumentParser(description=__doc__)
    for arg in ("parent","model","point","output"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    parent,target,path,out=((ROOT/k).resolve() for k in (args.parent,args.model,args.point,args.output))
    base=ROOT/"results/compact_distance_20261223/n9"
    if (parent.parent!=base or target.parent!=base or not path.is_relative_to(base) or out.parent!=target or out.exists()):
        raise ValueError("Use retained dimension-nine models, a rational witness, and a fresh target output folder")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as full
    from research.global_formulation.compact_nine_traces import trace_forms
    from research.global_formulation.compact_nine_strict import prefix
    def read(path): return json.loads(path.read_bytes())
    src=parent/"model.json"
    dest=target/"model.json"
    files=[Path(__file__),Path(conic.__file__),Path(gate.__file__),Path(full.__file__),
           ROOT/"research/global_formulation/compact_nine_traces.py",ROOT/"research/global_formulation/compact_nine_strict.py",
           path,src,dest,parent/"registration/result.json",target/"registration/result.json"]
    def bind(): return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in files}
    pins=bind()
    for folder in (parent,target):
        gate.check_registered_input(gate.file_digest(folder/"model.json"),folder/"registration/result.json")
    assert read(target/"registration/result.json")["parent_input_sha256"]==gate.file_digest(src)
    old=conic.read_model(src)
    new=conic.read_model(dest)
    parent_vars=old["variables"]
    assert new["variables"][:len(parent_vars)]==parent_vars
    nb,ne=len(old["blocks"]),len(old["equations"])
    assert new["blocks"][:nb]==old["blocks"] and new["equations"][:ne]==old["equations"]
    point={k:Q(v) for k,v in read(path).items()}
    pc=conic.check_point(old,point)
    parent_witness=pc["candidate_sha256"]
    del old,pc
    tags=[t for t in full.TYPES if point[prefix(t)+"mass"]==1]
    assert len(tags)==1 and sum(point[prefix(t)+"mass"] for t in full.TYPES)==1
    t=tags[0]
    s=prefix(t)
    A=full.metric(t)
    Ai=trace_forms()[2][t]
    n=len(A)
    h=[point[s+f"height_{i}"] for i in range(n)]
    H=[[point[s+f"square_{min(i,j)}_{max(i,j)}"] for j in range(n)] for i in range(n)]
    E=point[s+"energy"]
    assert E==sum(Ai[i][j]*H[i][j] for i in range(n) for j in range(n))
    assert E==sum(v for k,v in point.items() if k.startswith("E_"))
    conic.psd_pivots([[H[i][j]-h[i]*h[j] for j in range(n)] for i in range(n)])
    tag="diameter_"+t.replace(":","_")+"_"+t.replace(":","_")
    c=full.cell(tag,A,Ai,A,Ai,True,(t,t))
    added=new["variables"][len(parent_vars):]
    assert all(k.startswith("diameter_") for k in added)
    is_full=any(b["name"]==tag+"_moment" for b in new["blocks"][nb:])
    families=["product_with_residual"] if is_full else ["independent_cross","product_with_residual"]
    report=dict(status="NO_EXACT_COMPLETION",source_bindings=pins,verified_parent_point=parent_witness,
                frame_type=t,energy=E,full_joint_variant=is_full,attempts=[],accepted_bounds_changed=False)
    out.mkdir()
    for family in families:
        observation,L=completion(h,H,A,E,family,c)
        conic.psd_pivots(L)
        candidate={**point,**{k:observation.get(k,Q(0)) for k in added}}
        fails=[]
        for idx,row in enumerate(new["equations"][ne:],ne):
            if conic.value(row,candidate): fails.append(new["metadata"]["equality_labels"][idx])
        # Test the discrete constraints before undertaking large exact LDLs.
        for b in new["blocks"][nb:]:
            if len(b["entries"])==1 and conic.value(b["entries"][0][0],candidate)<0: fails.append(b["name"])
        if fails:
            report["attempts"].append(dict(family=family,failed_rows=fails))
            continue
        try:
            check=conic.check_point(new,candidate)
        except ValueError as err:
            report["attempts"].append(dict(family=family,first_exact_failure=str(err)))
            continue
        conic.write_json(out/"original_point.exact.json",candidate)
        saved={k:Q(v) for k,v in read(out/"original_point.exact.json").items()}
        replay=conic.check_point(new,saved)
        assert replay["candidate_sha256"]==check["candidate_sha256"] and saved[s+"mass"]==1
        conic.write_json(out/"original_check.json",replay)
        report.update(status="EXACT_ORIGINAL_DIAMETER_SDP_FEASIBLE",completion=family,
                      point_sha256=check["candidate_sha256"],original_cones=len(check["blocks"]),
                      original_equations=check["equalities_checked"],radius=saved["strict_cosh_squared_radius"])
        break
    assert pins==bind()
    conic.write_json(out/"result.json",report)
    print(report["status"],t,report.get("completion"),flush=True)


if __name__=="__main__":main()
