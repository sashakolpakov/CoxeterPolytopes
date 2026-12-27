"""Test exact attainment of the current global deficit bound in the axis-budget SDP."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read
import recover_compact_two_type_pure_e8 as pure


MODEL=pure.AXIS_BUDGET
SOURCE=MODEL/"pureE8Fit1"
JUNG=Q(10000,1212201)


def impose(form,subs,active,conic):
    """Eliminate one affine equation from the common exact parametrization."""
    row=pure.image(form,subs,conic)
    used=row.keys()-{""}
    if not used:
        assert not row,"Inconsistent constant on the selected face"
        return None
    key=max(sorted(used),key=lambda k:abs(row[k]))
    val=row.pop(key)
    replacement=conic.times(-1/val,row)
    for n,f in subs.items():
        if key in f:
            subs[n]=conic.plus(f,{key:-f[key]},conic.times(f[key],replacement))
    active.remove(key)
    assert not pure.image(form,subs,conic)
    return key


def zero_faces(prepared,subs,active,conic):
    """A diagonal identically zero forces its entire row to vanish."""
    pivots=[]
    while True:
        before=len(pivots)
        for b in prepared["blocks"]:
            matrix=b["entries"]
            if len(matrix)==1:
                continue
            for i,row in enumerate(matrix):
                if pure.image(row[i],subs,conic):
                    continue
                for f in row:
                    key=impose(f,subs,active,conic)
                    if key is not None:
                        pivots.append((b["name"],i,key))
        if len(pivots)==before:
            return pivots


def packing(prepared,subs,active,conic):
    """Substitute before numeric conversion, so a constant face has exact zero coefficients."""
    import numpy as np
    from scipy.sparse import csr_matrix
    scalar=[];psd=[]
    constants=0;deleted=0
    for b in prepared["blocks"]:
        mat=[[pure.image(f,subs,conic) for f in row] for row in b["entries"]]
        keep=[]
        for i,row in enumerate(mat):
            if not row[i]:
                assert not any(row)
            elif not any(row==mat[j] or all(not conic.plus(a,c) for a,c in zip(row,mat[j],strict=True)) for j in keep):
                keep.append(i)
        deleted+=len(mat)-len(keep)
        m=[[mat[i][j] for j in keep] for i in keep]
        if not any(f.keys()-{""} for row in m for f in row):
            if m:
                conic.psd_pivots([[f.get("",Q(0)) for f in row] for row in m])
            constants+=1
        elif len(m)==1:
            scalar.append(m)
        else:
            psd.append(m)
    cid={k:i for i,k in enumerate(active)}
    rr=[];cols=[];vals=[];rhs=[]
    for mat in scalar+psd:
        for i,row in enumerate(mat):
            for j in range(i,len(mat)):
                f=row[j]
                scale=1. if i==j else np.sqrt(2.)
                for n,c in f.items():
                    if n:
                        rr.append(len(rhs));cols.append(cid[n]);vals.append(-scale*float(c))
                rhs.append(scale*float(f.get("",0)))
    A=csr_matrix((vals,(rr,cols)),shape=(len(rhs),len(active)))
    assert np.isfinite(A.data).all() and np.isfinite(rhs).all()
    return dict(A=A,b=np.array(rhs),c=np.zeros(len(active))),dict(scalar_cones=len(scalar),PSD_sizes=[len(x) for x in psd]),dict(
        constant_blocks=constants,removed_zero_or_duplicate_directions=deleted,scalar_cones=len(scalar),PSD_cones=len(psd))


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--target",type=Q,default=JUNG)
    parser.add_argument("--output",default="pureE8Cap1")
    parser.add_argument("--seconds",type=int,default=60,help="Per-stage numerical time limit")
    args=parser.parse_args()
    assert 0<args.target<=JUNG and 5<=args.seconds<=150
    out=(MODEL/args.output).resolve()
    assert out.parent==MODEL and not out.exists()
    import numpy as np
    import check_compact_pure_e8_section as prior
    import compare_conic_solvers_20261126 as backend
    import fit_compact_cone_distance as fit
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic,solver_gate as gate

    pre,data,layout,paths=fit.inputs(MODEL,MODEL/"ready1",MODEL/"encoding1")
    ready=MODEL/"ready1/equilibrated.exact.json"
    model=conic.read_model(MODEL/"model.json")
    prepared=conic.read_model(ready)
    assert not prepared["equations"] and data["A"].shape[1]==len(prepared["variables"])
    assert len(prepared["blocks"])==layout["scalar_cones"]+len(layout["PSD_sizes"])
    del data,layout
    upperfile=MODEL/"globalDeficitDiagonals1/global/original_check.json"
    upper=read(upperfile)
    assert upper["audit"]["exact_optimum_verified"] and upper["extra_original_type_mass_equality"] is None
    assert Q(upper["upper_bound"])==JUNG
    deficit={"":Q(1),**{k:Q(-1) for k in model["variables"] if k.startswith("E_")}}
    jung,=(b for b in model["blocks"] if b["name"]=="all_center_nine_contact_diameter_gap")
    assert jung["entries"]==[[conic.plus({"":JUNG.numerator},conic.times(-JUNG.denominator,deficit))]]
    cert=read(SOURCE/"result.json")
    pointfile=SOURCE/"original_point.exact.json"
    assert cert["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and cert["verified_preflight"]==pre
    assert cert["original_point_sha256"]==gate.file_digest(pointfile)
    assert cert["original_cones"]==len(model["blocks"])==132991
    src={k:Q(v) for k,v in read(pointfile).items()}
    maps={k:{n:Q(v) for n,v in f.items()} for k,f in read(MODEL/"ready1/equilibrated_substitutions.exact.json").items()}
    names=prepared["variables"]
    active,subs,seed,section=pure.pure_section(names,maps,src,conic)
    source_free={k:conic.value(f,seed) for k,f in subs.items()}
    assert all(conic.value(f,source_free)==src[k] for k,f in maps.items())
    target=conic.plus(deficit,{"":-args.target})
    projected=pure.image(target,maps,conic)
    current=pure.image(projected,subs,conic)
    # Project the first trial to the cap with relative coordinate changes.
    weights={k:c*max(abs(seed[k]),Q(1,1000))**2 for k,c in current.items() if k}
    rate=conic.value(current,seed)/sum(current[k]*w for k,w in weights.items())
    seed.update({k:seed[k]-rate*w for k,w in weights.items()})
    assert conic.value(current,seed)==0
    cap_pivot=impose(projected,subs,active,conic)
    pivots=zero_faces(prepared,subs,active,conic)
    assert prior.RADIUS in active and not pure.image(projected,subs,conic)
    numerical,pack,info=packing(prepared,subs,active,conic)
    paths.extend([upperfile,SOURCE/"result.json",pointfile,Path(__file__).resolve(),Path(pure.__file__).resolve(),Path(prior.__file__).resolve()])
    pins=fit.pin(paths)
    seed={k:seed[k] for k in active}
    blocks=sorted(model["blocks"],key=lambda b:len(b["entries"]))
    out.mkdir()
    report=dict(status="NO_EXACT_ATTAINMENT_DECISION",target=args.target,proved_global_upper_bound=JUNG,
        source_point_sha256=cert["original_point_sha256"],source_deficit=conic.value(deficit,src),source_sha256=pins,
        original_model_sha256=pre["frozen_input_sha256"],verified_preflight=pre,pure_section=section,
        active_variables=len(active),cap_pivot=cap_pivot,zero_diagonal_pivots=pivots,packing=info,
        reciprocal_radius_free=True,checks_by_stage={},scientific_model_changed=False,accepted_bounds_changed=False)
    def check(tag,x):
        free={k:conic.value(f,x) for k,f in subs.items()}
        assert conic.value(projected,free)==0
        pt,check=prior.original_test(free,maps,model,blocks,repair,conic)
        report["checks_by_stage"][tag]=check
        if pt is None:
            return False
        assert conic.value(deficit,pt)==args.target
        saved=out/"original_point.exact.json"
        conic.write_json(saved,pt)
        pt2={k:Q(v) for k,v in read(saved).items()}
        assert pt2==pt and conic.value(deficit,pt2)==args.target
        assert all(conic.value(f,pt2)==0 for f in model["equations"])
        failed,counts,_,_=repair.inspect(model,blocks,pt2,1)
        assert not failed and counts==check["methods"] and sum(counts.values())==len(blocks)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",attains_global_upper=(args.target==JUNG),
            proved_sdp_optimum=args.target if args.target==JUNG else None,checks=counts,
            original_point_sha256=gate.file_digest(saved),winning_candidate=tag,
            original_equations=len(model["equations"]),original_cones=len(blocks))
        return True
    def anchored(v):
        return {k:seed[k]+Q.from_float(float(z))-Q.from_float(float(seed[k])) for k,z in zip(active,v,strict=True)}
    if not check("exact_projection",seed):
        start=np.array([float(seed[k]) for k in active])
        conic_dir=out/"interior";conic_dir.mkdir()
        try:
            sol,meta=backend.solve(numerical,pack,conic_dir,"clarabel",args.seconds,200)
            report["interior_solver"]=backend.safe_json(meta)
            proposal=sol["x"]
            if str(meta["native_status"]) in ("Solved","AlmostSolved") and np.isfinite(proposal).all():
                start=proposal
        except (ImportError,RuntimeError,ValueError,FloatingPointError) as exc:
            report["interior_solver_error"]=str(exc)
        if not check("interior",anchored(start)):
            stage=out/"closure";stage.mkdir()
            v,details=fit.fit(numerical,pack,start,stage,args.seconds,3000)
            report["closure_fit"]=details
            check("closure",anchored(v))
    assert fit.pin(paths)==pins
    conic.write_json(out/"result.json",report)
    print(report["status"],report.get("proved_sdp_optimum"),report.get("winning_candidate"),flush=True)


if __name__=="__main__":
    main()
