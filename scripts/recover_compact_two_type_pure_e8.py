"""Search the pure E8 section of the matched two-type model and replay the full scientific input."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read
import check_compact_two_type_opening_rows as opening


TWO_TYPE=opening.BASE.parent/"twoTypeOpening1sdp"
AXIS_BUDGET=opening.BASE.parent/"axisBudget1sdp"
SOURCE=opening.PURE


def image(form,subs,conic):
    return conic.plus(*({"":v} if not k else conic.times(v,subs[k]) for k,v in form.items()))


def pure_section(names,maps,point,conic):
    """Exactly impose the original vanishing occupations and the unit E8 endpoint mass."""
    targets={k:Q(0) for k in point if "D9" in k or "B9" in k or k.startswith("law_")}
    targets.update({k:Q(1) for k in ("N_E8","N_A1","flow_E8_1_wall_256_1_mass")})
    assert all(point[k]==v for k,v in targets.items())
    # Most prepared coordinates are themselves scaled original observables.
    # Use single-coordinate rows first to keep the remaining exact section sparse.
    forms=[conic.plus(maps[k],{"":-v}) for k,v in targets.items()]
    fixed={}
    more=[]
    for f in forms:
        terms=f.keys()-{""}
        if len(terms)==1:
            k,=terms
            val=-f.get("",Q(0))/f[k]
            assert k not in fixed or fixed[k]==val
            fixed[k]=val
        elif f:
            more.append(f)
    pivot={}
    rank={n:i for i,n in enumerate(names)}
    for raw in more:
        f={k:v for k,v in raw.items() if k not in fixed}
        f=conic.plus(f,{"":sum(v*fixed[k] for k,v in raw.items() if k in fixed)})
        for k in list(f):
            if k in pivot and k in f:
                f=conic.plus(f,conic.times(f[k],pivot[k]),{k:-f[k]})
        terms=f.keys()-{""}
        if not terms:
            assert not f,"Inconsistent pure E8 section equations"
            continue
        k=min(terms,key=rank.get)
        q=f.pop(k)
        row=conic.times(-1/q,f)
        for old,v in pivot.items():
            if k in v:
                pivot[old]=conic.plus(v,conic.times(v[k],row),{k:-v[k]})
        pivot[k]=row
    active=[k for k in names if k not in fixed and k not in pivot]
    subs={k:({"":fixed[k]} if fixed[k] else {}) if k in fixed else pivot[k] if k in pivot else {k:Q(1)} for k in names}
    assert all(f.keys()<=set(active)|{""} for f in subs.values())
    assert all(not image(f,subs,conic) for f in forms)
    # Recover each initial active coordinate from its inherited observable.
    anchors={}
    for k,f in maps.items():
        if k in active and f.keys()-{""}=={k}:
            anchors[k]=(point[k]-f.get("",Q(0)))/f[k]
    for k,f in maps.items():
        row=image(f,subs,conic)
        terms=row.keys()-{""}
        if len(terms)==1:
            n,=terms
            if n not in anchors:
                anchors[n]=(point[k]-row.get("",Q(0)))/row[n]
    seed={n:anchors.get(n,Q(0)) for n in active}
    return active,subs,seed,dict(fixed_prepared=len(fixed),additional_affine_pivots=len(pivot),
                                active_dimension=len(active),original_pure_conditions=len(forms),
                                seed_coordinates_from_existing_observations=len(anchors))


def restricted_data(data,layout,names,active,subs):
    import numpy as np
    from scipy.sparse import coo_matrix
    index={k:i for i,k in enumerate(active)}
    rr,cc,val=[],[],[]
    const=[]
    for i,name in enumerate(names):
        row=subs[name]
        const.append(float(row.get("",0)))
        for k,v in row.items():
            if k:
                rr.append(i);cc.append(index[k]);val.append(float(v))
    P=coo_matrix((val,(rr,cc)),shape=(len(names),len(active))).tocsc()
    A=(data["A"]@P).tocsr()
    A.eliminate_zeros()
    b=data["b"]-data["A"]@np.array(const)
    # Constant-only cone entries cannot steer the candidate. Drop an entire
    # constant cone only in the numerical objective; the original replay checks it.
    scalar=layout["scalar_cones"]
    keep=list(np.flatnonzero(np.diff(A.indptr[:scalar+1])))
    sizes=[]
    ns=len(keep)
    pos=scalar
    for n in layout["PSD_sizes"]:
        end=pos+n*(n+1)//2
        if A.indptr[end]>A.indptr[pos]:
            keep.extend(range(pos,end))
            sizes.append(n)
        pos=end
    assert pos==A.shape[0]
    return dict(A=A[keep,:],b=b[keep],c=np.zeros(len(active))),dict(layout,scalar_cones=ns,
                     PSD_sizes=sizes,canonical_rows=len(keep)),dict(original_rows=len(b),moving_rows=len(keep),
                     moving_scalar_rows=ns,moving_matrix_blocks=len(sizes))


def target_fit(data,layout,rows,active,anchor,eps,reserve):
    import numpy as np
    import scipy.sparse as sp
    threshold=np.array([float(f.get("",0)-eps) for f in rows.values()])
    extra=sp.csr_matrix([[-float(f.get(k,0)) for k in active] for f in rows.values()])
    seed=np.array([float(anchor[k]) for k in active])
    # Keep a small fraction of the old parent's positive cone spectra where possible.
    # The six explicit new targets are always imposed as well.
    b=data["b"]-float(reserve)*(data["b"]-data["A"]@seed)
    A=sp.vstack((extra,data["A"]),format="csr")
    return dict(A=A,b=np.r_[threshold,b],c=data["c"]),dict(layout,scalar_cones=layout["scalar_cones"]+len(rows),
                                                            canonical_rows=A.shape[0])


def candidates(result,start,anchor,rows,active,conic):
    import numpy as np
    if result.shape!=(len(active),) or not np.isfinite(result).all():
        return
    x={k:start[k]+Q.from_float(float(v))-Q.from_float(float(start[k])) for k,v in zip(active,result,strict=True)}
    yield "fitted",x
    # The old point is a feasible anchor for all inherited cones. Preserve
    # the exact new halfspaces when moving back toward it.
    limit=Q(1)
    for f in rows.values():
        a,b=conic.value(f,x),conic.value(f,anchor)
        if a<0:
            return
        if b<0:
            limit=min(limit,a/(a-b))
    if limit<=0:
        return
    for k in (Q(1,100),Q(1,2),Q(99,100)):
        mix=k*limit
        yield "anchor_"+str(k),{n:x[n]+mix*(anchor[n]-x[n]) for n in active}


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--model",choices=(TWO_TYPE.name,AXIS_BUDGET.name),default=TWO_TYPE.name)
    parser.add_argument("--output",default="pureE8Fit1")
    parser.add_argument("--seconds",type=int,default=75,help="Time allowance per numerical stage")
    parser.add_argument("--iterations",type=int,default=2500)
    parser.add_argument("--skip-clarabel",action="store_true")
    parser.add_argument("--resume",help="A prior same-model pure-section candidate directory")
    args=parser.parse_args()
    assert 5<=args.seconds<=220 and 1<=args.iterations<=10000
    model_dir=opening.BASE.parent/args.model
    out=(model_dir/args.output).resolve()
    assert out.parent==model_dir and not out.exists()
    import numpy as np
    import check_compact_pure_e8_section as prior
    import fit_compact_cone_distance as fit
    import repair_compact_native_active_faces as recovery
    import compare_conic_solvers_20261126 as backend
    from research.global_formulation import conic,solver_gate as gate

    ready=model_dir/"ready1"
    pre,data,layout,paths=fit.inputs(model_dir,ready,model_dir/"encoding1")
    reg=read(model_dir/"result.json")
    two=read(TWO_TYPE/"result.json")
    old=read(SOURCE/"result.json")
    oldfile=SOURCE/"original_point.exact.json"
    assert pre["frozen_input_sha256"]==reg["model_sha256"]
    assert two["parent_sha256"]==old["original_model_sha256"]==old["verified_preflight"]["frozen_input_sha256"]
    assert gate.file_digest(TWO_TYPE/"model.json")==two["model_sha256"]
    if model_dir==AXIS_BUDGET:
        assert reg["parent_sha256"]==two["model_sha256"] and reg["added_cones"]==17
    assert old["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and old["original_point_sha256"]==gate.file_digest(oldfile)
    assert reg["added_equations"]==reg["added_variables"]==0
    paths.extend([oldfile,SOURCE/"result.json",model_dir/"result.json",TWO_TYPE/"result.json",TWO_TYPE/"model.json",Path(__file__).resolve(),
                  Path(prior.__file__).resolve(),Path(opening.__file__).resolve(),opening.OUT])
    source={k:Q(v) for k,v in read(oldfile).items()}
    names=recovery.variable_order(ready/"equilibrated.exact.json")
    maps={k:{n:Q(c) for n,c in row.items()} for k,row in read(ready/"equilibrated_substitutions.exact.json").items()}
    assert {n for row in maps.values() for n in row if n}<=set(names) and maps.keys()==source.keys()
    assert len(names)==data["A"].shape[1]
    active,subs,anchor,section=pure_section(names,maps,source,conic)
    reduced,packing,sizes=restricted_data(data,layout,names,active,subs)
    del data,layout
    gc.collect()
    model=conic.read_model(model_dir/"model.json")
    blocks=sorted(model["blocks"],key=lambda b:len(b["entries"]))
    e8=opening.e8_rows()
    original_openings=set(e8)
    d9={opening.DROW}
    if model_dir==AXIS_BUDGET:
        from research.global_formulation import compact_axis_residual_budget as budget
        axis_rows={n:f for n,f,_ in budget.row_data()}
        new_e8={n:f for n,f in axis_rows.items() if n.startswith("axis_residual_budget_E8_")}
        new_d9={n for n in axis_rows if n.startswith("axis_residual_budget_D9_")}
        assert len(new_e8)==8 and len(new_d9)==9 and set(axis_rows)==new_e8.keys()|new_d9
        assert {b["name"]:b["entries"] for b in blocks if b["name"] in axis_rows}=={n:[[f]] for n,f in axis_rows.items()}
        paths.append(Path(budget.__file__).resolve())
        e8.update(new_e8)
        d9.update(new_d9)
    row_slots={b["name"]:b["entries"] for b in blocks if b["name"] in e8 or b["name"] in d9}
    assert set(row_slots)==e8.keys()|d9 and all(row_slots[k]==[[f]] for k,f in e8.items())
    section_rows={k:image(image(f,maps,conic),subs,conic) for k,f in e8.items()}
    assert all(not image(image(row_slots[k][0][0],maps,conic),subs,conic) for k in d9)
    def prepared(active_point):
        return {k:conic.value(f,active_point) for k,f in subs.items()}
    base_free=prepared(anchor)
    anchor_change=sum(conic.value(f,base_free)!=source[n] for n,f in maps.items())
    source_prices={k:conic.value(f,source) for k,f in e8.items()}
    assert {k:source_prices[k] for k in original_openings}=={k:Q(v) for k,v in read(opening.OUT)["prices"]["pure_E8"].items() if k!=opening.DROW}
    start=dict(anchor)
    if args.resume:
        folder=(model_dir/args.resume).resolve()
        assert folder.parent==model_dir
        rc=read(folder/"result.json")
        file=folder/"active_candidate.exact.json"
        assert rc["verified_preflight"]==pre and rc["active_candidate_sha256"]==gate.file_digest(file)
        start={k:Q(v) for k,v in read(file).items()}
        assert start.keys()==anchor.keys()
        paths.extend([folder/"result.json",file])
    pins=fit.pin(paths)
    out.mkdir()
    report=dict(status="NO_EXACT_PURE_E8_FEASIBILITY_DECISION",source_sha256=pins,
                source_point_sha256=old["original_point_sha256"],verified_preflight=pre,
                original_model_sha256=reg["model_sha256"],section=section,encoding_sizes=sizes,
                parent_anchor_original_coordinate_changes=anchor_change,initial_geometry_rows=source_prices,
                numerical_stages={},exact_tests={},accepted_bounds_changed=False,scientific_model_changed=False)
    best=start
    winner=None
    def test(stage,x):
        nonlocal winner,best
        slacks={k:conic.value(f,x) for k,f in section_rows.items()}
        if min(slacks.values())<0:
            report["exact_tests"][stage]=dict(geometry_slacks=slacks)
            return False
        best=x
        found,checks=prior.original_test(prepared(x),maps,model,blocks,recovery,conic)
        report["exact_tests"][stage]=dict(geometry_slacks=slacks,original=checks)
        if found is None:
            return False
        winner=found
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",winning_candidate=stage,checks=checks["methods"],
                      original_equations=len(model["equations"]),original_cones=len(blocks))
        return True
    for stage,eps,reserve,method in (("positive_margin",Q(1,1024),Q(1,1024),"distance"),
                                     ("interior_conic",Q(1,1024),Q(0),"clarabel"),
                                     ("closure",Q(0),Q(0),"distance")):
        if method=="clarabel" and args.skip_clarabel:
            continue
        moving_rows={k:f for k,f in section_rows.items() if f.keys()-{""}}
        assert all(f.get("",0)>=0 for k,f in section_rows.items() if k not in moving_rows)
        numerical,packed=target_fit(reduced,packing,moving_rows,active,anchor,eps,reserve)
        step=out/stage
        step.mkdir()
        if method=="distance":
            initial=np.array([float(start[k]) for k in active])
            result,search=fit.fit(numerical,packed,initial,step,args.seconds,args.iterations)
        else:
            try:
                result,meta=backend.solve(numerical,packed,step,"clarabel",args.seconds,200)
            except (ImportError,ValueError,RuntimeError,FloatingPointError) as exc:
                report["numerical_stages"][stage]=dict(backend=method,geometry_margin=eps,
                    reserved_parent_fraction=reserve,solver_error=str(exc))
                continue
            result=result["x"]
            search=backend.safe_json(meta)
        report["numerical_stages"][stage]=dict(backend=method,geometry_margin=eps,reserved_parent_fraction=reserve,record=search)
        last=None
        for name,x in candidates(result,start,anchor,section_rows,active,conic):
            if name=="fitted":
                last=x
            if test(stage+"_"+name,x):
                break
        if winner is not None:
            break
        if last is not None:
            start=last
            if not any("original" in t for t in report["exact_tests"].values()):
                best=last
    if winner is not None:
        path=out/"original_point.exact.json"
        conic.write_json(path,winner)
        reloaded={k:Q(v) for k,v in read(path).items()}
        assert reloaded==winner and all(conic.value(row,reloaded)==0 for row in model["equations"])
        failed,counts,_,_=recovery.inspect(model,blocks,reloaded,1)
        assert not failed and counts==report["checks"] and sum(counts.values())==len(blocks)
        report["original_point_sha256"]=gate.file_digest(path)
    elif not any("original" in t for t in report["exact_tests"].values()):
        found,census=prior.original_test(prepared(best),maps,model,blocks,recovery,conic)
        assert found is None
        report["exact_tests"]["best_complete_input"]=dict(original=census,geometry_slacks={
            k:conic.value(f,best) for k,f in section_rows.items()})
    pointfile=out/"active_candidate.exact.json"
    conic.write_json(pointfile,best)
    report["active_candidate_sha256"]=gate.file_digest(pointfile)
    assert fit.pin(paths)==pins
    conic.write_json(out/"result.json",report)
    print(report["status"],report.get("winning_candidate"),section,sizes,flush=True)


if __name__=="__main__":
    main()
