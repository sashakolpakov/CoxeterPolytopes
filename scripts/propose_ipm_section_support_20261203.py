"""Extract coordinate-name seeds from a crossover-free numerical IPM solution.

Takes a saved native rational problem, maximizes its unscaled original
objective, and evaluates the returned binary point against every original
rational section row. Pure homogeneous singleton inequalities are represented
as exact zero variable bounds in the numerical input. Other rows keep their
original rational representation on disk. Each exported name set is only a
proposal for a later exact restricted solve. No basis or optimality premise.
"""
import argparse
from array import array
from fractions import Fraction as F
import json
import math
import os
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from scripts import probe_registered_polygon_witness_20261202 as seeds
from research.global_formulation import conic, projected_lp_solver as exact, projected_soplex as native
from research.global_formulation.projected_soplex_warm import _as_float


def _read(path):
    return json.loads(path.read_bytes())


def _input(path,hashes):
    path=path.resolve(strict=True)
    if path.is_file() and path.name!="problem.exact.json":
        raise ValueError("Expected a native problem.exact.json or its directory")
    base=path.parent if path.is_file() else path
    base=base if (base/"problem.exact.json").is_file() else base/"rational"
    if not base.is_relative_to(ROOT/"results"):
        raise ValueError("Expected preserved native input under results")
    model_path,obj_path=base/"problem.exact.json",base/"objective.exact.json"
    receipts=[base/"result.json",base.parent/"result.json",base.parent/"basis.json"]
    receipt=next((p for p in receipts if p.is_file()),None)
    if receipt is None:
        raise ValueError("No existing native receipt binds this rational section")
    for p in (model_path,obj_path,receipt):
        hashes[str(p)]=native._sha(p)
    model=conic.read_model(model_path)
    obj={k:F(v) for k,v in _read(obj_path).items()}
    record=_read(receipt)
    if (record.get("model_sha256")!=exact._digest(model) or record.get("objective_sha256")!=exact._digest(obj)
            or record.get("maximize",True) is not True):
        raise ValueError("Native receipt belongs to a different section or objective")
    if receipt.name=="result.json":
        artifacts=record["artifact_sha256"]
        if any(artifacts[p.name]!=hashes[str(p)] for p in (model_path,obj_path)):
            raise ValueError("Native exact input bytes changed")
    return model,obj,record["model_sha256"],record["objective_sha256"]


def _compact(spec,hs,np):
    names,ineq,eq,q,q0=spec
    n=len(names)
    lb,ub=np.full(n,-hs.kHighsInf),np.full(n,hs.kHighsInf)
    lower,upper=array("d"),array("d")
    vals,idx,beg=array("d"),array("i"),array("i",[0])
    singletons=0
    for equations,rows in ((True,eq),(False,ineq)):
        for terms,c in rows:
            if not equations and not c and len(terms)==1:
                j,a=next(iter(terms.items()))
                if a>0:
                    lb[j]=0.
                else:
                    ub[j]=0.
                singletons+=1
                continue
            scale=max((abs(a) for a in terms.values()),default=F(0))
            scale=max(scale,abs(c)) or F(1)
            for j,a in sorted(terms.items()):
                vals.append(_as_float(a/scale))
                idx.append(j)
            rhs=_as_float(-c/scale)
            lower.append(rhs)
            upper.append(rhs if equations else hs.kHighsInf)
            beg.append(len(vals))
    lp=hs.HighsLp()
    lp.num_col_,lp.num_row_=n,len(lower)
    lp.sense_=hs.ObjSense.kMaximize
    lp.col_cost_=np.array([_as_float(q.get(j,0)) for j in range(n)])
    lp.offset_=_as_float(q0)
    lp.col_lower_,lp.col_upper_=lb,ub
    lp.row_lower_,lp.row_upper_=np.asarray(lower),np.asarray(upper)
    lp.a_matrix_.format_=hs.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_,lp.a_matrix_.num_row_=n,len(lower)
    lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=np.asarray(beg),np.asarray(idx),np.asarray(vals)
    return lp,dict(columns=n,original_equalities=len(eq),original_inequalities=len(ineq),
                   original_pure_singleton_rows_in_bounds=singletons,zero_lower_bounds=int(np.sum(lb==0)),
                   zero_upper_bounds=int(np.sum(ub==0)),compact_rows=len(lower),submitted_nonzero=len(vals))


def _residuals(spec,values):
    names,ineq,eq,q,q0=spec
    x=[F.from_float(float(z)) for z in values]
    out={}
    for sense,rows in (("equality",eq),("inequality",ineq)):
        maximum,index,violations=F(0),None,0
        for j,(terms,c) in enumerate(rows):
            slack=c+exact._dot(terms,x)
            error=abs(slack) if sense=="equality" else max(F(0),-slack)
            if error:
                violations+=1
                if error>maximum:
                    maximum,index=error,j
        out[sense]=dict(checked=len(rows),nonzero_violations=violations,
                         worst_zero_based_row=index,max_violation=maximum,
                         max_violation_approx=float(maximum))
    objective=F(q0)+exact._dot(q,x)
    return dict(original_section_residuals=out,original_maximize_objective=objective,
                original_maximize_objective_approx=float(objective),original_coordinates=len(names))


def run(args,owner):
    import highspy as hs
    import highspy._core
    import numpy as np
    out=args.output.resolve()
    if out.parent!=ROOT/"results" or out.exists() or not 0<args.seconds<=720:
        raise ValueError("Use a fresh direct results output and a bounded time allowance")
    cutoffs=sorted(set(args.cutoff if args.cutoff is not None else (0,1.e-12,1.e-10,1.e-8,1.e-6,1.e-4)))
    if not cutoffs or any(not math.isfinite(t) or t<0 for t in cutoffs):
        raise ValueError("Require finite nonnegative absolute thresholds")
    binding_files=(Path(__file__),Path(seeds.__file__),Path(native.__file__),Path(exact.__file__),
                   Path(conic.__file__),Path(sys.modules[_as_float.__module__].__file__))
    hashes={str(p.resolve()):native._sha(p) for p in binding_files}
    model,obj,model_hash,obj_hash=_input(args.problem,hashes)
    spec=exact._spec(model,obj)
    names=spec[0]
    known=set()
    for p in args.seed:
        known.update(seeds._seed_support(p,hashes,set()))
    outside=len(known-set(names))
    known.intersection_update(names)
    lp,compact=_compact(spec,hs,np)
    engine=hs.Highs()
    opts=dict(threads=1,parallel="off",presolve="on",solver="ipm",run_crossover="off",
              log_to_console=False,time_limit=float(args.seconds),log_file=str(out/"highs.log"),
              ipm_optimality_tolerance=1.e-10,primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9)
    out.mkdir()
    for k,v in opts.items():
        if engine.setOptionValue(k,v)!=hs.HighsStatus.kOk:
            raise ValueError("HiGHS rejected option "+k)
    accepted=False
    for threshold in (1.e-12,1.e-11,1.e-10,1.e-9):
        if engine.setOptionValue("small_matrix_value",threshold)==hs.HighsStatus.kOk:
            accepted=True
            break
    option_status,threshold=engine.getOptionValue("small_matrix_value")
    if option_status==hs.HighsStatus.kOk:
        opts["small_matrix_value"]=threshold
    elif accepted:
        raise ValueError("Could not confirm accepted small-matrix threshold")
    passed=engine.passModel(lp)
    if passed==hs.HighsStatus.kError:
        raise ValueError("HiGHS rejected compact original LP")
    actual=engine.getNumNz()
    nruns=engine.run()
    info,solution=engine.getInfo(),engine.getSolution()
    result=dict(status="NO_NUMERICAL_PRIMAL",native_section_sha256=model_hash,objective_sha256=obj_hash,
                compact=compact,native_matrix_nonzeros=actual,options=opts,solver=engine.version(),
                highspy_binary_sha256=native._sha(hs._core.__file__),pass_status=passed.name,solver_status=nruns.name,
                model_status=engine.getModelStatus().name,ipm_iterations=info.ipm_iteration_count,
                crossover_iterations=info.crossover_iteration_count,registered_upper_bound_claimed=False,
                exact_feasibility_claimed=False,known_seed_names_inside_section=len(known),
                omitted_known_seed_names_outside_section=outside,input_sha256=hashes,seeds=[])
    if nruns!=hs.HighsStatus.kError and solution.value_valid:
        v=np.asarray(solution.col_value,dtype=float)
        if v.shape!=(len(names),) or not np.all(np.isfinite(v)):
            raise ValueError("Native postsolve did not return finite original coordinates")
        reported=engine.getObjectiveValue()
        result.update(status="NUMERICAL_IPM_SUPPORT_SEEDS",
                      native_reported_maximize_objective=reported if math.isfinite(reported) else None,
                      **_residuals(spec,v))
        for j,threshold in enumerate(cutoffs):
            chosen={names[i] for i in np.flatnonzero(np.abs(v)>threshold)}
            combined=chosen|known
            file=out/f"seed-numeric-{j:02d}.json"
            native._json(file,dict(schema="projected-ipm-support-seed-v1",status="APPROXIMATE_SUPPORT_ONLY",
                retained_bank=sorted(combined),positive_prices=[],absolute_cutoff=threshold,
                native_positive_count=int(np.sum(v>threshold)),native_negative_count=int(np.sum(v< -threshold)),
                native_names=len(chosen),known_seed_names_added=len(known-chosen),
                numerical_values_are_not_bounds=True))
            result["seeds"].append(dict(path=file.name,sha256=native._sha(file),cutoff=threshold,count=len(combined)))
    if owner!=os.getppid() or any(native._sha(p)!=h for p,h in hashes.items()):
        raise ValueError("A bound source or scientific watchdog owner changed")
    native._json(out/"result.json",result)
    print(json.dumps({k:result[k] for k in ("status","model_status","seeds")}),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--seed",type=Path,action="append",default=[])
    parser.add_argument("--cutoff",type=float,action="append")
    parser.add_argument("--seconds",type=int,default=180)
    args=parser.parse_args()
    fd,owner=native._lock()
    try:
        run(args,owner)
    finally:
        os.close(fd)


if __name__=="__main__":
    main()
