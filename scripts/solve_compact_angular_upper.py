"""A nonzero reward for each column permits exact LP upper-bound recovery.

The proposal is numerical. Each asserted bound is a rational combination of
the registered original rows, including the explicit nonnegative rows.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from array import array
import os,sys,math,json,time
ROOT=Path(__file__).resolve().parents[1]


def prepare(spec):
    names,g,e,q,c=spec
    assert c==0 and len(q)==1
    positive={}
    normalize=[]
    for k,(d,b) in enumerate(g):
        if b:
            assert b==1 and d=={names.index("total"):-1}
            normalize.append(k)
        if not b and len(d)==1:
            j,v=next(iter(d.items()))
            if v==1:
                positive[j]=k
    assert set(positive)==set(range(len(names))) and len(normalize)==1
    assert all(not b for d,b in e)
    # Transport one explicit positive unit per column to a lower bound.
    omit=set(positive.values())
    order=[k for k in range(len(g)) if k not in omit]+list(range(len(g),len(g)+len(e)))
    assert len(order)+len(omit)==len(g)+len(e)
    return positive,normalize[0],order


def propose(output,spec,order,reward,options):
    import numpy as np
    import highspy
    names,g,e,q,c=spec
    rows=g+e
    size=len(names)
    lp=highspy.HighsLp()
    lp.num_col_=size
    lp.num_row_=len(order)
    lp.sense_=highspy.ObjSense.kMinimize
    lp.col_lower_=np.zeros(size)
    lp.col_upper_=np.full(size,highspy.kHighsInf)
    lp.col_cost_=np.array([-float(q.get(i,0)+reward) for i in range(size)])
    starts=array("i",[0])
    indexes=array("i")
    coef=array("d")
    lo=array("d")
    hi=array("d")
    small=0
    for k in order:
        d,b=rows[k]
        for j,v in d.items():
            a=float(v)
            if not math.isfinite(a) or v and not a:
                raise ArithmeticError("Invalid binary64 transport")
            indexes.append(j)
            coef.append(a)
            small+=abs(a)<=1e-12
        starts.append(len(coef))
        lo.append(-float(b))
        hi.append(-float(b) if k>=len(g) else highspy.kHighsInf)
    lp.row_lower_=np.asarray(lo)
    lp.row_upper_=np.asarray(hi)
    lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_,lp.a_matrix_.num_row_=size,len(order)
    lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=np.asarray(starts),np.asarray(indexes),np.asarray(coef)
    h=highspy.Highs()
    for key,value in options.items():
        assert h.setOptionValue(key,value)==highspy.HighsStatus.kOk,key
    assert h.setOptionValue("log_file",str(output/"highs.log"))==highspy.HighsStatus.kOk
    assert h.passModel(lp)!=highspy.HighsStatus.kError
    start=time.monotonic()
    ret=h.run()
    st=h.getModelStatus()
    info=h.getInfo()
    sol=h.getSolution()
    r=dict(status=str(st),api_status=str(ret),version=h.version(),columns=size,rows=len(order),
       original_nonzeros_without_unit_rows=len(coef),highs_nonzeros=h.getNumNz(),
       small_source_entries=small,positive_reward=str(reward),options=options,
       elapsed_seconds=time.monotonic()-start,iterations=info.ipm_iteration_count,
       crossover=info.crossover_iteration_count,simplex=info.simplex_iteration_count,
       numerical_only=True,dual_valid=sol.dual_valid,value_valid=sol.value_valid)
    if sol.value_valid and all(map(math.isfinite,sol.col_value)):
        vals=dict(zip(names,map(float,sol.col_value),strict=True))
        r.update(slack=vals["slack"],total=vals["total"],values=vals)
    mu=None
    if sol.dual_valid and all(map(math.isfinite,sol.row_dual)):
        mu=[0.0]*len(rows)
        for k,v in zip(order,sol.row_dual,strict=True):
            mu[k]=float(v)
    return r,mu


def repair(P,obj,spec,solver,positive,limit,mu):
    names,g,e,q,c=spec
    t=names.index("total")
    rows=g+e
    failures=[]
    for scale in (10**8,10**11,10**14,10**18,None):
        v=[Q(z) if not scale else Q(round(Q(z)*scale),scale) for z in mu]
        v[limit]=Q(0)
        lhs=[q.get(j,Q(0)) for j in range(len(names))]
        for k,((row,b),u) in enumerate(zip(rows,v,strict=True)):
            if k<len(g) and u<0:
                v[k]=Q(0)
                continue
            if u:
                assert not b
                for j,x in row.items():
                    lhs[j]+=x*u
        upper=max(Q(0),lhs[t])
        lhs[t]-=upper
        worst=max(lhs)
        if worst>0:
            failures.append((str(scale),str(worst),names[lhs.index(worst)]))
            continue
        v[limit]=upper
        for j,u in enumerate(lhs):
            v[positive[j]]-=u
        lam,nu=v[:len(g)],v[len(g):]
        dual=solver._dual(g,e,q,c,lam,nu,len(names))
        primal=solver._primal(g,e,q,c,[Q(0)]*len(names))
        assert dual["upper_bound"]==upper
        result=dict(schema="projected-scalar-lp-exact-optimization-v1",maximize=True,
            model_sha256=solver._digest(P),objective_sha256=solver._digest(obj),objective=solver._plain(obj),
            status="EXACT_LP_OPTIMUM_VERIFIED" if not upper else "EXACT_LP_BOUNDS_VERIFIED",
            primal=dict(values=dict.fromkeys(names,"0"),**solver._plain(primal)),
            dual=dict(scalar_multipliers=list(map(str,lam)),equality_multipliers=list(map(str,nu)),
                      **solver._plain(dual)),accepted_bounds_changed=False)
        if not upper:
            result["objective_value"]="0"
        return result,failures
    return None,failures


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the repository watchdog and assertions")
    from solve_compact_angular_lp import inherited_lock
    inherited_lock()
    p=ArgumentParser()
    p.add_argument("--model",type=Path,required=True)
    p.add_argument("--name",required=True)
    p.add_argument("--reward",type=Q,default=Q(1,10**6))
    p.add_argument("--seconds",type=int,default=150)
    p.add_argument("--method",choices=("ipm","simplex"),default="ipm")
    p.add_argument("--crossover",action="store_true")
    p.add_argument("--presolve",choices=("on","off"),default="on")
    args=p.parse_args()
    folder=(ROOT/args.model).resolve()
    assert folder.is_relative_to(ROOT/"results") and args.name.isalnum() and 1<=args.seconds<=780
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,projected_lp_solver as solver
    out=folder/args.name
    def bind():
        original=gate.file_digest(folder/"model.json")
        a=gate.check_registered_input(original,folder/"registration/result.json")
        b=gate.verify_native(folder/"ready/input.dat-s",folder/"ready/solver_ready.json")
        assert b["frozen_input_sha256"]==original
        obj=gate.file_digest(folder/"objective.json")
        assert obj==json.loads((folder/"result.json").read_bytes())["objective_sha256"]
        return dict(registration=a,preflight=b,original=original,objective=obj,source_bindings={
             str((ROOT/k).relative_to(ROOT)):gate.file_digest(ROOT/k)
             for k in (Path(__file__).resolve(),solver.__file__,conic.__file__,gate.__file__,
                        "scripts/solve_compact_angular_lp.py")})
    import highspy._core
    assert Q(0)<=args.reward<=1
    origin=bind()
    solver_binary=gate.file_digest(Path(highspy._core.__file__))
    P=conic.read_model(folder/"model.json")
    assert P["metadata"]["regime"]=="angle" and P["metadata"]["objective_coordinate"]=="slack"
    obj={k:Q(v) for k,v in json.loads((folder/"objective.json").read_bytes()).items()}
    assert obj=={"slack":Q(1)}
    spec=solver._spec(P,obj)
    out.mkdir()
    conic.write_json(out/"source.json",origin)
    positive,norm,order=prepare(spec)
    options=dict(threads=1,parallel="off",solver=args.method,log_to_console=False,
         run_crossover=("on" if args.crossover else "off"),presolve=args.presolve,
         primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,
         ipm_optimality_tolerance=1e-10,time_limit=float(args.seconds),small_matrix_value=1e-12)
    r,mu=propose(out,spec,order,args.reward,options)
    print({k:v for k,v in r.items() if k!="values"},flush=True)
    conic.write_json(out/"proposal.json",dict(diagnostic=r,row_dual=mu,backend_sha256=solver_binary,
                explicit_units=[positive[i] for i in range(len(positive))]))
    check=None
    proof,tries=repair(P,obj,spec,solver,positive,norm,mu) if mu is not None else (None,[])
    if proof is not None:
        conic.write_json(out/"exact.json",proof)
        check=solver.verify_solution(P,obj,json.loads((out/"exact.json").read_bytes()))
        assert check["exact_dual_verified"] and check["exact_primal_verified"]
    assert bind()==origin and gate.file_digest(Path(highspy._core.__file__))==solver_binary
    status=proof["status"] if proof is not None else "NUMERICAL_PROPOSAL_ONLY"
    print(status,check,tries,flush=True)
    conic.write_json(out/"result.json",dict(status=status,exact=check,failed_roundings=tries,
        evidence={f:gate.file_digest(out/f) for f in (["source.json","proposal.json"]+(["exact.json"] if proof else []))},
        source_sha256=origin["original"],objective_sha256=origin["objective"],accepted_bounds_changed=False))


if __name__=="__main__":
    main()
