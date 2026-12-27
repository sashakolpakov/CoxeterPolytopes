"""Add interval products and conditional square tests to the registered common wall LP."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import re
import sys

ROOT=Path(__file__).resolve().parents[1]


def key(p):
    return str(Path(p).resolve().relative_to(ROOT))


def read(p):
    return json.loads(p.read_bytes())


def controls(model, conic, fixture, data, prior, psd):
    """Use the actual edge tangents and one of the measured strict centres."""
    calibrated=fixture.radius(fixture.example())
    _,_,dot,_,_,vertices,rays,norms,actual=calibrated
    assert set(map(str,actual))==set(data)=={"32","33"}
    tests=[]
    scale=1<<36
    for index in actual:
        saved=data[str(index)]
        assert fixture.encode(calibrated,index)==saved["input"]
        h=[Q(2*i+1,2*scale) for i in map(int,saved["input"].split()[28:36])]
        t=[]
        vertex=set(vertices[index])
        for wall in vertices[index]:
            j,=[j for j,w in enumerate(vertices) if vertex-{wall}<set(w) and j!=index]
            product=dot(rays[index],rays[j])
            den=product*product
            u=1-norms[index]*norms[j]/den
            lo,hi=0,scale
            assert u.sign()>0 and (u-1).sign()<0
            while hi>lo+1:
                mid=(lo+hi)//2
                if (u*scale**2-mid**2).sign()>=0:
                    lo=mid
                else:
                    hi=mid
            t.append(Q(lo+hi,2*scale))
        p=model.Model(8)
        a=model.frame(p,"H8",(prior[str(index)],saved),psd,(h,t))
        P=p.export(1)
        check=conic.check_point(P,a["point"])
        tests.append(dict(vertex=index,objective=conic.value(a["e"],a["point"]),
                          rows=len(P["blocks"]),equalities=len(P["equations"]),
                          point_sha256=check["candidate_sha256"],**a["stats"]))
    print("Calibrated positive controls",tests,flush=True)
    return tests


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with --parent-lock")
    parser=ArgumentParser()
    parser.add_argument("--source",required=True)
    parser.add_argument("--dimension",required=True,type=int,choices=[9,10])
    parser.add_argument("--name",required=True)
    parser.add_argument("--role",choices=["lp","sdp"],default="lp")
    parser.add_argument("--local",action="store_true")
    args=parser.parse_args()
    assert re.fullmatch(r"[a-z][a-z0-9]+",args.name)
    assert re.fullmatch(r"[a-z][a-z0-9]+",args.source)
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_wall_transport as model,conic,solver_gate as gate
    from research.global_formulation import compact_wall_model as baseline
    from research.global_formulation.compact_distance_coupling import verify_lower
    from run_compact_distance_model import register
    import check_compact_wall_example as fixture
    from check_compact_wall_scope import domains
    import prepare_compact_wall_transport as prepare

    n=args.dimension
    psd=args.role=="sdp"
    base=ROOT/"results"/"compact_distance_20261223"/f"n{n}"
    parent=base/("flow1"+args.role)
    folder=base/(args.name+args.role)
    assert args.local or not folder.exists()
    ledger=ROOT/"results"/f"compact_{args.source}_20261223.json"
    path=ROOT/"results"/f"compact_{args.source}_input_20261223"/"result.json"
    run=read(ledger)
    data=read(path)
    assert data["input_sha256"]==prepare.bindings()
    assert run["status"]=="PASS_BOUNDED_RESEARCH_CHECK"
    assert run["checker_sha256"]==data["input_sha256"][key(prepare.__file__)]
    assert run["command"]==[key(prepare.__file__),"--slices",str(data["slices"]),
             "--passes",str(data["passes"]),"--output",key(path.parent)]+(
             [] if data["dimensions"]==[9,10] else ["--dimension",str(n)])
    assert data["status"]=="FULL_CONDITIONAL_TABLES" and n in data["dimensions"]
    assert set(data["frames"])=={k for d in data["dimensions"] for k in domains(d,10000)}
    parent_path=ROOT/"results"/"compact_flow1_input_20261223"/"result.json"
    old_data=read(parent_path)
    parent_lifts=parent/"local_lifts.json"
    assert read(parent_lifts)["source_bindings"][key(parent_path)]==gate.file_digest(parent_path)
    diagnostic=ROOT/"results"/f"compact_covflow1n{n}x1_data_20261223.json"
    diag_ledger=ROOT/"results"/f"compact_covflow1n{n}x1_20261223.json"
    diag_check=ROOT/"scripts"/"check_compact_wall_covariance.py"
    solution=base/"flow1lp"/"soplex"/"result.json"
    cuts=read(diagnostic)
    assert read(diag_ledger)["status"]=="PASS_BOUNDED_RESEARCH_CHECK"
    assert read(diag_ledger)["checker_sha256"]==gate.file_digest(diag_check)
    assert cuts["status"]=="EXACT_SQUARE_DIAGNOSTIC" and cuts["dimension"]==n
    assert cuts["model"]==gate.file_digest(base/"flow1lp"/"model.json")
    assert cuts["primal_and_dual"]==gate.file_digest(solution)
    assert cuts["source"]==gate.file_digest(parent_path)
    records={k:(old_data["frames"][k],data["frames"][k]) for k in domains(n,10000)}
    assert len(records)==(31 if n==9 else 30)
    sources=[key(__file__),key(model.__file__),key(ledger),key(path),key(base/"scope.json"),
             key(diagnostic),key(diag_ledger),key(diag_check),key(solution),key(parent_path),key(parent_lifts),
             key(model.flow.__file__),model.flow.DESCRIPTION,
             key(baseline.__file__),"research/global_formulation/compact_distance_coupling.py",
             "research/global_formulation/compact_distances.py",
             "research/global_formulation/compact_projection.md",
             "research/global_formulation/compact_small_side.md",
             "research/global_formulation/compact_marked_wall.md",
             "research/global_formulation/compact_walls/coverage.md",
             *data["input_sha256"]]
    sources.extend(a["path"] for r in records.values() for a in r)
    sources.extend(a["path"] for a in [*data["controls"].values(),*old_data["controls"].values()])
    sources.extend(key(parent/k) for k in ("model.json","registration/result.json","objective.json",
                                         "reference.json","lower.json"))
    if not args.local:
        sources.append(model.DESCRIPTION)
    if psd and not args.local:
        sources.append(key(base/(args.name+"lp")/"model.json"))
    def bind():
        return {p:gate.file_digest(ROOT/p) for p in sources}
    before=bind()
    gate.check_registered_input(before[key(parent/"model.json")],parent/"registration/result.json")
    tests=controls(model,conic,fixture,data["controls"],old_data["controls"],psd)
    if args.local:
        assert bind()==before
        return
    P=conic.read_model(parent/"model.json")
    prior=read(parent/"lower.json")
    verify_lower(P,n,prior)
    bound=Q(prior["bound"])
    b=Q((9917 if n==9 else 9979)*(1<<36)//10000,1<<36)
    assert bound==b
    original={k:Q(v) for k,v in read(parent/"reference.json").items()}
    conic.check_point(P,original)
    obj={k:Q(v) for k,v in read(parent/"objective.json").items()}
    assert conic.value(obj,original)==0
    result,stats=model.build(P,n,psd,records,cuts["frames"])
    print("Compiled",n,args.role,len(result["variables"]),len(result["equations"]),
          len(result["blocks"]),stats["retained"],"retained",stats["direct_separators"],"square tests",flush=True)
    del P
    gc.collect()
    lower=prior
    verify_lower(result,n,lower)
    point=original
    assert conic.value(obj,point)==0
    old_pt={k:Q(v) for k,v in read(solution)["primal"]["values"].items()}
    separating=[]
    for block in result["blocks"]:
        if "_conditional_cut_" not in block["name"]:
            continue
        value=conic.value(block["entries"][0][0],old_pt)
        assert value<0
        separating.append(dict(name=block["name"],value=value))
    assert len(separating)==stats["direct_separators"]>0
    check=conic.check_point(result,point)
    point_hash=check["candidate_sha256"]
    del check
    if psd:
        from research.global_formulation import strengthening
        lp=conic.read_model(base/(args.name+"lp")/"model.json")
        strengthening.compare_and_test(lp,result,None)
        del lp
    assert bind()==before
    folder.mkdir()
    for k,v in (("model",result),("reference",point),("lower",lower),("objective",obj)):
        conic.write_json(folder/(k+".json"),v)
    del result
    gc.collect()
    receipt=folder/"local_lifts.json"
    conic.write_json(receipt,dict(status="CONDITIONAL_WALL_CONTROLS_PASSED",
                                 source_bindings=before,positive_controls=tests,separating_tests=separating,
                                 all_profiles=stats,parent_bound=bound,initial_floor=b,
                                 zero_gap_reference=point_hash,geometric_review="pending"))
    conic.write_json(folder/"family.json",dict(
          family_id=f"compact_{n}_{args.name}_{args.role}",
          parameter_domain=f"All compact Coxeter chambers in dimension {n}, any finite labels or disjoint distances.",
          uniform_lift_argument=model.DESCRIPTION,source_references=sources,
          moment_registry="One marked vertex. Every edge partition tests all the same squares and products of the integrated heights. All 26 old corner features remain free.",
          implementation_modules=sources,local_lift_receipt=key(receipt),
          rank_conditions_treatment="Every permitted rank split at fixed dimension. Only necessary moment inequalities are imposed.",
          independence_status="Exact negative square tests at the parent LP optimum. Other optimal mixtures may survive."))
    register(parent/"model.json",folder/"model.json",folder)
    assert before==bind()
    P=conic.read_model(folder/"model.json")
    verify_lower(P,n,read(folder/"lower.json"))
    assert conic.check_point(P,{k:Q(v) for k,v in read(folder/"reference.json").items()})["candidate_sha256"]==point_hash
    conic.write_json(folder/"result.json",dict(
        status="CONDITIONAL_WALL_MODEL_REGISTERED",dimension=n,role=args.role,
        checked_floor_before_solve=b,reference_gap=0,accepted_bounds_changed=False,
        optimization_performed=False,geometric_review="pending"))
    print("Frozen",key(folder),flush=True)


if __name__=="__main__":
    main()
