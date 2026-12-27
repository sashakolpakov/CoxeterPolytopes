"""Freeze the common wall marginals, test both H8 lifts and register all original rows."""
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


def controls(model, conic, fixture, data, psd):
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
        a=model.frame(p,"H8",saved,psd,(h,t))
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
    from research.global_formulation import compact_wall_flow as model,conic,solver_gate as gate
    from research.global_formulation import compact_wall_model as baseline
    from research.global_formulation.compact_distance_coupling import verify_lower
    from run_compact_distance_model import register
    import check_compact_wall_example as fixture
    from check_compact_wall_scope import domains
    import prepare_compact_wall_flow as prepare

    n=args.dimension
    psd=args.role=="sdp"
    base=ROOT/"results"/"compact_distance_20261223"/f"n{n}"
    parent=base/(("retained" if n==9 else "wall95")+args.role)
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
    records={k:data["frames"][k] for k in domains(n,10000)}
    assert len(records)==(31 if n==9 else 30)
    sources=[key(__file__),key(model.__file__),key(ledger),key(path),key(base/"scope.json"),
             key(baseline.__file__),"research/global_formulation/compact_distance_coupling.py",
             "research/global_formulation/compact_distances.py",
             "research/global_formulation/compact_projection.md",
             "research/global_formulation/compact_small_side.md",
             "research/global_formulation/compact_marked_wall.md",
             "research/global_formulation/compact_walls/coverage.md",
             *data["input_sha256"]]
    sources.extend(a["path"] for a in [*records.values(),*data["controls"].values()])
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
    tests=controls(model,conic,fixture,data["controls"],psd)
    if args.local:
        assert bind()==before
        return
    P=conic.read_model(parent/"model.json")
    prior=read(parent/"lower.json")
    verify_lower(P,n,prior)
    bound=Q(prior["bound"])
    b=Q((9917 if n==9 else 9979)*(1<<36)//10000,1<<36)
    assert bound>=Q(9,10) and bound<b<1-(n/((n+1)/(1-bound)-1))**2
    original={k:Q(v) for k,v in read(parent/"reference.json").items()}
    conic.check_point(P,original)
    obj={k:Q(v) for k,v in read(parent/"objective.json").items()}
    assert 1-conic.value(obj,original)==bound
    result,stats=model.build(P,n,psd,records)
    print("Compiled",n,args.role,len(result["variables"]),len(result["equations"]),
          len(result["blocks"]),stats["classes"],"classes",stats["support"],"support cuts",flush=True)
    del P
    gc.collect()
    lower=dict(bound=b,equality_multipliers={"flow_exact_deficit":1},
               cone_terms=[("flow_unit",1-b,None)]+[
                   ("flow_"+name.replace(":","_")+"_radius",1,None) for name in sorted(records)])
    verify_lower(result,n,lower)
    # This reference is on the boundary with zero gap. The actual lift
    # uses positive frame mass and a strictly positive gap.
    point=dict.fromkeys(result["variables"],Q(0))
    point.update(baseline.raise_energy(original,n,bound,Q(1)))
    assert conic.value(obj,point)==0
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
    conic.write_json(receipt,dict(status="WALL_MARGINAL_CONTROLS_PASSED",
                                 source_bindings=before,positive_controls=tests,
                                 all_profiles=stats,parent_bound=bound,initial_floor=b,
                                 zero_gap_reference=point_hash,geometric_review="pending"))
    conic.write_json(folder/"family.json",dict(
          family_id=f"compact_{n}_{args.name}_{args.role}",
          parameter_domain=f"All compact Coxeter chambers in dimension {n}, any finite labels or disjoint distances.",
          uniform_lift_argument=model.DESCRIPTION,source_references=sources,
          moment_registry="One marked vertex. Every opposite-wall partition sums to the same centre and has the same second moments. All 26 old corner features remain free.",
          implementation_modules=sources,local_lift_receipt=key(receipt),
          rank_conditions_treatment="Every permitted rank split at fixed dimension. Only necessary moment inequalities are imposed.",
          independence_status="The inherited minimum for an arbitrary centre is separated after choosing a centre near a diameter. Additional gain has to be tested separately."))
    register(parent/"model.json",folder/"model.json",folder)
    assert before==bind()
    P=conic.read_model(folder/"model.json")
    verify_lower(P,n,read(folder/"lower.json"))
    assert conic.check_point(P,{k:Q(v) for k,v in read(folder/"reference.json").items()})["candidate_sha256"]==point_hash
    conic.write_json(folder/"result.json",dict(
        status="FULL_MARGINAL_MODEL_REGISTERED",dimension=n,role=args.role,
        checked_floor_before_solve=b,reference_gap=0,accepted_bounds_changed=False,
        optimization_performed=False,geometric_review="pending"))
    print("Frozen",key(folder),flush=True)


if __name__=="__main__":
    main()
