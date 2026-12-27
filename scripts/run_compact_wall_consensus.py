"""Freeze the conditional comparisons with the current controls and exact parent retention."""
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


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with --parent-lock")
    parser=ArgumentParser()
    parser.add_argument("--source",required=True)
    parser.add_argument("--dimension",required=True,type=int,choices=[9,10])
    parser.add_argument("--name",required=True)
    parser.add_argument("--role",choices=["lp","sdp"],default="lp")
    parser.add_argument("--local",action="store_true")
    parser.add_argument("--mode",type=int,choices=[0,1,2,3,4],default=None)
    parser.add_argument("--parent",required=True)
    args=parser.parse_args()
    assert re.fullmatch(r"[a-z][a-z0-9]+",args.name)
    assert re.fullmatch(r"[a-z][a-z0-9]+",args.source)
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_wall_consensus as model,compact_wall_flow as flow,conic,solver_gate as gate
    from research.global_formulation import compact_wall_model as baseline
    from research.global_formulation.compact_distance_coupling import verify_lower
    from run_compact_distance_model import register
    import check_compact_wall_example as fixture
    from check_compact_wall_scope import domains
    import prepare_compact_wall_consensus as prepare
    from run_compact_wall_transport import controls

    n=args.dimension
    psd=args.role=="sdp"
    base=ROOT/"results"/"compact_distance_20261223"/f"n{n}"
    assert re.fullmatch(r"[a-z][a-z0-9]+",args.parent)
    parent=base/(args.parent+args.role)
    folder=base/(args.name+args.role)
    assert args.local or not folder.exists()
    ledger=ROOT/"results"/f"compact_{args.source}_20261223.json"
    path=ROOT/"results"/f"compact_{args.source}_input_20261223"/"result.json"
    run=read(ledger)
    data=read(path)
    assert data["input_sha256"]==prepare.bindings()
    assert run["status"]=="PASS_BOUNDED_RESEARCH_CHECK"
    assert run["checker_sha256"]==data["input_sha256"][key(prepare.__file__)]
    assert data["dimensions"]==[9,10] and data["status"]=="FULL_CONDITIONAL_TABLES"
    assert set(data["frames"])=={k for d in data["dimensions"] for k in domains(d,10000)}
    parent_lifts=parent/"local_lifts.json"
    old=ROOT/"results/compact_flow1_input_20261223/result.json"
    assert read(parent_lifts)["source_bindings"][key(old)]==gate.file_digest(old)
    first=read(old)
    records={k:(first["frames"][k],data["frames"][k]) for k in domains(n,10000)}
    assert len(records)==(31 if n==9 else 30)
    sources=[key(__file__),key(model.__file__),key(ledger),key(path),key(base/"scope.json"),
             key(parent/"model.json"),key(parent_lifts),key(old),key(model.previous.__file__),
             key(model.pairs.__file__),model.pairs.DESCRIPTION,
             "research/global_formulation/compact_walls/simple_pair.md",
             "research/global_formulation/compact_endpoint_reach.py",
             "research/global_formulation/compact_endpoint_reach.md",
             "scripts/check_compact_endpoint_reach.py",
             "research/global_formulation/data.py",
             key(model.edge.__file__),model.edge.DESCRIPTION,"scripts/run_compact_wall_transport.py",
             model.previous.DESCRIPTION,
             "research/global_formulation/compact_polygon_heights.md",
             "research/global_formulation/compact_polygon_heights.py",
             "research/global_formulation/compact_conditional_moments.py",
             "research/global_formulation/compact_edge_intervals.md",
             "research/global_formulation/compact_contact_budget.md",
             "research/global_formulation/compact_contact_spectrum.md",
             "research/global_formulation/compact_transverse.py",
             "research/global_formulation/compact_wall_prices.md",
             key(flow.__file__),flow.DESCRIPTION,
             "research/global_formulation/compact_edge_squares.py",
             "research/global_formulation/compact_edge_squares.md",
             "scripts/check_compact_flow_covariance_witness.py",
             key(baseline.__file__),"research/global_formulation/compact_distance_coupling.py",
             "research/global_formulation/compact_distances.py",
             "research/global_formulation/compact_projection.md",
             "research/global_formulation/compact_small_side.md",
             "research/global_formulation/compact_marked_wall.md",
             "research/global_formulation/compact_walls/coverage.md",
             *data["input_sha256"]]
    samples=[*data["controls"].values(),*(r[1] for r in records.values())]
    sources.extend(a["path"] for a in [*samples,*first["controls"].values(),*(r[0] for r in records.values())])
    sources.extend(a["observations"]["path"] for a in samples)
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
    tests=dict(incidence=controls(model.previous,conic,fixture,data["controls"],first["controls"],psd))
    tests["wall_pairs"]=model.pairs.controls(fixture)
    if args.mode is not None:
        from research.global_formulation import compact_endpoint_reach as reach
        tests["all_tied_sets"]=reach.controls(fixture)
        tests["packets"]=[model.edge.controls(rec,int(j),fixture,psd,args.mode)
                          for j,rec in data["controls"].items()]
        print("Packet lift tests",tests["packets"],flush=True)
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
    result,point,stats=model.build(P,n,psd,records,original,args.mode)
    print("Compiled",n,args.role,len(result["variables"]),len(result["equations"]),
          len(result["blocks"]),stats.get("packets"),"edge measures",stats["changed_rows"],
          "strengthened comparisons",flush=True)
    del P
    gc.collect()
    lower=prior
    verify_lower(result,n,lower)
    assert conic.value(obj,point)==0
    check=conic.check_point(result,point)
    if args.local and args.parent=="poly1":
        prefix="prcv" if psd else "prpy"
        target=read(ROOT/"results"/f"compact_{prefix}poly1{args.role}n{n}x1_data_20261223.json")
        assert target["model"]==gate.file_digest(parent/"model.json")
        seed={k:Q(v) for k,v in target["point"].items()}
        assert conic.value(obj,seed)==1-bound
        uncovered=[]
        for c in result["blocks"][stats["before"][0]:]:
            try:
                a=[[conic.value(row,seed) for row in line] for line in c["entries"]]
            except KeyError:
                continue
            try:
                conic.psd_pivots(a)
            except ValueError:
                uncovered.append(c["name"])
        print("Original variable violations",len(uncovered),uncovered[:10],flush=True)
        print("Transfers",stats.get("endpoint_reach"),flush=True)
    if args.local:
        assert bind()==before
        return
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
    conic.write_json(receipt,dict(status="WALL_CONSENSUS_CONTROLS_PASSED",
                                 source_bindings=before,positive_controls=tests,
                                 all_profiles=stats,parent_bound=bound,initial_floor=b,
                                 zero_gap_reference=point_hash,geometric_review="pending"))
    conic.write_json(folder/"family.json",dict(
          family_id=f"compact_{n}_{args.name}_{args.role}",
          parameter_domain=f"All compact Coxeter chambers in dimension {n}, any finite labels or disjoint distances.",
          uniform_lift_argument=model.DESCRIPTION,source_references=sources,
          moment_registry="One marked vertex. Each closing wall projects onto the same moment matrix and the same edge measurements. All 26 old corner features remain free.",
          implementation_modules=sources,local_lift_receipt=key(receipt),
          rank_conditions_treatment="Every permitted rank split at fixed dimension. Only necessary moment inequalities are imposed.",
          independence_status="The local receipt records the two measured maxima in dimension eight. These comparisons alone do not give a dimension exclusion."))
    register(parent/"model.json",folder/"model.json",folder)
    assert before==bind()
    P=conic.read_model(folder/"model.json")
    verify_lower(P,n,read(folder/"lower.json"))
    assert conic.check_point(P,{k:Q(v) for k,v in read(folder/"reference.json").items()})["candidate_sha256"]==point_hash
    conic.write_json(folder/"result.json",dict(
        status="WALL_CONSENSUS_MODEL_REGISTERED",dimension=n,role=args.role,
        checked_floor_before_solve=b,reference_gap=0,accepted_bounds_changed=False,
        optimization_performed=False,geometric_review="pending"))
    print("Frozen",key(folder),flush=True)


if __name__=="__main__":
    main()
