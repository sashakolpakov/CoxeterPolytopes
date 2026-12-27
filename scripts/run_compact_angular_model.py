"""Freeze the all-vertex angular measure and retain every parent coordinate exactly."""
import json
from argparse import ArgumentParser
from pathlib import Path
import os,re,sys
from fractions import Fraction as Q

ROOT=Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared watchdog with --parent-lock")
    parser=ArgumentParser()
    parser.add_argument("--controls",type=Path,required=True)
    parser.add_argument("--validate",action="store_true")
    parser.add_argument("--dimension",type=int,choices=(9,10,11,12))
    parser.add_argument("--regime",choices=("all","simple"))
    parser.add_argument("--name")
    parser.add_argument("--matrix",action="store_true")
    args=parser.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_angular_model as arm,compact_angular_dual as dual
    from research.global_formulation import compact_all_vertices as av,compact_distances as base
    from research.global_formulation import data,conic,solver_gate as gate
    from run_compact_distance_model import register
    import check_compact_wall_example as fixture
    def key(f):
        return str((ROOT/f).resolve().relative_to(ROOT))
    path=(ROOT/args.controls).resolve()
    assert path.is_relative_to(ROOT/"results")
    files=[__file__,arm.__file__,arm.DESCRIPTION,dual.__file__,dual.DESCRIPTION,
           av.__file__,av.DESCRIPTION,"research/global_formulation/compact_alternating.md",
           "research/global_formulation/compact_endpoint_reach.md",
           "research/global_formulation/compact_endpoint_reach.py",
           "research/global_formulation/compact_wall_flow.py",
           "research/global_formulation/compact_projection.md",
           base.__file__,base.DESCRIPTION,data.__file__,data.LITERAL,fixture.__file__,
           "data/known_examples/bugaenko_compact_h8.json",
           "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
           "scripts/run_compact_distance_model.py",conic.__file__,gate.__file__,
           "results/compact_allv1_data_20261223.json","results/compact_qalt1_data_20261223.json"]
    def bind():
        return {key(f):gate.file_digest(ROOT/f) for f in files}
    before=bind()
    if args.validate:
        assert not path.exists()
        checks=arm.measured_control(fixture)
        checks["triangle_minima"]=arm.triangle_angles()
        print("Measured controls passed",checks,flush=True)
        assert bind()==before
        conic.write_json(path,dict(status="ANGULAR_LOCAL_LIFT_PASSED",source_bindings=before,checks=checks,
                                  accepted_bounds_changed=False,geometric_review="pending"))
        return
    assert re.fullmatch(r"[a-z][a-z0-9]+",args.name)
    checks=json.loads(path.read_bytes())
    assert checks["source_bindings"]==before and checks["status"]=="ANGULAR_LOCAL_LIFT_PASSED"
    assert checks["checks"]["incidences"]==1148
    files.append(path)
    n=args.dimension
    assert args.regime and n
    light=args.regime=="simple"
    assert n<=10 or light
    folder=ROOT/"results"/"compact_distance_20261223"/f"n{n}"
    folder.mkdir(parents=True,exist_ok=True)
    counts=folder/(args.name+"counts")
    if args.matrix:
        assert counts.exists()
        scope=json.loads((counts/"scope.json").read_bytes())
        assert scope["dimension"]==n and scope["simply_laced_meeting_pairs"]==light
    else:
        assert not counts.exists()
        counts.mkdir()
        T={(a,r) for a,start in (("A",1),("D",4)) for r in range(start,n+1)} | {("E",6),("E",7),("E",8)}
        if not light:
            T|={("B",r) for r in range(2,n+1)} | {("F",4),("H",3),("H",4),("I",2)}
        schema=arm.scope(n,light)
        assert set(schema)==set(range(1,n+1))
        for c,u in schema.items():
            assert set(u)=={p for p in T if p[1]<=n-c+1 and (c>=2 or p[1]==n)}
        assert min(data.feature_minimum_ranks().values())>n
        conic.write_json(counts/"scope.json",dict(status="FIXED_COMPACT_ANGULAR_SCHEMA_VALIDATED",
            dimension=n,simply_laced_meeting_pairs=light,all_component_schemas=schema,
            unbounded_dihedral_tail=not light,full_rank_enforced=True,affine_mass_zero=True,
            independent_of_marked_vertex_scope=True,geometric_review="pending",
            old_dimension_or_marked_vertex_retention_claimed=False))
    files.append(counts/"scope.json")
    before=bind()
    for mode in ((2,) if args.matrix else (0,1)):
        name=("counts","lp","sdp")[mode]
        out=folder/(args.name+name)
        if mode:
            out.mkdir()
        target=out/"model.json"
        P,obj=arm.build(n,light,mode)
        contract=gate.scientific_contract(P)
        assert contract["threshold"]==contract["upper_dimension"]==n
        assert obj=={"slack":Q(1)}
        assert len(P["metadata"]["equality_labels"])==len(P["equations"])
        point=dict.fromkeys(P["variables"],Q(0))
        witness=conic.check_point(P,point)
        assert conic.value(obj,point)==0
        print(name,n,args.regime,len(P["variables"]),len(P["equations"]),len(P["blocks"]),flush=True)
        for file,v in (("model",P),("objective",obj),("reference",point)):
            conic.write_json(out/(file+".json"),v)
        parent=None
        if mode:
            parent=folder/(args.name+("counts" if mode==1 else "lp"))
            if mode==2:
                gate.check_registered_input(gate.file_digest(parent/"model.json"),parent/"registration/result.json")
        assert bind()==before
        status=out/"local_lifts.json"
        conic.write_json(status,dict(status="ANGULAR_CURRENT_CONTROLS_PASSED",
            source_bindings=before,controls_sha256=gate.file_digest(path),checks=checks["checks"],
            source_model_sha256=gate.file_digest(target),zero_reference=witness["candidate_sha256"],
            geometric_review="pending",scientific_contract=contract))
        if parent:
            conic.write_json(out/"family.json",dict(family_id=f"angular_{args.name}_{n}_{name}",
                parameter_domain=f"Every compact chamber of dimension {n} with "+(
                  "only labels two and three at meeting walls." if light else "arbitrary finite labels and disjoint distances."),
                uniform_lift_argument=arm.DESCRIPTION,source_references=list(before),
                implementation_modules=list(before),moment_registry="Vertex mass and height moments, conditional component exposures, common projected polygon masses and 26 free potentials.",
                local_lift_receipt=key(status),rank_conditions_treatment="All component counts and ranks subject to total dimension. Occurrence matrices replace rank-one products.",
                independence_status="Local checks on regular right-angled data and the known compact chamber in dimension eight. Geometric review pending."))
            register(parent/"model.json",target,out)
        loaded=conic.read_model(target)
        assert conic.canonical(loaded)==conic.canonical(P)
        assert bind()==before
        conic.write_json(out/"result.json",dict(status="ANGULAR_REGISTERED" if parent else "ANGULAR_COUNT_BASELINE",
            model_sha256=gate.file_digest(target),objective_sha256=gate.file_digest(out/"objective.json"),
            variables=len(point),equations=len(P["equations"]),cones=len(P["blocks"]),
            optimization_performed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
