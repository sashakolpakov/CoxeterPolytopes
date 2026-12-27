"""Register the pure first pair and exceptional tip comparisons."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_axis_residual_budget import NINE
from register_compact_edge_dominance import ROOT,inherited_lock,read,register,write_child
from register_compact_scalar_gram_projection import write_matching


BASE=NINE/"remainingOpenings1sdp"
CHILD=NINE/"pureOpenings1sdp"
NOTE=ROOT/"research/global_formulation/compact_nine_pure_openings.md"
STATUS="REGISTERED_FIXED_NINE_PURE_OPENINGS"


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import compact_residual_projection as old,compact_nine_remaining as prior,compact_nine_pure_openings as family,conic,solver_gate as gate
    import check_compact_wall_example as fixture

    if (CHILD/"result.json").exists():
        record=read(CHILD/"result.json")
        assert record["status"]==STATUS
        assert record["model_sha256"]==gate.file_digest(CHILD/"model.json")
        gate.check_registered_input(record["model_sha256"],CHILD/"registration/result.json")
        print("Registration already verified",record["model_sha256"],flush=True)
        return
    sha=gate.file_digest(BASE/"model.json")
    assert sha==read(BASE/"result.json")["model_sha256"]
    pins=dict(gate.check_registered_input(sha,BASE/"registration/result.json")["bound_artifacts"])
    def bind(p,expected=None):
        p=p.resolve()
        key=str(p.relative_to(ROOT))
        actual=gate.file_digest(p)
        assert (expected is None or actual==expected) and pins.get(key,actual)==actual,key
        pins[key]=actual

    for p in [Path(__file__),Path(family.__file__),Path(fixture.__file__),NOTE,
              ROOT/"data/known_examples/bugaenko_compact_h8.json",
              ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
              ROOT/"scripts/register_compact_scalar_gram_projection.py",
              ROOT/"scripts/register_compact_short_edge_matching.py",
              ROOT/"scripts/register_compact_edge_dominance.py",
              ROOT/"scripts/check_compact_axis_residual_budget.py"]:
        bind(p)
    for name in ("model.json","registration/result.json","result.json","local_lifts.json","reference.json","objective.json"):
        bind(BASE/name)
    audit_path=ROOT/"results/compact_nine_prism_results_20261227.json"
    audit=read(audit_path)
    watch=ROOT/"results/compact9_rp_prismaudit1_20261227.json"
    log=read(watch)
    assert log["status"]=="PASS_BOUNDED_RESEARCH_CHECK"
    assert log["command"][2]==str(audit_path.relative_to(ROOT))
    bind(watch)
    bind(audit_path)
    bind(ROOT/log["command"][0],log["checker_sha256"])
    cover=audit["order_four"]
    assert audit["status"]=="AUDITED_PRISM_REGIONS" and cover["full_cover_by_this_tree"]
    assert not cover["unresolved"] and len(cover["selected"])==12
    assert all(cover["selected"].values()) and all(v in audit["completed_ambient"] for v in cover["selected"].values())
    for name,digest in audit["source_sha256"].items():
        bind(ROOT/name,digest)
    diagnostic=ROOT/"results/compact_nine_order_four_mass_20261227.json"
    bind(diagnostic)
    point=read(diagnostic)
    assert point["status"]=="SAVED_POINT_DIAGNOSTIC_ONLY"
    for name,digest in point["source_sha256"].items():
        bind(ROOT/name,digest)
    prices=point["exact"]
    assert Q(prices["finite_shared"])>0
    for stem in ("compact_nine_prism_results","compact_nine_remaining","compact_e8_first_masks",
                 "compact_e8_tip_residual_ratio","compact_e8_long_tip_transverse_budget","compact_d9_pure_slices",
                 "compact_d9_tilted_second_support","compact_distances","compact_walls/joint_returns"):
        bind(ROOT/"research/global_formulation"/(stem+".md"))
    for module in (old,old.budget,old.traces,old.flow,old.data,conic,prior,family.half):
        bind(Path(module.__file__))
    parent=conic.read_model(BASE/"model.json")
    contract=gate.scientific_contract(parent)
    assert contract["threshold"]==contract["upper_dimension"]==9
    assert contract["intrinsic_feature_coordinates"]==26
    variables=set(parent["variables"])
    prior_eq,prior_blocks,prior_controls=prior.build(variables)
    assert list(prior_eq.values())==parent["equations"][-4:]
    assert prior_blocks==parent["blocks"][-4:]
    old_eq,old_blocks,old_controls=old.build(variables,fixture)
    assert list(old_eq.values())==parent["equations"][-8:-4]
    assert old_blocks==parent["blocks"][-27:-4] and old_controls["projected_columns_tested"]==82
    eq,blocks,controls=family.build(variables)
    controls["parent_regressions"]=prior_controls
    controls["projections"]=old_controls
    rows={b["name"]:b["entries"][0][0] for b in blocks if len(b["entries"])==1}
    assert len(rows)==28 and len(blocks)==29 and len(eq)==9
    assert {b["name"] for b in blocks}.isdisjoint(b["name"] for b in parent["blocks"])
    assert set(eq).isdisjoint(parent["metadata"]["equality_labels"])
    metadata=dict(parent["metadata"],actual_polytope_lift=str(NOTE.relative_to(ROOT)),
                  equality_labels=parent["metadata"]["equality_labels"]+list(eq),
                  uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    skeleton=dict(parent,equations=parent["equations"]+list(eq.values()))
    CHILD.mkdir(exist_ok=True)
    if not (CHILD/"model.json").exists():
        write_child(skeleton,blocks,metadata,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(skeleton,metadata=metadata,blocks=parent["blocks"]+blocks)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    assert len(child["equations"])==12392 and len(child["blocks"])==133068
    dims=dict(variables=len(variables),equations=len(child["equations"]),cones=len(child["blocks"]),
              added_variables=0,added_equations=len(eq),added_cones=len(blocks))
    del child,parent,skeleton
    gc.collect()
    for name in ("reference.json","objective.json"):
        if not (CHILD/name).exists():
            os.link(BASE/name,CHILD/name)
        assert gate.file_digest(BASE/name)==gate.file_digest(CHILD/name)
    assert read(CHILD/"objective.json")=={}
    ref={key:Q(x) for key,x in read(CHILD/"reference.json").items()}
    ref_prices={key:conic.value(row,ref) for key,row in rows.items()}
    local=CHILD/"local_lifts.json"
    write_matching(local,dict(status="PURE_OPENING_LOCAL_LIFT_CHECKS_PASSED",source_bindings=pins,
        parent_sha256=sha,controls=controls,reference_slacks_for_scaling_only=ref_prices,registered_equations=eq,registered_blocks=blocks,
        exact_parent_prices=prices,accepted_bounds_changed=False,**dims),conic)
    write_matching(CHILD/"family.json",dict(family_id="fixed_nine_pure_openings",
        parameter_domain="All selected diameter pairs at every D9 and E8+A1 edge in the fixed-nine parent domain.",
        uniform_lift_argument=str(NOTE.relative_to(ROOT)),source_references=sorted(pins),implementation_modules=sorted(pins),
        local_lift_receipt=str(local.relative_to(ROOT)),
        moment_registry="Existing transverse, residual, occupation, energy and finite-radius coordinates.",
        rank_conditions_treatment="All retained spherical replacements and both physical endpoint diagrams use their original Gram ranks.",
        independence_status="The post-solve diagnostic rejects the saved parent point on the classical frame. No independence claim."),conic)
    if not (CHILD/"registration/result.json").exists():
        with open(os.devnull,"w") as sink,redirect_stdout(sink):
            register(BASE/"model.json",CHILD/"model.json",CHILD)
    digest=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest,CHILD/"registration/result.json")
    record=read(CHILD/"registration/result.json")
    assert record["parent_input_sha256"]==sha and record["all_parent_constraints_retained"]
    conic.write_json(CHILD/"result.json",dict(status=STATUS,model_sha256=digest,parent_sha256=sha,
        exact_parent_prices=prices,accepted_bounds_changed=False,**dims))
    print(STATUS,dims,flush=True)


if __name__=="__main__":
    main()
