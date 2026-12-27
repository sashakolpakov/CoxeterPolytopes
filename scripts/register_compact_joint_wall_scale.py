"""Register all ten wall-scale inequalities on the joint-moment model."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_axis_residual_budget import NINE
from register_compact_edge_dominance import ROOT,inherited_lock,read,register,write_child
from register_compact_scalar_gram_projection import write_matching


BASE=NINE/"contactJung1sdp"
CHILD=NINE/"jointWallScale1sdp"
NOTE=ROOT/"research/global_formulation/compact_joint_wall_scale_model.md"
STATUS="REGISTERED_FIXED_NINE_JOINT_WALL_SCALE"


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import compact_wall_scale_rows as family,conic,solver_gate as gate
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
    evidence=ROOT/"results/compact9_wall_scale_checkpoints_20261226.json"
    bind(evidence)
    bind(ROOT/"research/global_formulation/compact_wall_scale_difference.md")
    check=read(evidence)
    assert check["status"]=="EXACT_WALL_SCALE_CHECKPOINT_PRICES"
    for name,digest in check["source_sha256"].items():
        bind(ROOT/name,digest)
    hull=read(ROOT/"results/compact9_wall_scale_difference_20261226.json")
    assert hull["status"]=="EXACT_WALL_SCALE_INTERPOLATION_SEPARATION"
    parent=conic.read_model(BASE/"model.json")
    contract=gate.scientific_contract(parent)
    assert contract["threshold"]==contract["upper_dimension"]==9
    assert contract["intrinsic_feature_coordinates"]==26
    variables=set(parent["variables"])
    rows=family.rows(parent["variables"])
    assert len(rows)==10 and all(set(x)<=variables for x in rows.values())
    assert conic.plain(rows)=={k:v for k,v in hull["rows"].items() if k!="S"}
    controls=family.controls(fixture)
    prices={}
    for tag,saved in check["checkpoints"].items():
        pt={key:Q(x) for key,x in saved["original_coordinates_used"].items()}
        observed={key:conic.value(row,pt) for key,row in rows.items()}
        assert conic.plain(observed)=={k:v for k,v in saved["slacks"].items() if k!="S"}
        assert all(observed[f"E8_{i}"] < 0 for i in range(8))
        prices[tag]=dict(sha256=saved["candidate_sha256"],slacks=observed)
    assert len(prices)==3
    blocks=[dict(name="wall_scale_difference_"+key,entries=[[row]]) for key,row in sorted(rows.items())]
    assert {b["name"] for b in blocks}.isdisjoint(b["name"] for b in parent["blocks"])
    metadata=dict(parent["metadata"],actual_polytope_lift=str(NOTE.relative_to(ROOT)),
                  uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    CHILD.mkdir(exist_ok=True)
    if not (CHILD/"model.json").exists():
        write_child(parent,blocks,metadata,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(parent,metadata=metadata,blocks=parent["blocks"]+blocks)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    assert len(child["equations"])==17249 and len(child["blocks"])==237303
    dims=dict(variables=len(variables),equations=len(child["equations"]),cones=len(child["blocks"]),
              added_variables=0,added_equations=0,added_cones=len(blocks))
    del child,parent
    gc.collect()
    for name in ("reference.json","objective.json"):
        if not (CHILD/name).exists():
            os.link(BASE/name,CHILD/name)
        assert gate.file_digest(BASE/name)==gate.file_digest(CHILD/name)
    assert read(CHILD/"objective.json")=={}
    ref={key:Q(x) for key,x in read(CHILD/"reference.json").items()}
    ref_prices={key:conic.value(row,ref) for key,row in rows.items()}
    local=CHILD/"local_lifts.json"
    write_matching(local,dict(status="JOINT_WALL_SCALE_LOCAL_LIFT_CHECKS_PASSED",source_bindings=pins,
        parent_sha256=sha,controls=controls,reference_slacks_for_scaling_only=ref_prices,registered_rows=rows,
        exact_parent_candidate_prices=prices,accepted_bounds_changed=False,**dims),conic)
    write_matching(CHILD/"family.json",dict(family_id="fixed_nine_joint_wall_scale_difference",
        parameter_domain="All selected diameter pairs including all eight E8 axes and the second D9 edge in the fixed-nine parent domain.",
        uniform_lift_argument=str(NOTE.relative_to(ROOT)),source_references=sorted(pins),implementation_modules=sorted(pins),
        local_lift_receipt=str(local.relative_to(ROOT)),
        moment_registry="Existing transverse, residual, occupation, energy and finite-radius coordinates.",
        rank_conditions_treatment="All retained spherical replacements and both physical endpoint diagrams use their original Gram ranks.",
        independence_status="All three rejected recovery candidates violate the E8 rows. Independence on feasible parent points is unknown."),conic)
    if not (CHILD/"registration/result.json").exists():
        with open(os.devnull,"w") as sink,redirect_stdout(sink):
            register(BASE/"model.json",CHILD/"model.json",CHILD)
    digest=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest,CHILD/"registration/result.json")
    record=read(CHILD/"registration/result.json")
    assert record["parent_input_sha256"]==sha and record["all_parent_constraints_retained"]
    conic.write_json(CHILD/"result.json",dict(status=STATUS,model_sha256=digest,parent_sha256=sha,
        exact_parent_candidate_prices=prices,accepted_bounds_changed=False,**dims))
    print(STATUS,dims,flush=True)


if __name__=="__main__":
    main()
