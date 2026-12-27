"""Freeze nine axis comparisons and both mixed endpoint bounds in fixed dimension nine."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_axis_residual_budget import NINE, verified_point
from register_compact_edge_dominance import ROOT,inherited_lock,read,register,write_child
from register_compact_scalar_gram_projection import write_matching


BASE=NINE/"axisBudget1sdp"
CHILD=NINE/"circuitPair1sdp"
NOTE=ROOT/"research/global_formulation/compact_circuit_pair_rows.md"
STATUS="REGISTERED_FIXED_NINE_CIRCUIT_PAIR"


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import compact_circuit_pair_rows as family,conic,solver_gate as gate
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
    def receipt(tag,expected):
        p=ROOT/"results"/f"compact_{tag}_20261226.json"
        bind(p)
        rec=read(p)
        assert rec["status"]==expected
        for name,digest in rec["source_sha256"].items():
            bind(ROOT/name,digest)
        return rec
    tip=receipt("tip_circuits5","EXACT_TIP_CIRCUIT_CHECKS")["pricing"]
    pair=receipt("pair_deficit2","EXACT_E8_PAIR_DEFICIT_CHECKS")
    mixed=receipt("mixed_overlap2","EXACT_MIXED_DIAMETER_CHECK")
    assert len(mixed["energy_lower_bounds"])==49
    parent=conic.read_model(BASE/"model.json")
    contract=gate.scientific_contract(parent)
    assert contract["threshold"]==contract["upper_dimension"]==9
    assert contract["intrinsic_feature_coordinates"]==26
    variables=set(parent["variables"])
    rows=family.rows(parent["variables"])
    assert len(rows)==11 and all(set(x)-{""}<=variables for x in rows.values())
    assert conic.plain({key:rows[key] for key in tip["rows"]})==tip["rows"]
    assert len(tip["rows"])==9
    k=Q(2,375)
    eta=Q(10000,1212201)
    assert Q(pair["pure_bound"])==k and Q(pair["price_on_D9_mass"])==2*(eta-k)
    assert rows["deficit"]=={"":k-1,"N_D9":eta-k,**{key:Q(1) for key in variables if key.startswith("E_")}}
    assert rows["radius"]=={"":-1/k,"N_D9":1/k-1/eta,"strict_cosh_squared_radius":Q(1)}
    controls=family.controls(fixture)
    prices={}
    for tag in ("pureE8Cap1","pureE8Fit1"):
        pt,cert,paths=verified_point(BASE/tag,gate)
        for path in paths:
            bind(path)
        assert pt["N_D9"]==0 and pt["N_E8"]==1 and set(pt)==variables
        saved=tip["prices"][tag]
        assert saved["point_sha256"]==pair["prices"][tag]["point_sha256"]==cert["original_point_sha256"]
        observed={key:conic.value(row,pt) for key,row in rows.items()}
        assert conic.plain(observed)==dict(saved["slacks"],**pair["prices"][tag]["slacks"])
        assert max(observed[key] for key in ("deficit","radius","long"))<0
        prices[tag]=dict(sha256=cert["original_point_sha256"],slacks=observed)
    blocks=[dict(name="circuit_pair_"+key,entries=[[row]]) for key,row in sorted(rows.items())]
    assert {b["name"] for b in blocks}.isdisjoint(b["name"] for b in parent["blocks"])
    metadata=dict(parent["metadata"],actual_polytope_lift=str(NOTE.relative_to(ROOT)),
                  uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    CHILD.mkdir(exist_ok=True)
    if not (CHILD/"model.json").exists():
        write_child(parent,blocks,metadata,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(parent,metadata=metadata,blocks=parent["blocks"]+blocks)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    assert len(child["equations"])==12375 and len(child["blocks"])==133002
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
    write_matching(local,dict(status="CIRCUIT_PAIR_LOCAL_LIFT_CHECKS_PASSED",source_bindings=pins,
        parent_sha256=sha,controls=controls,reference_slacks_for_scaling_only=ref_prices,registered_rows=rows,
        exact_parent_prices=prices,accepted_bounds_changed=False,**dims),conic)
    write_matching(CHILD/"family.json",dict(family_id="fixed_nine_circuit_pair",
        parameter_domain="All selected diameter pairs and all eight E8 axes in the fixed-nine parent domain.",
        uniform_lift_argument=str(NOTE.relative_to(ROOT)),source_references=sorted(pins),implementation_modules=sorted(pins),
        local_lift_receipt=str(local.relative_to(ROOT)),
        moment_registry="Existing transverse, residual, occupation, energy and finite-radius coordinates.",
        rank_conditions_treatment="All retained spherical replacements and both physical endpoint diagrams use their original Gram ranks.",
        independence_status="Both parent witnesses violate both diameter tests and the long-tip comparison."),conic)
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
