"""Register the fixed-nine E8 tip budgets and the certified D9 tilted-opening comparison."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

import check_compact_two_type_opening_rows as prices
from register_compact_edge_dominance import ROOT,inherited_lock,read,register,write_child
from register_compact_scalar_gram_projection import write_matching


BASE=prices.BASE
CHILD=BASE.parent/"twoTypeOpening1sdp"
STATUS="REGISTERED_FIXED_NINE_TWO_TYPE_OPENING_CONSTRAINTS"


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic,solver_gate as gate
    if (CHILD/"result.json").exists():
        complete=read(CHILD/"result.json")
        assert complete["status"]==STATUS and complete["model_sha256"]==gate.file_digest(CHILD/"model.json")
        gate.check_registered_input(complete["model_sha256"],CHILD/"registration/result.json")
        print("Existing two-type opening registration verified",complete["model_sha256"],flush=True)
        return
    parent_sha=gate.file_digest(BASE/"model.json")
    pins=dict(gate.check_registered_input(parent_sha,BASE/"registration/result.json")["bound_artifacts"])
    priced=read(prices.OUT)
    assert priced["status"]==prices.STATUS and priced["parent_model_sha256"]==parent_sha
    def bind(path,sha=None):
        name=str(path.relative_to(ROOT))
        got=gate.file_digest(path)
        if name in pins:
            assert pins[name]==got
        if sha is not None:
            assert got==sha
        pins[name]=got
    for p,sha in priced["source_sha256"].items():
        bind(ROOT/p,sha)
    for p in (prices.OUT,Path(__file__).resolve(),BASE/"model.json",BASE/"registration/result.json",
              BASE/"local_lifts.json",BASE/"reference.json",BASE/"objective.json",BASE/"result.json",
              ROOT/"scripts/register_compact_scalar_gram_projection.py"):
        bind(p)
    parent=conic.read_model(BASE/"model.json")
    scientific=gate.scientific_contract(parent)
    assert scientific["threshold"]==scientific["upper_dimension"]==9 and scientific["intrinsic_feature_coordinates"]==26
    points={tag:{k:Q(v) for k,v in read(folder/"original_point.exact.json").items()}
            for tag,folder in (("mixed",prices.MIXED),("pure_E8",prices.PURE))}
    assert set(points["pure_E8"])==set(parent["variables"])
    rows=prices.e8_rows()
    rows[prices.DROW]=prices.d9_row(points["mixed"],read(prices.D9))
    assert conic.plain(rows)==priced["rows"] and conic.plain(prices.geometry())==priced["controls"]
    assert all("" not in row and row.keys()<=points["pure_E8"].keys() for row in rows.values())
    current={tag:{name:conic.value(row,point) for name,row in rows.items()} for tag,point in points.items()}
    assert conic.plain(current)==priced["prices"]
    blocks=[dict(name=name,entries=[[form]]) for name,form in rows.items()]
    assert set(rows).isdisjoint(b["name"] for b in parent["blocks"])
    metadata=dict(parent["metadata"],actual_polytope_lift=str(prices.NOTE.relative_to(ROOT)),
                  uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    CHILD.mkdir(exist_ok=True)
    if not (CHILD/"model.json").exists():
        write_child(parent,blocks,metadata,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(parent,metadata=metadata,blocks=parent["blocks"]+blocks)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    dimensions=dict(variables=len(child["variables"]),equations=len(child["equations"]),cones=len(child["blocks"]),
                    added_variables=0,added_equations=0,added_cones=len(blocks))
    del child,parent,metadata,points
    gc.collect()
    for filename in ("reference.json","objective.json"):
        if not (CHILD/filename).exists():
            os.link(BASE/filename,CHILD/filename)
        assert gate.file_digest(CHILD/filename)==gate.file_digest(BASE/filename)
    assert read(CHILD/"objective.json")=={}
    local=CHILD/"local_lifts.json"
    write_matching(local,dict(status="BOTH_ENDPOINT_TYPE_OPENING_LIFTS_AND_EXACT_PRICES_PASSED",
        parent_sha256=parent_sha,source_bindings=pins,geometry_controls=priced["controls"],
        registered_rows=rows,exact_parent_and_mixed_point_prices=current,accepted_bounds_changed=False,**dimensions),conic)
    write_matching(CHILD/"family.json",dict(family_id="fixed_nine_two_type_opening_constraints",
        parameter_domain="Every compact nine-chamber in the parent marked endpoint domain, all finite and disjoint attachments of the two surviving types.",
        uniform_lift_argument=str(prices.NOTE.relative_to(ROOT)),source_references=sorted(pins),implementation_modules=sorted(pins),
        local_lift_receipt=str(local.relative_to(ROOT)),moment_registry="All coordinates are original parent moments on their type-specific observations.",
        rank_conditions_treatment="The spherical extension spectrum and the singleton contacts act on the same entering wall.",
        independence_status="The pure E8 parent point violates the E8 budget. The mixed predecessor point violates the D9 polynomial certified over every allowed edge."),conic)
    if not (CHILD/"registration/result.json").exists():
        with open(os.devnull,"w") as sink,redirect_stdout(sink):
            register(BASE/"model.json",CHILD/"model.json",CHILD)
    digest=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest,CHILD/"registration/result.json")
    record=read(CHILD/"registration/result.json")
    assert record["parent_input_sha256"]==parent_sha and record["all_parent_constraints_retained"]
    conic.write_json(CHILD/"result.json",dict(status=STATUS,model_sha256=digest,parent_sha256=parent_sha,
        exact_prices=current,accepted_bounds_changed=False,**dimensions))
    print("Registered two-type opening comparison",dimensions,flush=True)


if __name__=="__main__":
    main()
