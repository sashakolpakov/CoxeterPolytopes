"""Register 126 shared orthogonal four-wall comparisons and replay the rotated exact H9 point."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_common_face_covariance import (ROOT,OLD,BASE,CHILD,NOTE,pattern,build,prices,
                                                 source_paths,inherited_lock,read)
from register_compact_mixed_singleton_owners import full_replay
from register_compact_short_edge_matching import write_child
from run_compact_distance_model import register


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_rotated_d6_mark import candidate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--pricing",type=Path,default=Path("results/compact_common_face_covariance_20261226.json"))
    args=parser.parse_args()
    if CHILD.exists():
        raise ValueError("Use the existing registration")
    trial=(ROOT/args.pricing).resolve()
    assert trial.is_relative_to(ROOT/"results")
    proof=read(trial)
    assert proof["status"]=="EXACT_COMMON_FACE_COVARIANCE_CUT_AND_ROTATED_ROW_REPAIR"
    assert proof["parent_sha256"]==gate.file_digest(OLD/"model.json")
    ph=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(ph,BASE/"registration/result.json")
    pins=set(preg["bound_artifacts"])|set(proof["source_sha256"])
    files=[*source_paths(),Path(__file__),trial,BASE/"model.json",BASE/"registration/result.json",
           BASE/"local_lifts.json",BASE/"average1/result.json",BASE/"average1/original_point.exact.json",
           ROOT/"scripts/register_compact_short_edge_matching.py",ROOT/"scripts/register_compact_mixed_singleton_owners.py",
           ROOT/"scripts/verify_compact_endpoint_primal_and_price.py"]
    pins.update(str(p.resolve().relative_to(ROOT)) for p in files)
    source_hashes={k:gate.file_digest(ROOT/k) for k in sorted(pins)}
    for k,v in proof["source_sha256"].items():assert source_hashes[k]==v
    P,target,compressions=pattern()
    assert conic.plain(compressions)==proof["allowed_endpoint_compressions"]
    assert target==Q(proof["known_separating_price"])<0
    src=OLD/"twoNodeMark601/original_point.exact.json"
    raw=read(src)
    assert conic.digest_bytes(conic.canonical(raw))==proof["original_point_prices"]["twoNodeMark601"]["point_sha256"]
    rotated=candidate({k:Q(v) for k,v in raw.items()})
    assert conic.digest_bytes(conic.canonical(rotated))==proof["rotated_point_sha256"]
    avg_rc=read(BASE/"average1/result.json")
    avg_raw=read(BASE/"average1/original_point.exact.json")
    assert avg_rc["status"]=="EXACT_FULL_FIXED_H9_MIXED_OWNER_ROWS_FEASIBLE" and avg_rc["model_sha256"]==ph
    assert avg_rc["point_sha256"]==conic.digest_bytes(conic.canonical(avg_raw))
    rows,K=build(rotated.keys(),P)
    assert K==Q(proof["K"]) and len(rows)==126
    fixed=prices(rows,rotated)
    assert conic.plain(fixed)==proof["common_face_rotated_prices"] and min(fixed.values())>0
    prior=prices(rows,{k:Q(v) for k,v in avg_raw.items()})
    key=f"common_face_covariance_D9_D9_{sum(1<<i for i in (0,2,4,5))}"
    assert prior[key]==target
    parent=conic.read_model(BASE/"model.json")
    assert parent["metadata"]["threshold"]==parent["metadata"]["upper_dimension"]==9
    meta=dict(parent["metadata"],actual_polytope_lift=NOTE,
              uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    CHILD.mkdir()
    write_child(parent,rows,meta,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(parent,metadata=meta,blocks=parent["blocks"]+rows)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    del parent
    gc.collect()
    methods=full_replay(child,rotated)
    dims=dict(variables=len(child["variables"]),equations=len(child["equations"]),cones=len(child["blocks"]))
    del child
    gc.collect()
    for name in ("reference.json","objective.json"):
        os.link(BASE/name,CHILD/name)
    conic.write_json(CHILD/"local_lifts.json",dict(status="COMMON_FACE_COVARIANCE_LIFTS_PASSED",
        source_bindings=source_hashes,actual_facet_fixture=proof["actual_facet_fixture"],
        formal_endpoint_support_compressions=compressions,source_dual_price=target,
        preceding_model_point_sha256=avg_rc["point_sha256"],preceding_model_prices=prior,
        repaired_point_prices=fixed))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_nine_shared_orthogonal_four_wall_endpoint_face",
        parameter_domain="Every compact chamber of dimension nine in the parent scope; each four-subset of its marked walls and every endpoint type.",
        uniform_lift_argument=NOTE,source_references=sorted(pins),implementation_modules=sorted(pins),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="The same four walls of the transverse mark must occur in the labelled links at both diameter ends if the quadratic correction is below one.",
        rank_conditions_treatment="Each independent four-set in the endpoint D9 link gives an exact positive semidefinite coordinate compression of the rational matrix.",
        independence_status="The three source vectors and their convex hull violate one common row. The rotated frame is checked against the full frozen child."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    ch=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(ch,CHILD/"registration/result.json")
    reg=read(CHILD/"registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"]==ph
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_SHARED_FOUR_WALL_COVARIANCE",
        parent_sha256=ph,model_sha256=ch,added_scalar_cones=len(rows),parent_average_prices=prior,
        separated_common_mask=key,strict_common_price=target,**dims,accepted_bounds_changed=False))
    dest=CHILD/"rotated1"
    dest.mkdir()
    conic.write_json(dest/"original_point.exact.json",rotated)
    conic.write_json(dest/"result.json",dict(status="EXACT_FULL_FIXED_H9_COMMON_FACE_COVARIANCE_SDP_FEASIBLE",
        model_sha256=ch,point_sha256=proof["rotated_point_sha256"],**dims,methods=methods,
        exact_added_prices=fixed,minimum_added_price=min(fixed.values()),
        source_full_point_sha256=proof["original_point_prices"]["twoNodeMark601"]["point_sha256"],
        rotation_parameter=Q(1,1000),accepted_bounds_changed=False))
    print("Exact fixed-H9 common-face comparison and full replay",dims,flush=True)


if __name__=="__main__":
    main()
