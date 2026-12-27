"""Register the 54 complementary collar cuts and replay a rational singleton rotation."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_cross_component_collar import BASE,CHILD,OLD,ROOT,prices,candidate,inherited_lock,read
from register_compact_mixed_singleton_owners import full_replay
from register_compact_short_edge_matching import write_child
from run_compact_distance_model import register


PRICING=ROOT/"results/compact_cross_component_collar_20261226.json"


def rotation(s):
    # Rational unit sphere in the invariant plane of the last two singletons.
    den=1+2*s*s
    return ((1-2*s*s)/den,2*s/den,2*s/den)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_cross_component_collar as ext
    from research.global_formulation import conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.parse_args()
    if CHILD.exists():raise FileExistsError(CHILD)
    audit=read(PRICING)
    assert audit["status"]=="EXACT_H9_CROSS_COMPONENT_COLLAR_REJECTS_CENTRAL_O3_INTERIOR_POINT"
    h=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(h,BASE/"registration/result.json")
    assert h==audit["parent_model_sha256"]
    raw=read(OLD/"original_point.exact.json")
    assert conic.digest_bytes(conic.canonical(raw))==audit["parent_point_sha256"]
    point={k:Q(v) for k,v in raw.items()}
    rows=ext.build(point.keys())
    assert len(rows)==54 and conic.plain(prices(rows,point))==audit["original_prices"]
    assert conic.plain(ext.proof())==audit["analytic_controls"]
    sources=set(preg["bound_artifacts"])|set(audit["source_sha256"])
    sources.update(str(p.resolve().relative_to(ROOT)) for p in [Path(__file__),PRICING,
        ROOT/"scripts/register_compact_mixed_singleton_owners.py",ROOT/"scripts/register_compact_short_edge_matching.py"])
    pins={k:gate.file_digest(ROOT/k) for k in sorted(sources)}
    assert all(pins[k]==v for k,v in audit["source_sha256"].items())
    parent=conic.read_model(BASE/"model.json")
    assert parent["metadata"]["threshold"]==parent["metadata"]["upper_dimension"]==9
    meta=dict(parent["metadata"],actual_polytope_lift=ext.NOTE,
              uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    CHILD.mkdir()
    write_child(parent,rows,meta,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(parent,metadata=meta,blocks=parent["blocks"]+rows)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    dims=dict(variables=len(child["variables"]),equations=len(child["equations"]),cones=len(child["blocks"]))
    del parent
    gc.collect()
    for name in ("objective.json","reference.json"):
        os.link(BASE/name,CHILD/name)
    conic.write_json(CHILD/"local_lifts.json",dict(status="CROSS_COMPONENT_ACTUAL_EDGE_COLLAR_AND_SOURCE_GEOMETRY_PASSED",
        analytic_controls=audit["analytic_controls"],positive_controls=audit["positive_controls"],
        parent_prices=audit["original_prices"],source_bindings=pins))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_h9_singleton_complementary_edge_collar",
        parameter_domain="Every compact H9 chamber, any facet count and Coxeter labels, all three parent diameter cells, every numbered spherical link.",
        uniform_lift_argument=ext.NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="Existing first and second moments of the common marked vertex, its old Gram and both endpoint coefficients.",
        rank_conditions_treatment="At the geometric lift, the same singleton and complementary edge lengths enter both the transverse caps and collar.",
        independence_status="Source-bound geometric derivation, actual compact H8 controls and exact separation on the registered parent vector."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    ch=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(ch,CHILD/"registration/result.json")
    registration=read(CHILD/"registration/result.json")
    assert registration["all_parent_constraints_retained"] and registration["parent_input_sha256"]==h
    # Different arc parameters move the singleton means and covariances while
    # keeping the inherited endpoint data and D6 coordinates. Each attempt is
    # evaluated at every original equality and cone until a failure is found.
    trials=[]
    success=None
    for s in (Q(11,30),Q(1,3),Q(3,8)):
        direction=rotation(s)
        trial=candidate(point,direction)
        added=prices(rows,trial)
        sha=conic.digest_bytes(conic.canonical(trial))
        if not trials:
            assert direction==tuple(Q(v) for v in audit["repair_orientation"])
            assert conic.plain(added)==audit["repair_added_row_prices"] and sha==audit["proposed_point_sha256"]
        methods=None
        failure=None
        if min(added.values())<0:
            failure=next(k for k,v in added.items() if v<0)
        else:
            try:
                methods=full_replay(child,trial)
            except AssertionError as err:
                failure=str(err) or repr(err)
        trials.append(dict(parameter=s,direction=direction,point_sha256=sha,first_failure=failure))
        if failure:
            print("Exact candidate rejection",s,failure,flush=True)
            continue
        dest=CHILD/"centralReoriented1"
        dest.mkdir()
        conic.write_json(dest/"original_point.exact.json",trial)
        conic.write_json(dest/"result.json",dict(status="EXACT_FULL_FIXED_H9_CROSS_COMPONENT_COLLAR_SDP_FEASIBLE",
            model_sha256=ch,point_sha256=sha,first_failure=None,added_prices=added,methods=methods,
            **dims,singleton_direction=direction,accepted_bounds_changed=False))
        success=str(dest.relative_to(ROOT))
        break
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_CROSS_COMPONENT_COLLAR_ROWS",
        model_sha256=ch,parent_model_sha256=h,added_scalar_cones=54,**dims,trial_records=trials,
        parent_point_sha256=audit["parent_point_sha256"],separating_row="cross_component_collar_D9_D9_6_0",
        parent_separating_price=audit["original_prices"]["cross_component_collar_D9_D9_6_0"],
        exact_feasible_point=success,accepted_bounds_changed=False))
    print("Registered complementary collar",dims,"complete feasible point",success,flush=True)


if __name__=="__main__":
    main()
