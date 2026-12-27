"""Price, register and exactly replay the D6 long-tip/three-singleton comparison."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_cross_component_collar import CHILD as BASE,ROOT,POSITIVE,prices,candidate,inherited_lock,read
from register_compact_mixed_singleton_owners import full_replay
from register_compact_short_edge_matching import write_child
from register_compact_cross_component_collar import rotation
from run_compact_distance_model import register


CHILD=BASE.parent/"balancedTripletCollar1sdp"
ORIGINAL=BASE/"centralReoriented1"


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_balanced_singleton_collar as ext
    from research.global_formulation import conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Write an exact pricing receipt without registering.")
    opt=parser.parse_args()
    if opt.out:
        out=(ROOT/opt.out).resolve()
        assert out.is_relative_to(ROOT/"results") and not out.exists()
    elif CHILD.exists():raise FileExistsError(CHILD)
    h=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(h,BASE/"registration/result.json")
    rc=read(ORIGINAL/"result.json")
    raw=read(ORIGINAL/"original_point.exact.json")
    assert rc["status"]=="EXACT_FULL_FIXED_H9_CROSS_COMPONENT_COLLAR_SDP_FEASIBLE"
    assert rc["model_sha256"]==h and rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    original={k:Q(v) for k,v in raw.items()}
    controls=ext.proof()
    previous=read(BASE/"local_lifts.json")
    assert previous["status"]=="CROSS_COMPONENT_ACTUAL_EDGE_COLLAR_AND_SOURCE_GEOMETRY_PASSED"
    positive=read(POSITIVE)
    assert positive["status"]=="EXACT_H9_COMPLETE_SINGLETON_THREE_FACE_IN_ONE_TRANSVERSE_TUBE"
    # In the thirteen-wall comparison the singleton part is (4/5)x*, with
    # ||x*||>1 and the noise entirely in D6 cancelling in the common spatial
    # projection up to two fluctuations of size sqrt(r); allow their full sum.
    # S3 <= sqrt(8) (2t *sqrt(1-16/25) + 2 sqrt(r(1-r))) < 1.71, r<=1e-8.
    assert 8*(Q(3,5)+Q(2,10000))**2<Q(171,100)**2
    assert Q(171,100)<ext.CENTRAL-ext.WIDTH
    local=dict(collar_H8=previous["positive_controls"],positive_H9_face_S3_upper=Q(171,100),
               positive_H9_face_pinned_status=positive["status"])
    rows=ext.build(original.keys())
    assert len(rows)==3
    oldcost=prices(rows,original)
    assert oldcost["balanced_triplet_collar_D9_D9"]<0
    assert all(v==0 for k,v in oldcost.items() if k!="balanced_triplet_collar_D9_D9")
    files=[Path(__file__),Path(ext.__file__),ROOT/ext.NOTE,ORIGINAL/"result.json",ORIGINAL/"original_point.exact.json",
           BASE/"model.json",BASE/"registration/result.json",BASE/"local_lifts.json",POSITIVE]
    files.extend(ROOT/p for p in ["scripts/check_compact_cross_component_collar.py","scripts/register_compact_cross_component_collar.py",
        "scripts/register_compact_mixed_singleton_owners.py","scripts/register_compact_short_edge_matching.py",
        "research/global_formulation/compact_cross_component_collar.py","research/global_formulation/compact_cross_component_collar.md",
        "research/global_formulation/compact_central_singleton_owners.md","research/global_formulation/compact_short_edge_matching.md",
        "research/global_formulation/compact_universal_short_edges.md","research/global_formulation/compact_e8_first_masks.md",
        "research/global_formulation/compact_distances.py"])
    sources=set(preg["bound_artifacts"])|set(positive["source_sha256"])
    sources.update(str(p.resolve().relative_to(ROOT)) for p in files)
    pins={k:gate.file_digest(ROOT/k) for k in sorted(sources)}
    assert all(pins[k]==v for k,v in positive["source_sha256"].items())
    summary=dict(status="EXACT_H9_BALANCED_TRIPLET_COLLAR_REJECTS_REORIENTED_POINT",source_sha256=pins,
                 parent_model_sha256=h,parent_point_sha256=rc["point_sha256"],parent_prices=oldcost,
                 analytic_controls=controls,positive_controls=local,accepted_bounds_changed=False)
    if opt.out:
        v=candidate(original,rotation(Q(1,3)))
        conic.write_json(out,dict(summary,first_repair_prices=prices(rows,v),first_repair_orientation=rotation(Q(1,3))))
        print("Exact active price",oldcost["balanced_triplet_collar_D9_D9"],flush=True)
        return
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
    for name in ("objective.json","reference.json"):os.link(BASE/name,CHILD/name)
    conic.write_json(CHILD/"local_lifts.json",dict(status="BALANCED_TRIPLET_ACTUAL_FIRST_WALLS_AND_DIAGONAL_TESTED",
        analytic_controls=controls,positive_controls=local,source_bindings=pins,parent_prices=oldcost))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_h9_balanced_triplet_and_D6_tip",
        parameter_domain="All fixed-nine compact chambers, all three parent diameter cells, arbitrary spherical marked types, labels and facet counts.",
        uniform_lift_argument=ext.NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="Existing first and second moments of both endpoint projections in the same transverse marked frame.",
        rank_conditions_treatment="Use the true common marked Gram, first-neighbour lengths and the compulsory point in the two pure singleton directions.",
        independence_status="Exact analytic interval controls and true-face regression, before a literal parent-point and child full-cone replay."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    ch=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(ch,CHILD/"registration/result.json")
    rec=read(CHILD/"registration/result.json")
    assert rec["all_parent_constraints_retained"] and rec["parent_input_sha256"]==h
    attempts=[]
    success=None
    for s in (Q(1,3),Q(5,12),Q(7,22)):
        direction=rotation(s)
        trial=candidate(original,direction)
        added=prices(rows,trial)
        failure=None
        methods=None
        if min(added.values())<0:
            failure=next(k for k,v in added.items() if v<0)
        else:
            try:
                methods=full_replay(child,trial)
            except AssertionError as err:
                failure=str(err) or repr(err)
        sha=conic.digest_bytes(conic.canonical(trial))
        attempts.append(dict(parameter=s,direction=direction,point_sha256=sha,first_failure=failure))
        if failure:
            print("Exact candidate rejection",s,failure,flush=True)
            continue
        dest=CHILD/"asymmetricSingleton1"
        dest.mkdir()
        conic.write_json(dest/"original_point.exact.json",trial)
        conic.write_json(dest/"result.json",dict(status="EXACT_FULL_FIXED_H9_BALANCED_TRIPLET_COLLAR_SDP_FEASIBLE",
            model_sha256=ch,point_sha256=sha,first_failure=None,added_prices=added,methods=methods,
            **dims,singleton_direction=direction,accepted_bounds_changed=False))
        success=str(dest.relative_to(ROOT))
        break
    conic.write_json(CHILD/"result.json",dict(summary,status="REGISTERED_FIXED_H9_BALANCED_TRIPLET_COLLAR_ROWS",
        model_sha256=ch,added_scalar_cones=3,**dims,trial_records=attempts,exact_feasible_point=success))
    print("Registered balanced triplet",dims,"complete feasible point",success,flush=True)


if __name__=="__main__":
    main()
