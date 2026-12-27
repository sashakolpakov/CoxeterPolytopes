"""Register the fixed-nine whole-rotation constraint and change D6 and singleton energies together."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from register_compact_balanced_singleton_collar import CHILD as BASE,ROOT,POSITIVE,prices,full_replay,inherited_lock,read,register,rotation,write_child

CHILD=BASE.parent/"singletonRotationSphere1sdp"
SOURCE=BASE/"asymmetricSingleton1"


def energy_candidate(point,z,s):
    from research.global_formulation import compact_rotated_d6_mark as rot
    from research.global_formulation import compact_mixed_singleton_owners as old
    h=2*z/(1+8*z*z)
    singleton=(1-8*z*z)/(1+8*z*z)
    assert h>0 and singleton>0 and 8*h*h+singleton**2==1
    factor=h/Q(3,11)
    o=rotation(s)
    out=dict(point)
    active=[]
    for typ,d,(coords,_,__,___) in rot.mark.cells():
        if not point[d["coord"](0,0)]:continue
        active.append(typ)
        assert point[d["coord"](0,0)]==1
        def mean(v):
            if rot.special(v):
                i=int(v[1])
                if i>=6:return old.T*singleton*o[i-6]
                tag="l" if v[0] in "lm" else "x"
                return factor*point[f"tubemark_D9_D9_m_0_{tag}{v[1]}"]
            if v==0:return Q(1)
            if v==1:return old.R
            if v in ("a","b"):return old.A
            assert isinstance(v,str) and v.startswith("c")
            i,j=map(int,v[1:].split("_"))
            return Q(int((i,j) in old.BONDS),2)
        for k,(v,w) in coords.items():
            if not (rot.special(v) or rot.special(w)):continue
            value=mean(v)*mean(w)
            if rot.special(v) and rot.special(w) and (v[0] in "lx")==(w[0] in "lx"):
                i,j=int(v[1])-6,int(w[1])-6
                if min(i,j)>=0:value+=old.R*(1-old.R)*(Q(i==j)-o[i]*o[j])/2
            out[k]=value
    assert active==[("D9","D9")]
    return out,dict(z=z,D6_scale=factor,D6_central_amplitude=h,singleton_amplitude=singleton,
                    singleton_stereographic_parameter=s,singleton_unit_direction=o)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate,compact_singleton_rotation_sphere as ext
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--pricing",required=True,type=Path,help="Source-bound whole-rotation proof and incumbent pricing receipt.")
    parser.add_argument("--out",type=Path,help="Only price the complete set of rational repair proposals on the new rows.")
    opt=parser.parse_args()
    pricing=(ROOT/opt.pricing).resolve()
    assert pricing.is_relative_to(ROOT/"results") and pricing.is_file()
    if opt.out:
        out=(ROOT/opt.out).resolve()
        assert out.is_relative_to(ROOT/"results") and not out.exists()
    elif CHILD.exists():raise FileExistsError(CHILD)
    reviewed=read(pricing)
    assert reviewed["status"]=="EXACT_H9_COMPLETE_SINGLETON_ROTATION_SPHERE_EXCLUSION"
    review_sources=reviewed["source_sha256"]
    assert str(Path(ext.__file__).resolve().relative_to(ROOT)) in review_sources and ext.NOTE in review_sources
    assert all(gate.file_digest(ROOT/k)==v for k,v in review_sources.items())
    ph=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(ph,BASE/"registration/result.json")
    assert read(BASE/"registration/result.json")["all_parent_constraints_retained"]
    rc,raw=read(SOURCE/"result.json"),read(SOURCE/"original_point.exact.json")
    assert rc["status"]=="EXACT_FULL_FIXED_H9_BALANCED_TRIPLET_COLLAR_SDP_FEASIBLE"
    assert rc["model_sha256"]==ph and rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    original={k:Q(v) for k,v in raw.items()}
    # At the original energy and signed orientation the construction restores every literal coordinate.
    here=read(BASE/"result.json")
    seed=next(Q(record["parameter"]) for record in here["trial_records"] if record["first_failure"] is None)
    check,law=energy_candidate(original,Q(1,6),seed)
    assert check==original and law["singleton_amplitude"]==Q(7,11) and law["D6_scale"]==1
    rows=ext.build(original.keys())
    assert len(rows)==3
    assert conic.plain(rows)==reviewed["rows"]
    oldprices=prices(rows,original)
    flag="rotation_sphere_owners_D9_D9"
    assert oldprices[flag]<0 and all(v==0 for k,v in oldprices.items() if k!=flag)
    geometry=ext.control()
    assert conic.plain(geometry)==reviewed["local_controls"]
    key=str(SOURCE.relative_to(BASE.parent))
    if key in reviewed["source_points"]:
        priced=reviewed["source_points"][key]
        assert priced["point_sha256"]==rc["point_sha256"] and Q(priced["active_price"])==oldprices[flag]
    local=read(BASE/"local_lifts.json")
    assert local["status"].endswith("PASSED")
    positive=read(POSITIVE)
    assert positive["status"]=="EXACT_H9_COMPLETE_SINGLETON_THREE_FACE_IN_ONE_TRANSVERSE_TUBE"
    bound=Q(local["positive_controls"]["positive_H9_face_S3_upper"])
    assert 0<bound<ext.CENTER-ext.CENTER_RADIUS
    sources=set(preg["bound_artifacts"])|set(review_sources)|set(positive["source_sha256"])
    for p in (Path(__file__),Path(ext.__file__),ROOT/ext.NOTE,pricing,POSITIVE,SOURCE/"result.json",SOURCE/"original_point.exact.json",
              BASE/"model.json",BASE/"registration/result.json",BASE/"local_lifts.json",BASE/"result.json",
              ROOT/"scripts/register_compact_mixed_singleton_owners.py",ROOT/"scripts/register_compact_short_edge_matching.py",
              ROOT/"scripts/register_compact_balanced_singleton_collar.py",ROOT/"scripts/resume_compact_balanced_triplet_collar.py",
              ROOT/"research/global_formulation/compact_rotated_d6_mark.py"):
        sources.add(str(p.resolve().relative_to(ROOT)))
    pins={k:gate.file_digest(ROOT/k) for k in sorted(sources)}
    summary=dict(parent_model_sha256=ph,parent_point_sha256=rc["point_sha256"],parent_prices=oldprices,
                 analytic_controls=geometry,positive_controls=local["positive_controls"],source_sha256=pins,
                 accepted_bounds_changed=False)
    proposals=[(Q(2,13),seed),(Q(3,19),Q(11,30)),(Q(17,100),seed),(Q(167,1000),seed)]
    if opt.out:
        records=[]
        for z,s in proposals:
            trial,law=energy_candidate(original,z,s)
            records.append(dict(law=law,added_prices=prices(rows,trial),point_sha256=conic.digest_bytes(conic.canonical(trial))))
        conic.write_json(out,dict(summary,status="ROTATION_WIDE_ROWS_AND_CHANGED_ENERGY_REPAIRS_PRICED",proposals=records))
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
    conic.write_json(CHILD/"local_lifts.json",dict(status="SINGLETON_ROTATION_SPHERE_UNIFORM_AND_LOCAL_CONTROLS_PASSED",
        analytic_controls=geometry,positive_controls=local["positive_controls"],source_bindings=pins,parent_prices=oldprices,
        original_energy_reproduced_every_coordinate=True))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_nine_singleton_rotation_sphere_and_changed_core_energies",
        parameter_domain="Every compact hyperbolic nine-polytope admitted by the parent, all spherical link types, facet counts, Coxeter labels, endpoint cells and orientations.",
        uniform_lift_argument=ext.NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="Only existing marked-frame moments in the three parent endpoint cells.",
        rank_conditions_treatment="Three actual singleton neighbors, their compulsory face points and the true D6 neighbor share the same pair of endpoint projections.",
        independence_status="Source-bound old-coordinate pricing and complete inherited constraints tested separately by exact substitution."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):register(BASE/"model.json",CHILD/"model.json",CHILD)
    ch=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(ch,CHILD/"registration/result.json")
    rg=read(CHILD/"registration/result.json")
    assert rg["all_parent_constraints_retained"] and rg["parent_input_sha256"]==ph
    records=[]
    success=None
    for z,s in proposals:
        trial,law=energy_candidate(original,z,s)
        added=prices(rows,trial)
        failure=next((k for k,v in added.items() if v<0),None)
        methods=None
        if failure is None:
            try:
                methods=full_replay(child,trial)
            except AssertionError as err:failure=str(err) or repr(err)
        sha=conic.digest_bytes(conic.canonical(trial))
        records.append(dict(law=law,point_sha256=sha,first_failure=failure))
        if failure:
            print("Exact changed-energy candidate rejection",z,s,failure,flush=True)
            continue
        dest=CHILD/"changedEnergy1"
        dest.mkdir()
        conic.write_json(dest/"original_point.exact.json",trial)
        conic.write_json(dest/"result.json",dict(status="EXACT_FULL_FIXED_H9_SINGLETON_ROTATION_SPHERE_SDP_FEASIBLE",
            model_sha256=ch,point_sha256=sha,first_failure=None,added_prices=added,methods=methods,
            **dims,law=law,accepted_bounds_changed=False))
        success=str(dest.relative_to(ROOT))
        break
    conic.write_json(CHILD/"result.json",dict(summary,status="REGISTERED_FIXED_H9_ROTATION_SPHERE_ROWS",
        model_sha256=ch,**dims,added_scalar_cones=len(rows),trial_records=records,exact_feasible_point=success))
    print("Rotation-sphere comparisons registered, changed-energy complete point",success,flush=True)


if __name__=="__main__":
    main()
