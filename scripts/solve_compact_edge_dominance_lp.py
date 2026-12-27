"""Register, prepare, verify, condition and exactly solve the scalar fixed-nine dominance model."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import gc
import os
import sys

from register_compact_edge_dominance import BASE as ENDPOINT,CHILD as EDGE_SDP,ROOT,inherited_lock,read,register,write_child

BASE=ENDPOINT.parent/"flow1lp"
CHILD=ENDPOINT.parent/"edgeDominance1lp"
TRACE=ENDPOINT.parent/"trace1sdp"
NOTE="research/global_formulation/compact_edge_dominance_lp.md"


def freeze():
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation import compact_edge_axial_dominance as edge

    sources=set()
    for directory in (BASE,TRACE,EDGE_SDP):
        digest=gate.file_digest(directory/"model.json")
        r=gate.check_registered_input(digest,directory/"registration/result.json")
        sources.update(r["bound_artifacts"])
        sources.add(str((directory/"local_lifts.json").relative_to(ROOT)))
    model=conic.read_model(BASE/"model.json")
    available=set(model["variables"])
    missing=sorted(f"angle_third_{kind}_{j}" for kind,j in edge.half.support() if f"angle_third_{kind}_{j}" not in available)
    assert len(missing)==11
    available.update(missing)
    assert all(len(b["entries"])==1 for b in model["blocks"])
    trace=conic.read_model(TRACE/"model.json")
    equations={label:row for label,row in zip(trace["metadata"]["equality_labels"],trace["equations"],strict=True)
               if label.startswith(("strict_zero_","trace_component_","trace_frame_")) or label=="strict_surviving_frame_mass"}
    assert len(equations)>8900 and all(set(row)-{""}<=available for row in equations.values())
    assert not set(equations).intersection(model["metadata"]["equality_labels"])
    del trace
    gc.collect()
    v=(-edge.CENTER**3,3*edge.CENTER**2,-3*edge.CENTER,Q(1))
    blocks=[]
    for b in edge.build(available):
        matrix=b["entries"]
        if len(matrix)==1:blocks.append(b)
        else:
            assert len(matrix)==4
            form=defaultdict(Q)
            for i,wi in enumerate(v):
                for j,wj in enumerate(v):
                    for key,c in matrix[i][j].items():form[key]+=wi*wj*c
            blocks.append(dict(name=b["name"]+"_signed_cubic",entries=[[{k:z for k,z in form.items() if z}]]))
    assert len(blocks)==126 and len({b["name"] for b in blocks})==126
    intervals=edge.half.support()
    for frame,C in edge.trace_forms()[2].items():
        for kind,axes in edge.flow.components(frame):
            for i,j in axes:
                s=edge.axis_data(frame,C,i,kind,j)[-1]
                lo,hi=intervals[kind,j]
                for k in range(6):
                    # Integral of (w-lo)^k (hi-w)^(5-k)/(1+w²)^2.
                    coeff=[Q(0)]*6
                    for a in range(k+1):
                        for b in range(6-k):
                            coeff[a+b]+=comb(k,a)*comb(5-k,b)*(-lo)**(k-a)*hi**(5-k-b)*(-1)**b
                    form=edge.add(*zip(coeff,s,strict=True))
                    blocks.append(dict(name=f"edge_dominance_support_{kind}_{j}_{k}",entries=[[form]]))
    event_path=ROOT/"results/compact_d9_finite_unshared_axis_20261226.json"
    event=read(event_path)
    assert event["status"]=="EXACT_D9_UNSHARED_FINITE_SECOND_EDGE_FLOOR"
    assert all(gate.file_digest(ROOT/name)==sha for name,sha in event["source_sha256"].items())
    sources.update([str(event_path.relative_to(ROOT)),*event["source_sha256"]])
    branch_row={k:Q(v) for k,v in event["row"].items()}
    assert branch_row.keys()<=available
    blocks.append(dict(name="D9_finite_unshared_second_edge_floor",entries=[[branch_row]]))
    assert not {b["name"] for b in blocks}.intersection(b["name"] for b in model["blocks"])
    cert=read(EDGE_SDP/"local_lifts.json")
    assert cert["status"]=="ALL_ORIENTED_FACE_COMPONENT_AND_EDGE_DOMINANCE_CHECKS_PASSED"
    endpoint=ENDPOINT/"boundedAxis1"
    witnessed=read(endpoint/"original_point.exact.json")
    assert conic.digest_bytes(conic.canonical(witnessed))==cert["original_endpoint_point_sha256"]
    old={k:Q(witnessed[k]) for k in available}
    assert conic.value(branch_row,old)==Q(event["slack"])<0
    assert all(conic.value(row,old)==0 for row in equations.values())
    signed=[b["name"] for b in blocks if conic.value(b["entries"][0][0],old)<0]
    assert "edge_axial_D9_1_shifted_hankel_signed_cubic" in signed and "edge_axial_D9_1_cubic_square" in signed
    meta=model["metadata"]
    assert meta["threshold"]==meta["upper_dimension"]==9
    registry=dict(meta["moment_coordinates"])
    registry["marked_vertex"]=registry["marked_vertex"]+[[[v],v] for v in missing]
    metadata=dict(meta,actual_polytope_lift=NOTE,moment_coordinates=registry,equality_labels=meta["equality_labels"]+list(equations),
                  uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    shape=dict(model,variables=model["variables"]+missing,equations=model["equations"]+list(equations.values()))
    CHILD.mkdir()
    write_child(shape,blocks,metadata,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(shape,metadata=metadata,blocks=model["blocks"]+blocks)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    counts=dict(variables=len(child["variables"]),equations=len(child["equations"]),scalar_cones=len(child["blocks"]))
    del child,model,shape,meta,metadata,old,witnessed
    gc.collect()
    os.link(BASE/"objective.json",CHILD/"objective.json")
    conic.write_json(CHILD/"reference.json",dict(read(BASE/"reference.json"),**{k:"0" for k in missing}))
    sources.update([NOTE,str(Path(__file__).resolve().relative_to(ROOT)),str(Path(edge.__file__).resolve().relative_to(ROOT)),
        "research/global_formulation/compact_nine_strict.md","research/global_formulation/compact_nine_traces.md",
        "research/global_formulation/compact_diameter_pair.md","research/global_formulation/compact_edge_axial_rows.md",
        str((endpoint/"original_point.exact.json").relative_to(ROOT)),str((endpoint/"result.json").relative_to(ROOT)),
        str((BASE/"reference.json").relative_to(ROOT)),str((BASE/"objective.json").relative_to(ROOT))])
    pins={f:gate.file_digest(ROOT/f) for f in sorted(sources)}
    conic.write_json(CHILD/"local_lifts.json",dict(status="SCALAR_EDGE_DOMINANCE_TRANSFER_AND_CONTROLS_PASSED",
        source_bindings=pins,registered_endpoint_controls=str((EDGE_SDP/"local_lifts.json").relative_to(ROOT)),
        transferred_trace_and_survivor_equalities=len(equations),scalar_edge_rows=len(blocks),added_third_coordinates=missing,
        interval_bernstein_rows=108,
        finite_unshared_D9_event_row=branch_row,finite_event_signed_price=Q(event["slack"]),
        rejected_edges_on_original_full_endpoint_point=signed,**counts,accepted_bounds_changed=False))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_nine_two_frame_scalar_edge_dominance",
        parameter_domain="All compact H9 chambers in the registered scalar flow parent with its inherited geometric inputs.",
        uniform_lift_argument=NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),moment_registry="Unchanged 26 intrinsic features and every scalar flow variable.",
        rank_conditions_treatment="Use the established two-survivor lift and exact traces in the two endpoint frames.",
        independence_status="The inherited full fixed-nine endpoint point fails the signed cubic row in its original coordinates."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):register(BASE/"model.json",CHILD/"model.json",CHILD)
    sha=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(sha,CHILD/"registration/result.json")
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_TWO_FRAME_SCALAR_EDGE_DOMINANCE",
        parent_model_sha256=gate.file_digest(BASE/"model.json"),model_sha256=sha,**counts,accepted_bounds_changed=False))
    print("Frozen strict two-frame scalar edge LP",counts,flush=True)


def invoke(module,args):
    original=sys.argv
    try:
        sys.argv=[module.__file__,*map(str,args)]
        module.main()
    finally:
        sys.argv=original
        gc.collect()


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--seconds",type=int,default=180)
    parser.add_argument("--freeze-only",action="store_true")
    args=parser.parse_args()
    if not CHILD.exists():freeze()
    assert (CHILD/"registration/result.json").exists()
    if args.freeze_only:return
    import prepare_conic_model_20261125 as prepare
    import verify_conic_reduction_chain_20261125 as verify
    import export_ready_global_sdp_20261125 as export
    import solve_compact_distance_lp as solve

    p=1
    while True:
        where=CHILD/f"pass{p}"
        if not where.exists():
            argv=["--original",CHILD/"model.json","--registration",CHILD/"registration/result.json","--output",where]
            if p>1:argv+=["--previous",CHILD/f"pass{p-1}"]
            invoke(prepare,argv)
        state=read(where/"result.json")
        if state["presolve_fixed_point"]:break
        assert state["status"]=="EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY"
        p+=1
    j=1
    while True:
        checked=CHILD/f"verified{j}"
        if not checked.exists():
            argv=["--prepared",where,"--output",checked]
            if j>1:argv+=["--previous",CHILD/f"verified{j-1}"]
            invoke(verify,argv)
        s=read(checked/"result.json")["status"]
        if s=="EXACT_CONIC_REDUCTION_CHAIN_VERIFIED":break
        assert s=="EXACT_REDUCTION_CHAIN_REPLAY_CHECKPOINT"
        j+=1
    if not (CHILD/"ready").exists():
        invoke(export,["--prepared",where,"--verified",checked,"--reference",CHILD/"reference.json","--output",CHILD/"ready"])
    if not (CHILD/"ready/solver_ready.json").exists():
        print("Conditioned scalar model has an unfinished exact audit; no solver launched",flush=True)
        return
    target=CHILD/"soplex"
    argv=["--model",CHILD,"--name","soplex","--seconds",args.seconds]
    if target.exists():argv+=["--replay"]
    invoke(solve,argv)


if __name__=="__main__":
    main()
