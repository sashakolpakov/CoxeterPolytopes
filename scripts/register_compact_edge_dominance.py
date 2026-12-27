"""Freeze the endpoint edge-dominance cones and all orthogonal-component face-square identities."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from register_compact_endpoint_support import CHILD as BASE,ROOT,inherited_lock,read,register,write_child
from register_compact_quartet_bessel import bind_receipt

CHILD=BASE.parent/"edgeDominance1sdp"
NOTE="research/global_formulation/compact_edge_dominance_formulation.md"
EDGE=ROOT/"results/compact_edge_axial_rows_20261226.json"


def h8_control(ext):
    import check_compact_wall_example as fixture

    field,_,dot,walls,gram,stars,rays,_,_=fixture.example()
    counts=[]
    for p,q in ((32,33),(33,32)):
        ids=stars[p]
        local=[[gram[i][j] for j in ids] for i in ids]
        heights=[-dot(rays[q],walls[i]) for i in ids]
        z={}
        for mask in range(1,1<<len(ids)):
            inc=[i for i in range(len(ids)) if mask&(1<<i)]
            inv=fixture.inverse([[local[i][j] for j in inc] for i in inc],field)
            z[mask]=sum(heights[i]*inv[u][v]*heights[j] for u,i in enumerate(inc) for v,j in enumerate(inc))
            assert z[mask].sign()>=0
        count=0
        for mask,weights in ext.relations(local):
            assert sum(c*z[i]*z[i] for i,c in weights.items())==0,mask
            count+=1
        assert count>0
        counts.append(count)
    return dict(actual_orientations=[[32,33],[33,32]],face_squares_computed=2*255,identities_by_orientation=counts)


def matrix_price(blocks,point):
    """Produce a negative rational quadratic direction by symmetric elimination in the original entries."""
    from flint import fmpq,fmpq_mat
    from research.global_formulation import conic

    negatives=[]
    minors=0
    for block in blocks:
        matrix=fmpq_mat([[fmpq(str(conic.value(v,point))) for v in row] for row in block["entries"]])
        n=matrix.nrows()
        # Only small original-coordinate minors are used for generating a direction.
        from itertools import combinations
        for size in range(1,n+1):
            found=False
            for part in combinations(range(n),size):
                B=fmpq_mat([[matrix[i,j] for j in part] for i in part])
                val=B.det()
                minors+=1
                if val>=0:continue
                if size==1:
                    direction=[fmpq(1)]
                else:
                    prefix=range(size-1)
                    P=fmpq_mat([[B[i,j] for j in prefix] for i in prefix])
                    if P.det()<=0:continue
                    b=fmpq_mat([[B[i,size-1]] for i in prefix])
                    w=P.solve(b)
                    direction=[-w[i,0] for i in prefix]+[fmpq(1)]
                d=[fmpq(0)]*n
                for axis,mult in zip(part,direction,strict=True):d[axis]=mult
                vector=fmpq_mat([[x] for x in d])
                price=(vector.transpose()*matrix*vector)[0,0]
                assert price<0
                negatives.append(dict(block=block["name"],direction=list(map(str,d)),price=str(price)))
                found=True
                break
            if found:break
    assert negatives
    return dict(number_of_blocks=len(blocks),minors_examined=minors,negative_quadratic_forms=negatives)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation import compact_face_square_components as components,compact_edge_axial_dominance as edge

    if CHILD.exists():raise FileExistsError(CHILD)
    sha=gate.file_digest(BASE/"model.json")
    parent=gate.check_registered_input(sha,BASE/"registration/result.json")
    sources=set(parent["bound_artifacts"])
    receipt=bind_receipt(EDGE,"EXACT_FULL_EDGE_AXIAL_DOMINANCE_ROWS",sources,gate)
    assert receipt["parent_model_sha256"]==sha and receipt["cones"]==126
    assert (receipt["hankel_matrices"],receipt["cubic_square_rows"],receipt["positive_part_rows"])==(18,18,90)
    h8=h8_control(components)
    model=conic.read_model(BASE/"model.json")
    available=set(model["variables"])
    eq,counts=components.build(available)
    blocks=edge.build(available)
    assert not set(eq).intersection(model["metadata"]["equality_labels"])
    assert len({b["name"] for b in blocks})==len(blocks)
    assert not {b["name"] for b in blocks}.intersection(b["name"] for b in model["blocks"])
    assert all(row.keys()<=available for b in blocks for line in b["entries"] for row in line)
    dest=BASE/"boundedAxis1"
    anchor=BASE.parent/"quartetBessel1sdp/isotropicFaceAtoms1"
    anchor_raw,anchor_rc=read(anchor/"original_point.exact.json"),read(anchor/"result.json")
    assert anchor_rc["point_sha256"]==conic.digest_bytes(conic.canonical(anchor_raw))
    anchored={k:Q(v) for k,v in anchor_raw.items()}
    assert all(conic.value(row,anchored)==0 for row in eq.values())
    raw,rc=read(dest/"original_point.exact.json"),read(dest/"result.json")
    assert rc["model_sha256"]==sha and rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    assert receipt["point_sha256"]==rc["point_sha256"]
    point={k:Q(v) for k,v in raw.items()}
    assert point.keys()==available
    deviations={name:conic.value(row,point) for name,row in eq.items() if conic.value(row,point)}
    key="face_component_squares_D9_D9_s0_447"
    assert set(deviations)=={key}
    z447="tubemark_D9_D9_m_z0_447_z0_447"
    assert deviations[key]==point[z447]-anchored[z447]
    prices=matrix_price(blocks,point)
    drop_signed=prices["negative_quadratic_forms"]
    assert all(Q(v["price"])<0 for v in drop_signed)
    tensor_rc_path=ROOT/"results/compact_d9_face_quartics_20261226.json"
    tensor_rc=bind_receipt(tensor_rc_path,"EXACT_COMPLETE_D9_FACE_QUARTIC_LINEAR_IMAGE",sources,gate)
    target=tensor_rc["tensor_repair"]
    assert target["exact_parent_replay"] and tensor_rc["interval_trial_sha256"]==rc["point_sha256"]
    tensor_path=ROOT/target["full_point_path"]
    tensor_raw=read(tensor_path)
    assert conic.digest_bytes(conic.canonical(tensor_raw))==target["full_point_sha256"]
    tensor_point={k:Q(v) for k,v in tensor_raw.items()}
    sources.add(str(tensor_path.relative_to(ROOT)))
    assert tensor_point.keys()==available and all(conic.value(row,tensor_point)==0 for row in eq.values())
    # Re-evaluate each explicit direction in the original symbolic affine forms,
    # independently of the matrix determinant and rational solve above.
    by_name={b["name"]:b for b in blocks}
    active=receipt["active_axis_two"]
    certified=list(map(Q,active["hankel_cubic_vector"]))
    hankel=by_name["edge_axial_D9_1_shifted_hankel"]["entries"]
    for witness in (point,tensor_point):
        assert sum(certified[i]*certified[j]*conic.value(hankel[i][j],witness)
                   for i in range(4) for j in range(4))==Q(active["shifted_hankel_slack"])<0
        literal=by_name["edge_axial_D9_1_cubic_square"]["entries"][0][0]
        assert conic.value(literal,witness)==Q(active["cubic_slack"])<0
    for item in drop_signed:
        w=list(map(Q,item["direction"]))
        matrix=by_name[item["block"]]["entries"]
        scalar=sum(w[i]*w[j]*conic.value(matrix[i][j],point) for i in range(len(w)) for j in range(len(w)))
        assert scalar==Q(item["price"])<0
        repaired=sum(w[i]*w[j]*conic.value(matrix[i][j],tensor_point) for i in range(len(w)) for j in range(len(w)))
        assert repaired==scalar
    ref={k:Q(v) for k,v in read(BASE/"reference.json").items()}
    assert ref.keys()==available
    assert all(conic.value(row,ref)==0 for row in eq.values())
    meta=model["metadata"]
    assert meta["threshold"]==meta["upper_dimension"]==9
    metadata=dict(meta,actual_polytope_lift=NOTE,equality_labels=meta["equality_labels"]+list(eq),
                  uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    skeleton=dict(model,equations=model["equations"]+list(eq.values()))
    CHILD.mkdir()
    write_child(skeleton,blocks,metadata,conic,base=BASE,child_dir=CHILD)
    frozen=conic.read_model(CHILD/"model.json")
    assert frozen==dict(skeleton,metadata=metadata,blocks=model["blocks"]+blocks)
    assert gate.scientific_contract(frozen)["intrinsic_feature_coordinates"]==26
    dimensions=dict(variables=len(frozen["variables"]),equations=len(frozen["equations"]),cones=len(frozen["blocks"]))
    del meta,metadata,model,skeleton,frozen,anchor_raw,anchored,tensor_raw,tensor_point
    gc.collect()
    for name in ("reference.json","objective.json"):os.link(BASE/name,CHILD/name)
    sources.update([NOTE,str(Path(components.__file__).resolve().relative_to(ROOT)),str(Path(edge.__file__).resolve().relative_to(ROOT)),
        str(Path(__file__).resolve().relative_to(ROOT)), "scripts/check_compact_wall_example.py",
        "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py","data/known_examples/bugaenko_compact_h8.json",
        "research/global_formulation/compact_diameter_transverse_mark.md","research/global_formulation/compact_diameter_pair.py",
        "research/global_formulation/compact_d9_edge_axial_dominance.md"])
    for folder,names in ((BASE,("model.json","local_lifts.json","reference.json","objective.json","registration/result.json")),
                         (dest,("original_point.exact.json","result.json")),(anchor,("original_point.exact.json","result.json"))):
        sources.update(str((folder/name).relative_to(ROOT)) for name in names)
    pins={name:gate.file_digest(ROOT/name) for name in sorted(sources)}
    conic.write_json(CHILD/"local_lifts.json",dict(status="ALL_ORIENTED_FACE_COMPONENT_AND_EDGE_DOMINANCE_CHECKS_PASSED",
        source_bindings=pins,edge_control_receipt=str(EDGE.relative_to(ROOT)),h8_face_square_controls=h8,
        face_rows_by_oriented_cell=counts,former_common_atom_point_satisfies_all_face_identities=True,
        original_endpoint_point_sha256=rc["point_sha256"],violated_face_rows=deviations,edge_pricing=prices,
        tensor_corrected_parent_point_sha256=target["full_point_sha256"],tensor_passes_all_component_identities=True,
        tensor_preserves_all_negative_edge_prices=True,
        parent_model_sha256=sha,accepted_bounds_changed=False))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_nine_endpoint_edge_dominance_and_orthogonal_component_squares",
        parameter_domain="Every fixed H9 compact chamber in the parent, all endpoint types and orientations, all numbered marked links, all edge axes and wall subsets.",
        uniform_lift_argument=NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),moment_registry="Existing endpoint-flow moments and the original squares of every endpoint face projection.",
        rank_conditions_treatment="The true axial projection dominates the half-edge tangent on the same edge. Every component projects the same original diameter tangent.",
        independence_status="The exact full parent witness independently violates an explicit signed edge quadratic and the seventh complementary face identity."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):register(BASE/"model.json",CHILD/"model.json",CHILD)
    child_sha=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(child_sha,CHILD/"registration/result.json")
    reg=read(CHILD/"registration/result.json")
    assert reg["parent_input_sha256"]==sha and reg["all_parent_constraints_retained"]
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_EDGE_DOMINANCE_AND_COMPONENT_SQUARES",
        model_sha256=child_sha,parent_model_sha256=sha,**dimensions,added_variables=0,added_equations=len(eq),added_cones=len(blocks),
        former_primal_has_no_extension=True,edge_pricing=prices,violated_face_rows=deviations,accepted_bounds_changed=False))
    print("Registered edge dominance and all oriented component-square identities",dimensions,len(eq),len(blocks),flush=True)


if __name__=="__main__":
    main()
