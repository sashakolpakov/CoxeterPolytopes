"""Register the complete scalar-coordinate block/pair projection of the strict fixed-nine SDP."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import gc
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read,register,write_child


FOLDER=ROOT/"results/compact_distance_20261223/n9"
BASE=FOLDER/"contactJung1lp"
FULL=FOLDER/"contactJung1sdp"
CHILD=FOLDER/"scalarGramProjection1sdp"
NOTE="research/global_formulation/compact_scalar_gram_projection.md"
SPEED=ROOT/"results/compact_type_speed_matrix_20261226.json"
PRICE=ROOT/"results/compact_strict_scalar_gram_20261226.json"
RADIUS="strict_cosh_squared_radius"


def entry_key(form,zero):
    return tuple(sorted((k,v) for k,v in form.items() if k not in zero and v))


def matrix_key(matrix,zero):
    return tuple(tuple(entry_key(matrix[i][j],zero) for j in range(i+1))
                 for i in range(len(matrix)))


def type_cones(conic):
    f=conic.form
    C=Q(100,1101)
    uu=f(time_product_D9_0_0=2,N_D9=-1)
    vv=f(time_product_A1_0_0=1)
    dd=f(N_D9=1,E_D9=-1)
    de=f(N_A1=1,E_A1=-1,E_E8=-1)
    for tag,s,n in (("D9",dd,f(N_D9=1)),("E8",de,f(N_A1=1))):
        off=conic.times(-1/C,s)
        a=conic.plus(conic.times(2,uu),conic.times(-1/C,dd),conic.times(1/C,s))
        b=conic.plus(conic.times(2,vv),conic.times(-1/C,de),conic.times(1/C,s))
        yield "type_speed_"+tag,[[a,off],[off,b]]
        yield "type_deficit_cap_"+tag,[[conic.plus(conic.times(C*C,n),conic.times(-1,s))]]


def project(parent,full):
    from research.global_formulation import conic,solver_gate as gate
    for problem in (parent,full):
        c=gate.scientific_contract(problem)
        assert c["threshold"]==c["upper_dimension"]==9 and c["intrinsic_feature_coordinates"]==26
    assert all(len(b["entries"])==1 for b in parent["blocks"])
    allowed=set(parent["variables"])|{"",RADIUS}
    assert RADIUS not in parent["variables"] and RADIUS in full["variables"]
    def registry(problem):
        return {n:(m,tuple(t)) for m,rows in problem["metadata"]["moment_coordinates"].items() for t,n in rows}
    old_reg,full_reg=registry(parent),registry(full)
    for name in set(old_reg)&set(full_reg):
        assert old_reg[name]==full_reg[name],name
    assert full_reg[RADIUS]==("marked_vertex",(RADIUS,))
    zero={next(iter(f)) for f in parent["equations"]
          if len(f)==1 and "" not in f and next(iter(f.values()))!=0}
    eqkeys={entry_key(f,zero) for f in parent["equations"]}|{()}
    equations={}
    counters=Counter()
    for i,f in enumerate(full["equations"]):
        if not f.keys()<=allowed:
            continue
        counters["supported_source_equations"]+=1
        key=entry_key(f,zero)
        if key not in eqkeys:
            equations[f"full_scalar_projection_eq_{i}"]=f
            eqkeys.add(key)
    assert all(entry_key(f,zero) in eqkeys for f in full["equations"] if f.keys()<=allowed)
    known={matrix_key(b["entries"],zero) for b in parent["blocks"]}
    known.add((((),),))  # order-one zero
    extras=[]
    def take(name,matrix,kind):
        key=matrix_key(matrix,zero)
        if key not in known:
            extras.append(dict(name=name,entries=matrix))
            known.add(key)
            counters["added_"+kind]+=1
    def backed(matrix):
        return matrix_key(matrix,zero) in known
    def fixed_matrix(matrix):
        return all(f.keys()<=allowed for i,line in enumerate(matrix) for f in line[:i+1])
    def sub(matrix,ids):
        return [[matrix[i][j] for j in ids] for i in ids]
    for bi,block in enumerate(full["blocks"]):
        mat=block["entries"]
        size=len(mat)
        if fixed_matrix(mat):
            counters["fully_supported_blocks"]+=1
            counters["supported_diagonals"]+=size
            counters["supported_two_by_twos"]+=size*(size-1)//2
            name=RADIUS if block["name"]==RADIUS else f"full_scalar_projection_block_{bi}"
            take(name,mat,"full_blocks")
            continue
        ids=[i for i in range(size) if mat[i][i].keys()<=allowed]
        counters["supported_diagonals"]+=len(ids)
        pairs=[(i,j) for i,j in combinations(ids,2) if mat[i][j].keys()<=allowed]
        counters["supported_two_by_twos"]+=len(pairs)
        if not ids:
            continue
        if len(pairs)==len(ids)*(len(ids)-1)//2:
            take(f"full_scalar_projection_part_{bi}",sub(mat,ids),"complete_principal_blocks")
            continue
        for i in ids:
            take(f"full_scalar_projection_diag_{bi}_{i}",[[mat[i][i]]],"partial_diagonals")
        for i,j in pairs:
            if not entry_key(mat[i][j],zero):
                counters["diagonal_two_by_twos"]+=1
                continue
            take(f"full_scalar_projection_pair_{bi}_{i}_{j}",sub(mat,(i,j)),"partial_pairs")

    # Reconstruct independently the allowed principal requirements, and verify
    # their representation by complete matrices, individual matrices or split diagonals.
    audited=Counter()
    for block in full["blocks"]:
        mat=block["entries"]
        ids=[i for i,row in enumerate(mat) if row[i].keys()<=allowed]
        pairs=[(i,j) for i,j in combinations(ids,2) if mat[j][i].keys()<=allowed]
        audited["supported_diagonals"]+=len(ids)
        audited["supported_two_by_twos"]+=len(pairs)
        if not ids:
            continue
        if len(pairs)==len(ids)*(len(ids)-1)//2:
            if len(ids)==len(mat):
                audited["fully_supported_blocks"]+=1
            assert backed(sub(mat,ids))
        else:
            assert all(backed([[mat[i][i]]]) for i in ids)
            for i,j in pairs:
                assert not entry_key(mat[j][i],zero) or backed(sub(mat,(i,j)))
    assert all(counters[k]==v for k,v in audited.items())
    objective={k:Q(v) for k,v in read(BASE/"objective.json").items()}
    assert objective=={"":1,**{k:-1 for k in parent["variables"] if k.startswith("E_")}}
    strict=[[objective,{"":Q(1)}],[{"":Q(1)},{RADIUS:Q(1)}]]
    strict_entries=[b["entries"] for b in extras if b["name"]==RADIUS]
    assert strict_entries==[strict]
    for name,mat in type_cones(conic):
        assert all(f.keys()<=allowed for row in mat for f in row)
        take("full_scalar_projection_"+name,mat,"type_speed_constraints")
    assert sum(b["name"]==RADIUS for b in extras)==1
    all_names=[b["name"] for b in parent["blocks"]]+[b["name"] for b in extras]
    assert len(all_names)==len(set(all_names))
    return extras,equations,dict(counters),len(zero)


def controls(conic):
    import check_compact_wall_example as fixture
    from research.global_formulation import compact_nine_strict as strict
    support=strict.local_check(fixture)
    # Use true product saturation within the accepted radius interval.
    a=Q(1,5);b=Q(1,8);rho=2*a*b;C=Q(100,1101)
    assert 0<rho<C
    control={}
    for tD,tE,nD,nE in ((a,b,Q(1,2),Q(1,2)),(a,a,Q(1),Q(0)),(b,b,Q(0),Q(1))):
        sample=dict(N_D9=nD,N_A1=nE,E_D9=nD*(1-rho**2),E_A1=nE*(1-rho**2),E_E8=Q(0),
                    time_product_D9_0_0=nD*(1+tD*tD)/2,time_product_A1_0_0=nE*tE*tE)
        # On a pure event choose a squared speed satisfying its own two-end product.
        if nD==1: sample["time_product_D9_0_0"]=(1+a*b)/2
        if nE==1: sample["time_product_A1_0_0"]=a*b
        for name,mat in type_cones(conic):
            vals=[[conic.value(f,sample) for f in line] for line in mat]
            conic.psd_pivots(vals)
            control[str(nD)+"_"+name]=vals
    return dict(actual_dimension_eight_strict_radius=support, type_speed_events=control)


def write_matching(path,record,conic):
    if path.exists():
        assert read(path)==conic.plain(record),path
    else:
        conic.write_json(path,record)


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.parse_args()
    from research.global_formulation import conic,solver_gate as gate
    if (CHILD/"result.json").is_file():
        completed=read(CHILD/"result.json")
        assert completed["status"]=="REGISTERED_COMPLETE_FIXED_NINE_SCALAR_GRAM_SDP"
        assert completed["model_sha256"]==gate.file_digest(CHILD/"model.json")
        gate.check_registered_input(completed["model_sha256"],CHILD/"registration/result.json")
        print("Existing registration verified",completed["model_sha256"],flush=True)
        return
    evidence=read(SPEED);priced=read(PRICE)
    assert evidence["status"]=="EXACT_ENDPOINT_TYPE_SPEED_MATRIX_PRICES"
    assert priced["status"]=="EXACT_SCALAR_SEGMENT_ORIGINAL_SDP_PRICES"
    pins=set()
    for receipt in (evidence,priced):
        for path,sha in receipt["source_sha256"].items():
            assert gate.file_digest(ROOT/path)==sha
            pins.add(path)
    for folder,key in ((FULL,"full_model_sha256"),(BASE,"scalar_model_sha256")):
        sha=gate.file_digest(folder/"model.json")
        assert sha==priced[key]
        pins.update(gate.check_registered_input(sha,folder/"registration/result.json")["bound_artifacts"])
        pins.update(str((folder/n).relative_to(ROOT)) for n in ("registration/result.json","local_lifts.json",
                    "model.json","reference.json","objective.json"))
    local_controls=controls(conic)
    source=conic.read_model(FULL/"model.json")
    parent=conic.read_model(BASE/"model.json")
    extra,eqs,count,zero=project(parent,source)
    del source
    gc.collect()
    meta=parent["metadata"]
    reg=dict(meta["moment_coordinates"])
    reg["marked_vertex"]=[*reg["marked_vertex"],[[RADIUS],RADIUS]]
    labels=[*meta["equality_labels"],*eqs]
    assert len(labels)==len(set(labels))
    metadata=dict(meta,actual_polytope_lift=NOTE,uniform_strengthening_level=meta["uniform_strengthening_level"]+1,
                  moment_coordinates=reg,equality_labels=labels)
    shape=dict(parent,variables=[*parent["variables"],RADIUS],equations=[*parent["equations"],*eqs.values()])
    CHILD.mkdir(exist_ok=True)
    if not (CHILD/"model.json").exists():
        write_child(shape,extra,metadata,conic,base=BASE,child_dir=CHILD)
    test=conic.read_model(CHILD/"model.json")
    assert test==dict(shape,metadata=metadata,blocks=parent["blocks"]+extra)
    assert gate.scientific_contract(test)["intrinsic_feature_coordinates"]==26
    sizes=dict(variables=len(test["variables"]),equations=len(test["equations"]),cones=len(test["blocks"]),
               added_variables=1,added_equations=len(eqs),added_cones=len(extra),
               added_block_orders=dict(Counter(len(b["entries"]) for b in extra)))
    del test,shape,parent,extra,eqs
    gc.collect()
    ref=read(BASE/"reference.json")
    ref[RADIUS]=read(FULL/"reference.json")[RADIUS]
    write_matching(CHILD/"reference.json",ref,conic)
    assert read(FULL/"objective.json")=={}
    if not (CHILD/"objective.json").exists():
        os.link(FULL/"objective.json",CHILD/"objective.json")
    assert read(CHILD/"objective.json")=={}
    extra_paths=[PRICE,SPEED,Path(__file__).resolve(),ROOT/NOTE,ROOT/"scripts/check_compact_wall_example.py",
                 ROOT/"data/known_examples/bugaenko_compact_h8.json",
                 ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
                 ROOT/"research/global_formulation/compact_nine_strict.py",ROOT/"research/global_formulation/compact_type_speed_matrix.md",
                 ROOT/"research/global_formulation/compact_two_endpoint_pairs_review.md"]
    pins.update(str(p.relative_to(ROOT)) for p in extra_paths)
    local=CHILD/"local_lifts.json"
    write_matching(local,dict(status="COMPLETE_SUPPORTED_ORIGINAL_GRAM_PROJECTION_AND_CONTROLS_PASSED",
             source_bindings={p:gate.file_digest(ROOT/p) for p in sorted(pins)},projection_inventory=count,
             inherited_individual_zero_coordinates=zero,source_controls=local_controls,
             old_scalar_assignments_fixed_violations=priced["violations"],accepted_bounds_changed=False,**sizes),conic)
    write_matching(CHILD/"family.json",dict(family_id="fixed_nine_complete_scalar_coordinate_gram_projection",
             parameter_domain="All fixed-nine compact chambers under the two registered parent lifts.",
             uniform_lift_argument=NOTE,source_references=sorted(pins),implementation_modules=sorted(pins),
             local_lift_receipt=str(local.relative_to(ROOT)),moment_registry="The unchanged scalar parent, plus its full-model marked squared diameter cosine.",
             rank_conditions_treatment="Preserve every fully supported original cone and all supported order-two principal tests.",
             independence_status="All three archived scalar assignments have fixed full-Gram violations; the new cone inventory includes those tests."),conic)
    if not (CHILD/"registration/result.json").exists():
        with open(os.devnull,"w") as sink,redirect_stdout(sink):
            register(BASE/"model.json",CHILD/"model.json",CHILD)
    digest=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest,CHILD/"registration/result.json")
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_COMPLETE_FIXED_NINE_SCALAR_GRAM_SDP",
                 model_sha256=digest,scalar_parent_sha256=priced["scalar_model_sha256"],full_source_sha256=priced["full_model_sha256"],
                 projection_inventory=count,accepted_bounds_changed=False,**sizes))
    print("Registered fixed-nine scalar-coordinate SDP",sizes,count,flush=True)


if __name__=="__main__":
    main()
