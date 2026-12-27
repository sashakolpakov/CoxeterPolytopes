"""Change only the pivot order of the registered edge models, and prove equality in both directions.

Keep the old arrays, all source references and the verifier unchanged.
Use a separate path and registration even for a permutation of columns.
"""
from argparse import ArgumentParser
import gc,json,os,sys,re
from pathlib import Path
from fractions import Fraction as Q

ROOT=Path(__file__).resolve().parents[1]


def read(p):
    return json.loads(p.read_bytes())


def key(p):
    return str(Path(p).resolve().relative_to(ROOT))


def ordering(P,mode):
    """Handle the sparse coordinates of each local measure before any of its marginals."""
    before=P["variables"]
    if mode==1:
        def group(v):
            return (0 if v.startswith("reach_") else 1 if v.startswith("edge_mass_") else 2)
    elif mode==2:
        from collections import Counter
        nnz=Counter()
        for obj in P["blocks"]:
            for row in obj["entries"]:
                for q in row:
                    nnz.update(q.keys())
        def group(v):
            return ((0,nnz[v]) if v.startswith(("edge_mass_","reach_")) else (1,0))
    else:
        raise ValueError(mode)
    return sorted(before,key=group)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog")
    parser=ArgumentParser()
    parser.add_argument("--parent",required=True)
    parser.add_argument("--name",required=True)
    parser.add_argument("--role",choices=["lp","sdp"],required=True)
    parser.add_argument("--dimension",choices=[9,10],type=int,required=True)
    parser.add_argument("--mode",choices=[1,2],type=int,default=1)
    args=parser.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_distance_coupling import verify_lower
    from run_compact_distance_model import register
    assert all(re.fullmatch("[a-z][a-z0-9]+",x) for x in (args.parent,args.name))
    n=args.dimension
    base=ROOT/"results"/"compact_distance_20261223"/f"n{n}"
    old=base/(args.parent+args.role)
    out=base/(args.name+args.role)
    assert not out.exists()
    files=["family.json","model.json","local_lifts.json","reference.json","objective.json",
           "lower.json","registration/result.json","result.json"]
    receipt=read(old/"local_lifts.json")
    family=read(old/"family.json")
    checks=read(old/"registration/result.json")
    model_hash=gate.file_digest(old/"model.json")
    gate.check_registered_input(model_hash,old/"registration/result.json")
    assert receipt["status"].endswith("PASSED") and checks["local_lift_regression_current"]
    assert all(gate.file_digest(ROOT/k)==v for k,v in receipt["source_bindings"].items())
    paths=sorted(set([key(__file__),*(key(old/f) for f in files),*receipt["source_bindings"],
                      "research/global_formulation/conic.py","scripts/run_compact_distance_model.py"]))
    def bind():
        return {k:gate.file_digest(ROOT/k) for k in paths}
    before=bind()
    P=conic.read_model(old/"model.json")
    labels=list(P["variables"])
    perm=ordering(P,args.mode)
    assert perm!=labels and sorted(labels)==sorted(perm)
    assert gate.scientific_contract(P)==checks["scientific_contract"]
    P["variables"]=perm
    out.mkdir()
    conic.write_json(out/"model.json",P)
    del P
    gc.collect()
    P=conic.read_model(out/"model.json")
    assert P["variables"]==perm
    P["variables"]=labels
    # Canonical byte comparisons after restoring the source order
    # include metadata, moment coordinates and every individual entry.
    restored=conic.digest_bytes(conic.canonical(P))
    P["variables"]=perm
    for file in ("reference","objective","lower"):
        conic.write_json(out/(file+".json"),read(old/(file+".json")))
    verify_lower(P,n,read(out/"lower.json"))
    point={k:Q(v) for k,v in read(out/"reference.json").items()}
    assert conic.check_point(P,point)["candidate_sha256"]==receipt["zero_gap_reference"]
    order_digest=conic.digest_bytes(conic.canonical(perm))
    del P
    gc.collect()
    assert restored==conic.digest_bytes(conic.canonical(conic.read_model(old/"model.json")))
    gc.collect()
    proof=dict(parent_sha256=model_hash,restored_matrix_sha256=restored,mode=args.mode,
          permutation_sha256=order_digest,
          columns=len(perm),coordinates_moved=sum(a!=b for a,b in zip(labels,perm,strict=True)),
          entire_problem_restored=True,source_equalities_cones_and_metadata_identical=True,
          problem_semantics_changed=False)
    print("Permutation",proof,flush=True)
    receipt.update(status="PERMUTED_MODEL_LIFT_PASSED",source_bindings=before,proof=proof)
    family.update(family_id=f"compact_{n}_{args.name}_{args.role}",implementation_modules=paths,
        local_lift_receipt=key(out/"local_lifts.json"),source_references=paths,
        independence_status="Identical scientific problem with a different order of coordinates for exact elimination.")
    for file,obj in (("family",family),("local_lifts",receipt)):
        conic.write_json(out/(file+".json"),obj)
    assert bind()==before
    register(old/"model.json",out/"model.json",out)
    assert bind()==before
    conic.write_json(out/"result.json",dict(status="REGISTERED_SAME_PROBLEM_COLUMN_PERMUTATION",
       original_sha256=model_hash,permutation=proof,accepted_bounds_changed=False,
       optimization_performed=False,geometric_review="pending"))


if __name__=="__main__":
    main()
