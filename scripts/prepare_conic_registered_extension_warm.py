"""Replay a registered ancestor's ordinary v2 face and congruence proofs on an extended input.

The child must retain the entire original ordered cone/equality/variable prefix. New
equations can change the elimination basis. Recompute that basis and construct every
compressed target directly from the child. All standard proofs, audits and subsequent
independent replay/conditioning/preflight requirements apply.
"""
import argparse
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import sys
from time import monotonic

from prepare_conic_scalar_append import canonical_blocks, read, relative
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("model","ancestor-prepared","output"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--through",type=Path,action="append",default=[])
    args=parser.parse_args()
    src,prepared,out=[(ROOT/p).resolve() for p in (args.model,args.ancestor_prepared,args.output)]
    path=[prepared.parent,*[(ROOT/p).resolve() for p in args.through],src]
    if not __debug__ or out.exists() or out.parent!=src or any(not p.is_relative_to(ROOT/"results") for p in path+[prepared]):
        raise ValueError("Use fresh results under a registered scientific model")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,cone_reduction as cr,solver_gate as gate
    from verify_conic_reduction_chain_20261125 import fractions
    start=monotonic()
    out.mkdir()
    def progress(stage,**data):
        s=json.dumps(dict(stage=stage,elapsed_seconds=monotonic()-start,**data))
        with (out/"progress.jsonl").open("a") as f:f.write(s+"\n")
        print(s,flush=True)
    digest=lambda x:conic.digest_bytes(conic.canonical(x))
    ans=read(prepared/"result.json")
    assert ans["status"] in ("EXACT_REDUCTION_FIXED_POINT","EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY")
    stage,=ans["reduction_chain"]
    assert not ans["solver_ready"] and stage["exact_equivalence_replayed"]
    assert stage["source_model"]==relative(prepared.parent/"model.json") and stage["proof"]==relative(prepared/"reduction_proof.exact.json")
    own_sources=[Path(__file__),ROOT/"scripts"/"prepare_conic_scalar_append.py",ROOT/"scripts"/"solve_compact_distance_lp.py",
                 ROOT/"scripts"/"verify_conic_reduction_chain_20261125.py",Path(cr.__file__),Path(gate.__file__),
                 Path(conic.__file__),ROOT/"research/global_formulation/feasibility.py",ROOT/"research/global_formulation/constraint_policy.json"]
    links=set(ans["source_bindings"])|{relative(p) for p in own_sources}
    links.update(relative(prepared/f) for f in ("result.json","substitutions.exact.json","reduction_proof.exact.json","compiled.exact.json"))
    for p in path:
        links.update(relative(p/f) for f in ("registration/result.json","model.json"))
    before={k:gate.file_digest(ROOT/k) for k in sorted(links)}
    assert all(before[k]==v for k,v in ans["source_bindings"].items())
    assert before[stage["proof"]]==stage["proof_sha256"]
    original=src/"model.json"
    previous_hash=None
    for p in path:
        scientific_hash=before[relative(p/"model.json")]
        registration=gate.check_registered_input(scientific_hash,p/"registration/result.json")
        if previous_hash:
            receipt=read(p/"registration/result.json")
            assert receipt["all_parent_constraints_retained"] and receipt["parent_input_sha256"]==previous_hash
        previous_hash=scientific_hash
    conic.write_json(out/"source_bindings.json",before)
    ancestor=conic.read_model(prepared.parent/"model.json")
    assert digest(ancestor)==stage["source_matrix_sha256"]
    oldvars=ancestor["variables"]; eq=ancestor["equations"]; oldlen=len(ancestor["blocks"])
    prefix=canonical_blocks(ancestor["blocks"],oldlen,conic)
    del ancestor
    gc.collect()
    source=conic.read_model(original)
    assert source["equations"][:len(eq)]==eq and source["variables"][:len(oldvars)]==oldvars
    assert canonical_blocks(source["blocks"],oldlen,conic)==prefix
    source_hash=digest(source)
    contract=gate.scientific_contract(source)
    proof=fractions(read(prepared/"reduction_proof.exact.json"))
    assert proof["schema"]=="exact-cone-reduction-pass-v2" and len(proof["block_maps"])==oldlen
    assert digest(proof["substitutions"])==ans["prepared_substitutions_sha256"]
    # verify_pass below checks each retained circuit on its preceding new
    # affine space. Added equations cannot invalidate an inherited implication.
    equations=source["equations"]+proof["inferred_equations"]
    updates,history=cr.linear_elimination(source["variables"],equations)
    proof["elimination"]=history
    maps=proof["block_maps"]
    n_target=ans["compiled_cones"]
    blocks=[None]*n_target
    for m in maps:
        if m["kind"]!="principal_congruence" or blocks[m["target"]] is not None:continue
        b=source["blocks"][m["source"]]; inds=m["keep"]
        k=[[conic.times(1/m["scale"],cr.substitute(b["entries"][i][j],updates)) for j in inds] for i in inds]
        blocks[m["target"]]=dict(name=b["name"],entries=k)
    assert all(b is not None for b in blocks)
    progress("inherited_congruences_reconstructed",original_cones=oldlen,inherited_targets=n_target,
             added_equations=len(source["equations"])-len(eq),added_variables=len(source["variables"])-len(oldvars))
    for i in range(oldlen,len(source["blocks"])):
        b=source["blocks"][i]; mat=[[cr.substitute(e,updates) for e in row] for row in b["entries"]]
        n=len(mat)
        # Start with an identity and compose the ordinary column compression below.
        maps.append(dict(source=i,kind="principal_congruence",target=len(blocks),scale=Q(1),
                         keep=list(range(n)),embedding=[[Q(int(k==j)) for j in range(n)] for k in range(n)]))
        blocks.append(dict(name=b["name"],entries=mat))
    compressed=[]; target_maps=[]; seen={}
    for blk in blocks:
        mat=blk["entries"]
        if not any(v for row in mat for e in row for v in e):
            const=[[e.get("",Q(0)) for e in row] for row in mat]
            try:conic.psd_pivots(const)
            except ValueError:pass  # Keep the obstruction for the exact audit.
            else:
                target_maps.append(None)
                continue
        keep,embed=cr.column_compression(mat)
        small=[[mat[i][j] for j in keep] for i in keep]
        key,scale=cr.block_key(small)
        assert key is not None and scale>0
        if key in seen:
            slot,prior_scale=seen[key]
            ratio=scale/prior_scale
        else:
            slot=len(compressed);ratio=Q(1)
            seen[key]=slot,scale
            compressed.append(dict(name=blk["name"],entries=small))
        target_maps.append((slot,ratio,keep,embed,len(keep)==len(mat)))
    for k,m in enumerate(maps):
        if m["kind"]=="constant_PSD":continue
        remap=target_maps[m["target"]]
        if remap is None:
            # Retain exact source pivots for every newly constant cone.
            mat=source["blocks"][m["source"]]["entries"]
            numeric=[]
            for row in mat:
                newrow=[cr.substitute(e,updates) for e in row]
                assert not any(v for e in newrow for v in e)
                numeric.append([e.get("",Q(0)) for e in newrow])
            maps[k]=dict(source=m["source"],kind="constant_PSD",pivots=conic.psd_pivots(numeric))
            continue
        slot,ratio,keep,embed,identity=remap
        if not identity:
            m["keep"]=[m["keep"][i] for i in keep]
            m["embedding"]=[[sum((a*embed[t][j] for t,a in enumerate(row) if a),Q(0))
                             for j in range(len(keep))] for row in m["embedding"]]
        m["target"]=slot
        m["scale"]*=ratio
    del target_maps
    represented=sum(m["kind"]=="principal_congruence" for m in maps)
    proof["counts"].update(removed_constant_cones=len(maps)-represented,
                           removed_duplicate_cones=represented-len(compressed),
                           removed_PSD_dimensions=sum(len(m["embedding"])-len(m["keep"]) for m in maps
                                                      if m["kind"]=="principal_congruence"))
    progress("child_target_constants_kernels_and_duplicate_rays_checked",before=len(blocks),after=len(compressed))
    blocks=compressed
    del compressed
    used={k for b in blocks for row in b["entries"] for e in row for k in e if k}
    free=[v for v in source["variables"] if updates[v]=={v:Q(1)}]
    removed={v for v in free if v not in used}
    if removed:
        updates={v:{k:a for k,a in e.items() if k not in removed} for v,e in updates.items()}
    proof.update(substitutions=updates,null_directions_fixed_zero=sorted(removed))
    proof["counts"]["eliminated_variables"]=len(history)
    target=conic.model([v for v in free if v in used],blocks)
    assert [m["source"] for m in maps]==list(range(len(source["blocks"])))
    cr.verify_pass(source,target,proof)
    progress("full_child_equivalence_replayed",variables=len(target["variables"]),cones=len(target["blocks"]))
    del blocks,source
    gc.collect()
    matrix_hash=digest(target); sub_hash=digest(updates)
    for f,v in (("compiled.exact.json",target),("reduction_proof.exact.json",proof),("substitutions.exact.json",updates)):
        conic.write_json(out/f,v)
    del proof,updates,history,maps,v
    gc.collect()
    chain=[dict(source_matrix_sha256=source_hash,target_matrix_sha256=matrix_hash,source_model=relative(original),
                target_model=relative(out/"compiled.exact.json"),proof=relative(out/"reduction_proof.exact.json"),
                proof_sha256=gate.file_digest(out/"reduction_proof.exact.json"),exact_equivalence_replayed=True)]
    report=dict(solver_ready=False,conditioning_and_native_preflight_still_required=True,frozen_input=relative(original),
                frozen_input_sha256=scientific_hash,prepared_matrix_sha256=matrix_hash,prepared_substitutions_sha256=sub_hash,
                compiled_variables=len(target["variables"]),compiled_cones=len(target["blocks"]),reduction_chain=chain,
                scientific_contract=contract,scientific_registration=registration,source_bindings=before,
                warm_parent_pass=relative(prepared/"result.json"),registered_extension_chain=[relative(p) for p in path],
                accepted_bounds_changed=False,geometric_constraints_added=False)
    try:audit=cr.audit(target)
    except cr.Contradiction as error:
        conic.write_json(out/"contradiction.exact.json",error.proof)
        report.update(status="EXACT_POST_REDUCTION_OBSTRUCTION_REQUIRES_CHAIN_REVIEW",presolve_fixed_point=False)
    else:
        conic.write_json(out/"fixed_point_audit.json",audit)
        report.update(status="EXACT_REDUCTION_FIXED_POINT" if audit["passed"] else "EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY",
                      presolve_fixed_point=audit["passed"])
        progress("post_pass_audit",fixed_point=audit["passed"],**audit["counts"])
    assert all(gate.file_digest(ROOT/k)==v for k,v in before.items())
    conic.write_json(out/"result.json",dict(report,elapsed_seconds=monotonic()-start))
    print(report["status"],flush=True)


if __name__=="__main__":main()
