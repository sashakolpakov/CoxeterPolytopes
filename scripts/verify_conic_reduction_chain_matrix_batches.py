"""Independently replay one complete matrix reduction in two watchdog batches.

Run both batches with --parent-lock. First pass --prepared DIR --output PART.
Then pass --prepared DIR --output FINAL --previous PART --checkpoint-ledger LEDGER.
The first receipt is non-authorizing. The final receipt still requires the
normal conditioning, post-conditioning audit and native preflight.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
import gc
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import monotonic

from solve_compact_distance_lp import ROOT, inherited_lock
from verify_conic_reduction_chain_20261125 import fractions

sys.path.insert(0,str(ROOT))
from research.global_formulation import cone_reduction as cr, conic, solver_gate as gate


def read(path):
    return json.loads(path.read_bytes())


def relative(path):
    return str(Path(path).resolve().relative_to(ROOT))


def model_digest(model):
    """Same sorted-key canonical JSON as conic.canonical, one block at a time."""
    digest=sha256(b"{")
    for i,key in enumerate(sorted(model)):
        if i:
            digest.update(b",")
        digest.update(conic.canonical(key)+b":")
        if key!="blocks":
            digest.update(conic.canonical(model[key]))
            continue
        digest.update(b"[")
        for j,block in enumerate(model[key]):
            if j:
                digest.update(b",")
            digest.update(conic.canonical(block))
        digest.update(b"]")
    digest.update(b"}")
    return digest.hexdigest()


def reconstruct(source,proof,nblocks):
    updates=proof["substitutions"]
    assert set(updates)==set(source["variables"])
    maps=proof["block_maps"]
    assert len(maps)==len(source["blocks"])
    blocks=[None]*nblocks
    for index,mapping in enumerate(maps):
        assert mapping["source"]==index
        if mapping["kind"]=="constant_PSD":
            continue
        assert mapping["kind"]=="principal_congruence" and mapping["scale"]>0
        target=mapping["target"]
        assert 0<=target<nblocks
        if blocks[target] is not None:
            # Subsequent presentations of this target, together with their
            # embeddings and every removed constant, are all checked in verify_pass.
            continue
        old=source["blocks"][index]
        keep=mapping["keep"]
        assert keep and len(set(keep))==len(keep) and all(0<=i<len(old["entries"]) for i in keep)
        matrix=[[cr.substitute(old["entries"][i][j],updates) for j in keep] for i in keep]
        if mapping["scale"]!=1:
            factor=F(1)/mapping["scale"]
            matrix=[[conic.times(factor,entry) for entry in row] for row in matrix]
        blocks[target]=dict(name=old["name"],entries=matrix)
    assert all(block is not None for block in blocks)
    free=[v for v in source["variables"] if updates[v]=={v:F(1)}]
    return conic.model(free,blocks)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions enabled")
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--prepared",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--previous",type=Path)
    parser.add_argument("--checkpoint-ledger",type=Path)
    args=parser.parse_args()
    prepared,out=[(ROOT/p).resolve() for p in (args.prepared,args.output)]
    if not prepared.is_relative_to(ROOT/"results") or out.exists() or out.parent!=prepared.parent:
        raise ValueError("Use a retained preparation and fresh sibling output")
    if bool(args.previous)!=bool(args.checkpoint_ledger):
        raise ValueError("Supply the checkpoint and its actual watchdog ledger together")
    start=monotonic()
    out.mkdir()
    def progress(stage,**fields):
        line=json.dumps(dict(stage=stage,elapsed_seconds=monotonic()-start,**fields))
        with (out/"progress.jsonl").open("a") as stream:
            stream.write(line+"\n")
        print(line,flush=True)

    receipt=prepared/"result.json"
    receipt_bytes=receipt.read_bytes()
    receipt_hash=sha256(receipt_bytes).hexdigest()
    prior=json.loads(receipt_bytes)
    assert prior["status"]=="EXACT_REDUCTION_FIXED_POINT" and prior["presolve_fixed_point"] is True
    assert prior["solver_ready"] is False
    chain=prior["reduction_chain"]
    item,=chain
    original=(ROOT/prior["frozen_input"]).resolve()
    compiled=prepared/"compiled.exact.json"
    proof_path=prepared/"reduction_proof.exact.json"
    inverse=prepared/"substitutions.exact.json"
    audit_path=prepared/"fixed_point_audit.json"
    bind_path=prepared/"source_bindings.json"
    reg=original.parent/"registration/result.json"
    assert original==prepared.parent/"model.json"
    assert item["source_model"]==relative(original) and item["target_model"]==relative(compiled)
    assert item["proof"]==relative(proof_path) and item["exact_equivalence_replayed"] is True
    assert read(bind_path)==prior["source_bindings"]
    runners=[ROOT/"scripts"/name for name in ("run_bounded_scientific_long_10gb_20261123.py",
                                               "run_bounded_scientific_long_5gb_20261122.py")]
    deps={relative(p) for p in [Path(__file__),receipt,original,compiled,proof_path,inverse,audit_path,
                                bind_path,reg,*runners]}
    deps.update(prior["source_bindings"])
    deps.update(prior["scientific_registration"]["bound_artifacts"])
    deps.update("scripts/"+name+".py" for name in ("solve_compact_distance_lp","verify_conic_reduction_chain_20261125"))
    deps.update("research/global_formulation/"+name+".py" for name in ("cone_reduction","conic","feasibility","solver_gate"))
    def bindings():
        assert all((ROOT/k).resolve().is_relative_to(ROOT) for k in deps)
        return {k:gate.file_digest(ROOT/k) for k in sorted(deps)}
    before=bindings()
    assert before[relative(receipt)]==receipt_hash
    assert all(before[k]==v for k,v in prior["source_bindings"].items())
    raw_source=before[relative(original)]
    assert raw_source==prior["frozen_input_sha256"] and before[relative(proof_path)]==item["proof_sha256"]
    registration=gate.check_registered_input(raw_source,reg)
    assert registration==prior["scientific_registration"]
    matrix_sha=item["target_matrix_sha256"]
    assert matrix_sha==prior["prepared_matrix_sha256"]
    canonical_source=item["source_matrix_sha256"]
    if "source_matrix_sha256" in prior:
        assert canonical_source==prior["source_matrix_sha256"]
    common=dict(frozen_input=relative(original),frozen_input_sha256=raw_source,
                source_matrix_sha256=canonical_source,prepared_matrix_sha256=matrix_sha,
                prepared_file_sha256=before[relative(compiled)],
                prepared_substitutions_sha256=prior["prepared_substitutions_sha256"],
                reduction_chain_sha256=conic.digest_bytes(conic.canonical(chain)),
                final_preparation_receipt_sha256=before[relative(receipt)],total_stages=1,
                scientific_registration=registration,scientific_contract=prior["scientific_contract"],
                solver_ready=False,accepted_bounds_changed=False)

    evidence={}
    if args.previous:
        prev=(ROOT/args.previous).resolve()
        ledger=(ROOT/args.checkpoint_ledger).resolve()
        assert prev.parent==prepared.parent and ledger.is_relative_to(ROOT/"results")
        stage1=prev/"result.json"
        evidence={relative(p):gate.file_digest(p) for p in (stage1,ledger)}
        record=read(ledger)
        assert record["status"]=="PASS_BOUNDED_RESEARCH_CHECK" and record["lock_owner"]=="wrapper"
        assert record["threads"]==1 and record["checker_sha256"]==before[relative(__file__)]
        assert record["runner_sha256"] in {before[relative(p)] for p in runners}
        assert record["command"]==[relative(__file__),"--prepared",relative(prepared),"--output",relative(prev)]
        last=json.loads(record["stdout"].strip().splitlines()[-1])
        assert last["stage"]=="target_checkpoint" and last["solver_ready"] is False
        assert last["sha256"]==evidence[relative(stage1)]
        saved=read(stage1)
        assert all(saved[k]==v for k,v in common.items()) and saved["bound_artifacts"]==before
        assert saved["status"]=="EXACT_REDUCTION_CHAIN_REPLAY_CHECKPOINT" and saved["verified_stages"]==0
        assert saved["all_original_coordinates_reconstructed"] is True
        assert saved["all_exact_reduction_proofs_verified"] is False
        assert saved["remaining"]=="full_source_faces_elimination_and_congruences"
        audit=saved["fixed_point_audit"]
        gate.require_clean_audit(audit)
        assert audit==read(audit_path)
        # Load the largest artifact first, before allocating the source and proof.
        target=conic.read_model(compiled)
        assert model_digest(target)==matrix_sha and not target["equations"] and not target["metadata"]
        assert len(target["blocks"])==prior["compiled_cones"] and len(target["variables"])==prior["compiled_variables"]
        assert saved["reconstructed_target_entries"]==sum(len(b["entries"])**2 for b in target["blocks"])
        progress("checkpoint_authenticated_and_compiled_target_reopened",cones=len(target["blocks"]))

    source=conic.read_model(original)
    assert model_digest(source)==canonical_source
    assert gate.scientific_contract(source)==common["scientific_contract"]
    proof=fractions(read(proof_path))
    assert proof["schema"]=="exact-cone-reduction-pass-v2"
    progress("scientific_source_and_proof_reopened",cones=len(source["blocks"]),coordinates=len(source["variables"]))
    if not args.previous:
        target=reconstruct(source,proof,prior["compiled_cones"])
        assert len(target["variables"])==prior["compiled_variables"] and model_digest(target)==matrix_sha
        entries=sum(len(b["entries"])**2 for b in target["blocks"])
        progress("all_target_entries_reconstructed",cones=len(target["blocks"]),entries=entries)
        expected={v:{w:F(c) for w,c in row.items()} for v,row in read(inverse).items()}
        assert set(expected)==set(source["variables"])
        assert conic.digest_bytes(conic.canonical(expected))==common["prepared_substitutions_sha256"]
        for v in source["variables"]:
            assert cr.substitute({v:F(1)},proof["substitutions"])==expected[v]
        del source,proof,expected
        gc.collect()
        audit=cr.audit(target)
        gate.require_clean_audit(audit)
        assert audit==read(audit_path)
        progress("all_original_coordinates_and_fixed_point_audited",**audit["counts"])
        assert bindings()==before and gate.check_registered_input(raw_source,reg)==registration
        checkpoint=out/"result.json"
        conic.write_json(checkpoint,dict(common,status="EXACT_REDUCTION_CHAIN_REPLAY_CHECKPOINT",
            verified_stages=0,all_exact_reduction_proofs_verified=False,all_original_coordinates_reconstructed=True,
            reconstructed_target_entries=entries,remaining="full_source_faces_elimination_and_congruences",
            fixed_point_audit=audit,bound_artifacts=before,elapsed_seconds=monotonic()-start))
        progress("target_checkpoint",sha256=gate.file_digest(checkpoint),solver_ready=False)
        return

    checks=cr.verify_pass(source,target,proof)
    assert checks==dict(all_source_constraints_accounted_for=True,all_congruences_verified_exactly=True,
                        all_face_equations_have_positive_source_proofs=True)
    assert bindings()==before and gate.check_registered_input(raw_source,reg)==registration
    assert all(gate.file_digest(ROOT/k)==v for k,v in evidence.items())
    result=dict(common,status="EXACT_CONIC_REDUCTION_CHAIN_VERIFIED",presolve_fixed_point=True,
                verified_stages=1,stages=1,replay_method="single_stage_matrix_v2_two_batches",
                all_exact_reduction_proofs_verified=True,all_original_coordinates_reconstructed=True,
                reconstructed_target_entries=saved["reconstructed_target_entries"],
                fixed_point_audit=audit,checks=checks,bound_artifacts=before|evidence,elapsed_seconds=monotonic()-start)
    conic.write_json(out/"result.json",result)
    progress("complete",status=result["status"],solver_ready=False,**checks)


if __name__=="__main__":
    main()
