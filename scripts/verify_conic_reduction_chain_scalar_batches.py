"""Independent exact scalar replay in two bounded batches for one v2 stage.

First reconstruct every target byte and coordinate and repeat the fixed-point
audit. Then authenticate that checkpoint using its actual watchdog record,
reload the same original, reduction proof and target, and run the complete
source-face, elimination and congruence verifier. Neither batch permits
solver use without the subsequent conditioning, audit and preflight.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import gc
import json
import os
import time

from prepare_compact_angular_checkpoint import index_target, Table

from replay_compact_angular_packed import load_proof, reconstruct
from prepare_compact_angular_packed import ROOT, conic, cr, file, gate, packed, read


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    parser = ArgumentParser()
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--previous", type=Path)
    parser.add_argument("--checkpoint-ledger", type=Path)
    args = parser.parse_args()
    assert bool(args.previous) == bool(args.checkpoint_ledger)
    prepared, out = [(ROOT / p).resolve() for p in (args.prepared, args.output)]
    if not prepared.is_relative_to(ROOT / "results") or out.parent != prepared.parent or out.exists():
        raise ValueError("Use a retained preparation and fresh output")
    out.mkdir()
    start = time.monotonic()

    def progress(stage, **fields):
        record = dict(stage=stage, elapsed_seconds=time.monotonic()-start, **fields)
        with (out / "progress.jsonl").open("a") as stream:
            stream.write(json.dumps(record)+"\n")
        print(json.dumps(record), flush=True)

    receipt = prepared / "result.json"
    receipt_hash = gate.file_digest(receipt)
    prior = read(receipt)
    assert prior["status"] == "EXACT_REDUCTION_FIXED_POINT"
    assert prior["presolve_fixed_point"] is True and prior["solver_ready"] is False
    chain = prior["reduction_chain"]
    assert isinstance(chain, list) and len(chain) == 1
    item, = chain
    chain_hash = conic.digest_bytes(conic.canonical(chain))
    original = prepared.parent / "model.json"
    reg = original.parent / "registration/result.json"
    compiled = prepared / "compiled.exact.json"
    inverse = prepared / "substitutions.exact.json"
    proof_path = prepared / "reduction_proof.exact.json"
    audit_path = prepared / "fixed_point_audit.json"
    assert file(original) == prior["frozen_input"] == item["source_model"]
    assert file(proof_path) == item["proof"] and file(compiled) == item["target_model"]
    paths = {file(p) for p in (Path(__file__), original, reg, compiled, inverse, receipt, proof_path, audit_path)}
    paths.update(prior["source_bindings"])
    runner = ROOT / "scripts/run_bounded_scientific_long_5gb_20261122.py"
    paths.update([file(runner), "scripts/prepare_compact_angular_checkpoint.py",
                  "scripts/verify_conic_reduction_chain_streamed.py"])
    paths.update("scripts/"+s+".py" for s in ("verify_conic_reduction_chain_20261125",
                 "compact_angular_stream", "fold_compact_angular_faces", "fold_compact_angular_packed",
                 "prepare_compact_angular_pass", "prepare_compact_angular_packed", "replay_compact_angular_packed"))
    paths.update("research/global_formulation/"+s+".py" for s in
                 ("conic", "cone_reduction", "feasibility", "solver_gate"))

    def bind():
        assert all((ROOT / k).resolve().is_relative_to(ROOT) for k in paths)
        return {k: gate.file_digest(ROOT / k) for k in sorted(paths)}

    before = bind()
    assert before[file(receipt)] == receipt_hash
    assert all(before[k] == sha for k, sha in prior["source_bindings"].items())
    assert before[file(proof_path)] == item["proof_sha256"]
    src = before[file(original)]
    assert src == prior["frozen_input_sha256"] == item["source_matrix_sha256"] == prior["source_matrix_sha256"]
    assert before[file(compiled)] == item["target_matrix_sha256"] == prior["prepared_matrix_sha256"]
    registration = gate.check_registered_input(src, reg)
    assert registration == prior["scientific_registration"]
    # packed requires a canonical stream and exact rational round trips for
    # every coefficient. Symbols must be registered and blocks are 1 by 1.
    P = packed(original, src)
    contract = gate.scientific_contract(P)
    assert contract == prior["scientific_contract"] and contract["intrinsic_feature_coordinates"] == 26
    proof = load_proof(proof_path)
    assert len(proof["block_maps"].indices) == len(P["blocks"])
    progress("source_and_proof_loaded", variables=len(P["variables"]), cones=len(P["blocks"]))
    if not args.previous:
        with compiled.open("rb") as f:
            # Compute every principal image from P, comparing all target bytes
            # including names, variable order, empty equations and end of file.
            Q = reconstruct(P, proof, f)
            assert len(Q["variables"]) == prior["compiled_variables"]
            assert len(Q["blocks"]) == prior["compiled_cones"]
            length = f.tell()
            assert length == compiled.stat().st_size
            progress("target_reconstructed", size=length, variables=len(Q["variables"]), cones=len(Q["blocks"]))
            # The prior map in a one-stage replay is the original identity.
            expected = {v: {w: F(x) for w, x in a.items()} for v, a in read(inverse).items()}
            assert set(P["variables"]) == set(expected)
            for v in P["variables"]:
                if cr.substitute({v: F(1)}, proof["substitutions"]) != expected[v]:
                    raise ValueError("Changed original coordinate "+v)
            assert conic.digest_bytes(conic.canonical(expected)) == prior["prepared_substitutions_sha256"]
            progress("coordinates_verified", count=len(expected))
            del proof, expected, P
            gc.collect()
            audit = cr.audit(Q)
            gate.require_clean_audit(audit)
            assert audit == read(audit_path)
        assert bind() == before and gate.check_registered_input(src, reg) == registration
        checkpoint = out/"result.json"
        conic.write_json(checkpoint, dict(status="EXACT_REDUCTION_CHAIN_REPLAY_CHECKPOINT",
            solver_ready=False, verified_stages=0, total_stages=1,
            all_exact_reduction_proofs_verified=False, remaining="source_faces_elimination_and_congruences",
            reduction_chain_sha256=chain_hash, frozen_input_sha256=src,
            final_preparation_receipt_sha256=receipt_hash, scientific_contract=contract,
            prepared_matrix_sha256=before[file(compiled)], all_target_bytes_reconstructed=length,
            all_original_coordinates_reconstructed=True, fixed_point_audit=audit,
            prepared_substitutions_sha256=prior["prepared_substitutions_sha256"],
            bound_artifacts=before, accepted_bounds_changed=False))
        progress("target_checkpoint", sha256=gate.file_digest(checkpoint), solver_ready=False)
        return

    prev = (ROOT/args.previous).resolve()
    ledger = (ROOT/args.checkpoint_ledger).resolve()
    assert prev.parent == prepared.parent and ledger.is_relative_to(ROOT/"results")
    checkpoint = prev/"result.json"
    evidence = {file(p): gate.file_digest(p) for p in (ledger, checkpoint)}
    record = read(ledger)
    assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK" and record["threads"] == 1
    assert record["lock_owner"] == "wrapper"
    assert record["checker_sha256"] == before[file(Path(__file__))]
    assert record["runner_sha256"] == before[file(runner)]
    assert record["command"] == [file(Path(__file__)), "--prepared", file(prepared), "--output", file(prev)]
    last = json.loads(record["stdout"].strip().splitlines()[-1])
    assert last["stage"] == "target_checkpoint" and last["solver_ready"] is False
    assert last["sha256"] == evidence[file(checkpoint)]
    replay = read(checkpoint)
    assert replay["status"] == "EXACT_REDUCTION_CHAIN_REPLAY_CHECKPOINT"
    assert replay["solver_ready"] is False and replay["all_exact_reduction_proofs_verified"] is False
    assert replay["remaining"] == "source_faces_elimination_and_congruences"
    assert replay["bound_artifacts"] == before and replay["scientific_contract"] == contract
    assert replay["reduction_chain_sha256"] == chain_hash and replay["frozen_input_sha256"] == src
    assert replay["final_preparation_receipt_sha256"] == receipt_hash
    assert replay["all_original_coordinates_reconstructed"] is True
    assert replay["prepared_substitutions_sha256"] == prior["prepared_substitutions_sha256"]
    assert replay["prepared_matrix_sha256"] == before[file(compiled)]
    length = compiled.stat().st_size
    assert length == replay["all_target_bytes_reconstructed"]
    audit = replay["fixed_point_audit"]
    gate.require_clean_audit(audit)
    assert audit == read(audit_path)
    Q, offsets = index_target(compiled, before[file(compiled)])
    with compiled.open("rb") as f:
        Q["blocks"] = Table(f, offsets)
        assert len(Q["variables"]) == prior["compiled_variables"] and Q["schema"] == P["schema"]
        assert len(Q["blocks"]) == prior["compiled_cones"]
        progress("target_reopened", bytes=length, cones=len(Q["blocks"]))
        checks = cr.verify_pass(P, Q, proof)
        assert checks == dict(all_source_constraints_accounted_for=True,
                              all_congruences_verified_exactly=True,
                              all_face_equations_have_positive_source_proofs=True)
        progress("all_maps_checked", **checks)
    assert bind() == before and gate.check_registered_input(src, reg) == registration
    assert all(gate.file_digest(ROOT/k) == h for k, h in evidence.items())
    before.update(evidence)
    result = dict(status="EXACT_CONIC_REDUCTION_CHAIN_VERIFIED", solver_ready=False,
                  replay_method="single_stage_scalar_v2_two_batches", verified_stages=1, total_stages=1, stages=1,
                  frozen_input=file(original), frozen_input_sha256=src, reduction_chain_sha256=chain_hash,
                  final_preparation_receipt_sha256=receipt_hash, presolve_fixed_point=True,
                  prepared_matrix_sha256=before[file(compiled)], all_target_bytes_reconstructed=length,
                  prepared_substitutions_sha256=prior["prepared_substitutions_sha256"],
                  all_exact_reduction_proofs_verified=True, all_original_coordinates_reconstructed=True,
                  scientific_contract=contract, scientific_registration=registration, fixed_point_audit=audit,
                  bound_artifacts=before, checks=checks, accepted_bounds_changed=False,
                  elapsed_seconds=time.monotonic()-start)
    conic.write_json(out / "result.json", result)
    progress("complete", status=result["status"], solver_ready=False)


if __name__ == "__main__":
    main()
