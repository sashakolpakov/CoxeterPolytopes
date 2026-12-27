"""Full reduction-chain replay for one scalar v2 stage using indexed storage.

Specialize verify_conic_reduction_chain_20261125.py to a canonical scalar
input and a single complete stage. The input is read as sparse arrays. Each
reduced block is independently computed from the source and compared with
its exact serialization before the saved file can be used for indexing.
No checkpoint or earlier reconstruction receipt is accepted as a proof.
Conditioning, its second audit and native preflight are still compulsory.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import gc
import json
import os
import time

from replay_compact_angular_packed import load_proof, reconstruct
from prepare_compact_angular_packed import ROOT, conic, cr, file, gate, packed, read


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    parser = ArgumentParser()
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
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
    with compiled.open("rb") as f:
        # Compute every principal image from P, comparing all target bytes
        # including names, variable order, empty equations and end of file.
        Q = reconstruct(P, proof, f)
        assert len(Q["variables"]) == prior["compiled_variables"]
        assert len(Q["blocks"]) == prior["compiled_cones"]
        length = f.tell()
        assert length == compiled.stat().st_size
        progress("target_reconstructed", size=length, variables=len(Q["variables"]), cones=len(Q["blocks"]))
        checks = cr.verify_pass(P, Q, proof)
        assert checks == dict(all_source_constraints_accounted_for=True,
                              all_congruences_verified_exactly=True,
                              all_face_equations_have_positive_source_proofs=True)
        progress("all_maps_checked", **checks)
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
    result = dict(status="EXACT_CONIC_REDUCTION_CHAIN_VERIFIED", solver_ready=False,
                  replay_method="single_stage_scalar_v2_streamed", verified_stages=1, total_stages=1, stages=1,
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
