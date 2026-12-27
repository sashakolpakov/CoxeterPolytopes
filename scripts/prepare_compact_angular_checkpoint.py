"""Prepare a large scalar reduction in two separately guarded batches.

The draft consists of a proposed matrix and a v2 proof. It has no authority
to certify a reduction. A fresh batch rereads the frozen model, checks the
whole proof with the ordinary pass verifier and runs the fixed-point audit.
An independent full chain replay and conditioned preflight still follow.
"""
from argparse import ArgumentParser
from array import array
from pathlib import Path
import gc
import json
import os
import time

from prepare_compact_angular_packed import (
    ROOT, Table, conic, construct, cr, file, fractions, gate, number, packed, read, write_proof,
)
from replay_compact_angular_packed import load_proof
import compact_angular_stream as stream


def index_target(path, digest):
    """Check the canonical bytes and retain offsets only for the scalar audit."""
    offsets = array("Q")
    prefix = '{"blocks":['
    at = len(prefix)
    with path.open(encoding="ascii", newline="") as f:
        reader = stream.Reader(f)
        assert reader.accept(prefix)
        for block in reader.array_items():
            assert set(block) == {"name", "entries"} and isinstance(block["name"], str)
            [[q]] = block["entries"]
            assert isinstance(q, dict) and q and all(
                isinstance(v, str) and v != "0" and str(number(v)) == v for v in q.values())
            offsets.append(at)
            at += len(stream.encoded(block))+1
        assert offsets and reader.accept(',"equations":[],')
        offsets.append(at)
        tail = reader.tail()
        assert reader.digest.hexdigest() == digest and tail["metadata"] == {}
        assert isinstance(tail["variables"], list) and tail["variables"]
    with path.open("rb") as f:
        f.seek(at-1)
        assert f.read() == b'],"equations":[],'+conic.canonical(tail)[1:]
    return dict(tail, equations=[]), offsets


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared watchdog with assertions")
    p = ArgumentParser()
    for name in ("model", "faces", "output"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--draft", type=Path)
    args = p.parse_args()
    start = time.monotonic()
    model, faces, out = [(ROOT / x).resolve() for x in (args.model, args.faces, args.output)]
    assert model.is_relative_to(ROOT / "results") and faces.parent == out.parent == model
    draft = (ROOT / args.draft).resolve() if args.draft else out
    assert draft.parent == model and not out.exists()
    out.mkdir()

    def progress(stage, **fields):
        info = dict(stage=stage, elapsed_seconds=time.monotonic()-start, **fields)
        with (out / "progress.jsonl").open("a") as f:
            f.write(json.dumps(info)+"\n")
        print(json.dumps(info), flush=True)

    original, reg = model / "model.json", model / "registration/result.json"
    state, source = faces / "result.json", faces / "rounds.exact.json"
    state_hash = gate.file_digest(state)
    record = read(state)
    assert record["status"] == "EXACT_FACE_CHECKPOINT_NOT_SOLVER_READY"
    assert record["solver_ready"] is False and record["closure_complete"] is True
    paths = {file(x) for x in (original, reg, state, source, Path(__file__))}
    paths.update(record["source_bindings"])
    paths.update("scripts/"+s+".py" for s in (
        "compact_angular_stream", "fold_compact_angular_faces", "fold_compact_angular_packed",
        "prepare_compact_angular_pass", "prepare_compact_angular_packed",
        "replay_compact_angular_packed",
        "verify_conic_reduction_chain_20261125"))
    paths.update("research/global_formulation/"+s for s in (
        "conic.py", "cone_reduction.py", "feasibility.py", "solver_gate.py", "constraint_policy.json"))

    def bind():
        assert all((ROOT / k).resolve().is_relative_to(ROOT) for k in paths)
        return {k: gate.file_digest(ROOT / k) for k in sorted(paths)}

    dest, proof_path = draft / "compiled.exact.json", draft / "reduction_proof.exact.json"
    receipt = draft / "result.json"
    if args.draft:
        paths.update(map(file, (dest, proof_path, receipt)))
    before = bind()
    assert before[file(state)] == state_hash and before[file(source)] == record["rounds_sha256"]
    assert all(before[k] == v for k, v in record["source_bindings"].items())
    digest = before[file(original)]
    assert digest == record["frozen_input_sha256"] == record["source_matrix_sha256"]
    registration = gate.check_registered_input(digest, reg)
    assert registration["kind"] == "checked_constraint_extension"
    assert registration == record["scientific_registration"]
    conic.write_json(out / "source_bindings.json", before)
    P = packed(original, digest)
    contract = gate.scientific_contract(P)
    assert P["metadata"]["regime"] == "angle" and contract == record["scientific_contract"]
    assert contract["intrinsic_feature_coordinates"] == 26
    rounds = fractions(read(source))
    assert len(rounds) == record["rounds"]
    progress("loaded_source", variables=len(P["variables"]), cones=len(P["blocks"]))
    status = "SCALAR_DRAFT_NOT_SOLVER_READY"

    if not args.draft:
        tail, offsets, proof = construct(P, rounds, dest, progress)
        assert len(proof["elimination"]) == record["verified_rank_before_discovery"]
        write_proof(proof_path, proof)
        assert bind() == before and registration == gate.check_registered_input(digest, reg)
        conic.write_json(receipt, dict(
            status=status, solver_ready=False, presolve_fixed_point=False, accepted_bounds_changed=False,
            frozen_input_sha256=digest, source_bindings=before, matrix_sha256=gate.file_digest(dest),
            proof_sha256=gate.file_digest(proof_path), variables=len(tail["variables"]), cones=len(offsets)-1,
            verification_required=True, elapsed_seconds=time.monotonic()-start))
        progress("draft_written", status=status)
        return

    candidate = read(receipt)
    assert candidate["status"] == status and candidate["solver_ready"] is False
    assert candidate["frozen_input_sha256"] == digest
    assert candidate["source_bindings"] == {k: v for k, v in before.items()
                                             if k not in {file(x) for x in (dest, proof_path, receipt)}}
    target = before[file(dest)]
    assert target == candidate["matrix_sha256"] and before[file(proof_path)] == candidate["proof_sha256"]
    proof = load_proof(proof_path)
    assert proof["face_rounds"] == rounds
    assert len(proof["elimination"]) == record["verified_rank_before_discovery"]
    assert len(proof["block_maps"].indices) == len(P["blocks"])
    C, offsets = index_target(dest, target)
    target_stream = dest.open("rb")
    C["blocks"] = Table(target_stream, offsets)
    nv, nc = len(C["variables"]), len(C["blocks"])
    assert (nv, nc) == (candidate["variables"], candidate["cones"])
    assert len(set(C["variables"])) == nv and C["schema"] == P["schema"]
    progress("read_candidate", variables=nv, cones=nc)
    verified = cr.verify_pass(P, C, proof)
    assert verified == dict(all_source_constraints_accounted_for=True,
                            all_congruences_verified_exactly=True,
                            all_face_equations_have_positive_source_proofs=True)
    progress("pass_equivalence_verified", **verified)
    subs = proof["substitutions"]
    assert set(subs) == set(P["variables"])
    conic.write_json(out / "substitutions.exact.json", subs)
    sub_digest = conic.digest_bytes(conic.canonical(subs))
    del P, rounds, proof, subs
    gc.collect()
    audit = cr.audit(C)
    target_stream.close()
    conic.write_json(out / "fixed_point_audit.json", audit)
    progress("post_pass_audit", fixed_point=audit["passed"], **audit["counts"])
    # Give the verified immutable bytes their standard names without making
    # second copies. Both names remain hash-bound in the release checks.
    for f in (dest, proof_path):
        assert f.is_file() and not f.is_symlink()
        os.link(f, out / f.name, follow_symlinks=False)
        assert gate.file_digest(out / f.name) == before[file(f)]
    assert before == bind() and registration == gate.check_registered_input(digest, reg)
    chain = [dict(source_matrix_sha256=digest, target_matrix_sha256=target,
                  source_model=file(original), target_model=file(out / dest.name),
                  proof=file(out / proof_path.name), proof_sha256=before[file(proof_path)],
                  exact_equivalence_replayed=True)]
    status = "EXACT_REDUCTION_FIXED_POINT" if audit["passed"] else "EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY"
    result = dict(status=status, frozen_input=file(original), frozen_input_sha256=digest,
                  source_matrix_sha256=digest, source_bindings=before, scientific_contract=contract,
                  scientific_registration=registration, solver_ready=False, accepted_bounds_changed=False,
                  geometric_constraints_added=False, presolve_fixed_point=audit["passed"],
                  conditioning_and_native_preflight_still_required=True, prepared_matrix_sha256=target,
                  prepared_substitutions_sha256=sub_digest, compiled_variables=nv, compiled_cones=nc,
                  reduction_chain=chain, elapsed_seconds=time.monotonic()-start)
    conic.write_json(out / "result.json", result)
    progress("checkpoint_written", status=status)


if __name__ == "__main__":
    main()
