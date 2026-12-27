"""Reuse positive scalar face proofs by checking one circuit on the target.

New equalities or inequalities never enter the target through this file.
For rows g_j >= 0, write v_j for their images modulo the original
equalities. If y > 0 on a support S and sum y_j v_j = 0, all rows in S
vanish. The next round supplies a positive sum which vanishes modulo S.
Cancel it by a signed combination of rows in S, then add a sufficiently
large multiple of y. The result has strictly positive weights on the
union and vanishes modulo only the original equalities.

The previous checkpoint suggests the support and coefficients only. The
standard face checker verifies the union on this actual input and the
standard discovery routine tests for more faces. Full pass verification,
chain replay and a post-conditioning audit are still required.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import gc
import json
import os
import time

from prepare_compact_angular_pass import ROOT, conic, cr, file, fractions, gate, read


def combine(row, factor, other):
    """In-place exact sparse addition."""
    for key, value in other.items():
        value = row.get(key, 0) + factor * value
        if value:
            row[key] = value
        else:
            row.pop(key, None)


def reduce_row(row, basis):
    trace = []
    while row:
        key = min(row)
        if key not in basis:
            break
        factor = row[key]
        trace.append((key, factor))
        combine(row, -factor, basis[key])
    return trace


def cancellation(residual, images, support):
    """Express the negative residual on the previous support, in Q."""
    if not residual:
        return {}
    basis = {}
    pivots = {}
    for ref in sorted(support, key=lambda i: (len(images[i]), i)):
        row = images[ref].copy()
        trace = reduce_row(row, basis)
        if row:
            key = min(row)
            scale = row[key]
            basis[key] = {j: x/scale for j, x in row.items()}
            assert basis[key][key] == 1
            pivots[key] = ref, scale, trace
    row = {j: -v for j, v in residual.items()}
    costs = Counter(dict(reduce_row(row, basis)))
    assert not row, "Imported face combination does not follow on this model"
    prices = {}
    for key in reversed(pivots):
        if costs[key]:
            ref, scale, trace = pivots[key]
            price = costs[key] / scale
            prices[ref] = price
            for j, v in trace:
                costs[j] -= price * v
    return prices


def aggregate(problem, subs, rounds):
    prices = {}
    images = {}
    for item in rounds:
        new = Counter()
        residual = {}
        for proof in item["faces"]:
            assert proof["kind"] == "positive_zero_sum"
            for (i, diagonal), w in proof["combination"]:
                assert diagonal == 0 and w > 0 and 0 <= i < len(problem["blocks"])
                new[i] += Q(w)
        assert new
        for i, w in new.items():
            if i not in images:
                images[i] = cr.substitute(cr.test_row(problem, (i, 0)), subs)
            combine(residual, w, images[i])
        correction = cancellation(residual, images, prices)
        factor = 1 + max([0] + [-v/prices[i] for i, v in correction.items()])
        prices = {i: factor*v + correction.get(i, 0) for i, v in prices.items()}
        combine(prices, 1, new)
        assert set(prices) == set(images) and min(prices.values()) > 0
    witness = [dict(kind="positive_zero_sum",
                    combination=[([i, 0], w) for i, w in prices.items()])]
    allowed = cr.verify_source_faces(problem, witness, subs)
    additions = {}
    for step in rounds:
        for q in step["inferred_equations"]:
            key = conic.canonical(q)
            assert key in allowed
            if cr.substitute(q, subs):
                additions[key] = q
    stages = [dict(faces=witness, inferred_equations=list(additions.values()))] if additions else []
    return stages, len(prices)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    p = ArgumentParser()
    p.add_argument("--model", required=True, type=Path)
    p.add_argument("--from-faces", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    folder, prev, out = [(ROOT / x).resolve() for x in (args.model, args.from_faces, args.output)]
    assert folder.is_relative_to(ROOT / "results") and out.parent == folder and not out.exists()
    assert prev.is_relative_to(ROOT / "results") and prev.parent.parent == folder.parent
    t0 = time.monotonic()
    out.mkdir()

    def progress(stage, **kwargs):
        record = dict(stage=stage, elapsed_seconds=time.monotonic()-t0, **kwargs)
        with (out / "progress.jsonl").open("a") as stream:
            stream.write(json.dumps(record)+"\n")
        print(json.dumps(record), flush=True)

    original = folder / "model.json"
    reg = folder / "registration/result.json"
    record = read(prev / "result.json")
    assert record["status"] == "EXACT_FACE_CHECKPOINT_NOT_SOLVER_READY" and not record["solver_ready"]
    refs = {file(x) for x in (original, reg, Path(__file__), prev / "result.json", prev / "rounds.exact.json")}
    refs.update(record["source_bindings"])
    refs.update(("scripts/prepare_compact_angular_pass.py", "scripts/verify_conic_reduction_chain_20261125.py"))
    refs.update("research/global_formulation/"+x for x in (
        "conic.py", "cone_reduction.py", "solver_gate.py", "feasibility.py", "constraint_policy.json"))

    def bind():
        return {f: gate.file_digest(ROOT/f) for f in sorted(refs)}
    before = bind()
    conic.write_json(out / "source_bindings.json", before)
    assert all(before[f] == h for f, h in record["source_bindings"].items())
    assert before[file(prev / "rounds.exact.json")] == record["rounds_sha256"]
    digest = before[file(original)]
    registration = gate.check_registered_input(digest, reg)
    assert registration["kind"] == "checked_constraint_extension"
    P = conic.read_model(original)
    assert P["metadata"]["regime"] == "angle" and all(len(b["entries"]) == 1 for b in P["blocks"])
    contract = gate.scientific_contract(P)
    assert contract["threshold"] == record["scientific_contract"]["threshold"]
    assert contract["intrinsic_feature_coordinates"] == 26
    source = conic.digest_bytes(conic.canonical(P))
    old = fractions(read(prev / "rounds.exact.json"))
    assert len(old) == record["rounds"] > 0
    progress("loaded_source", rounds=len(old), variables=len(P["variables"]), cones=len(P["blocks"]))
    u, history = cr.linear_elimination(P["variables"], P["equations"])
    start_rank = len(history)
    del history
    rounds, used = aggregate(P, u, old)
    del old, u
    gc.collect()
    added = [row for item in rounds for row in item["inferred_equations"]]
    progress("positive_combination_verified", source_cones=used, inferred=len(added))
    v, history = cr.linear_elimination(P["variables"], P["equations"]+added)
    rank = len(history)
    assert (rank > start_rank) == bool(added)
    del history
    progress("elimination_checked", original_rank=start_rank, rank=rank)
    mapped, proofs = cr.discover(P, v)
    complete = not mapped
    if not complete:
        allowed = cr.verify_source_faces(P, proofs, v)
        extra = [q for q in allowed.values() if cr.substitute(q, v)]
        assert extra
        rounds.append(dict(faces=proofs, inferred_equations=extra))
        progress("additional_face_detected", inferred=len(extra))
    conic.write_json(out / "rounds.exact.json", rounds)
    assert bind() == before and registration == gate.check_registered_input(digest, reg)
    data = dict(status="EXACT_FACE_CHECKPOINT_NOT_SOLVER_READY", closure_complete=complete,
        solver_ready=False, presolve_fixed_point=False, rounds=len(rounds),
        rounds_sha256=gate.file_digest(out / "rounds.exact.json"),
        source_bindings=before, frozen_input=file(original), frozen_input_sha256=digest,
        source_matrix_sha256=source, scientific_contract=contract, scientific_registration=registration,
        accepted_bounds_changed=False, geometric_constraints_added=False, imported_rounds=record["rounds"],
        positive_combination_size=used, verified_rank_before_discovery=rank, elapsed_seconds=time.monotonic()-t0)
    conic.write_json(out / "result.json", data)
    progress("checkpoint_written", rounds=len(rounds), closure_complete=complete)


if __name__ == "__main__":
    main()
