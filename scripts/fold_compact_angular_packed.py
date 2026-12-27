"""Low-memory search for positive scalar circuits in a registered angular LP.

Only a checkpoint. The unmodified pass, reduction-chain replay, conditioned
audit and preflight must still run on the original input. No model edits.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import gc
import json
import os
import time

import compact_angular_stream as stream
from fold_compact_angular_faces import ROOT, aggregate, conic, cr, file, fractions, gate, read


class Blocks:
    """Only reconstruct the exact entries needed by the current row."""
    def __init__(self, rows, labels, names):
        self.rows, self.labels, self.names = rows, labels, names

    def __len__(self):
        return len(self.labels)

    def form(self, i):
        row, c = self.rows[i]
        q = {self.names[j]: v for j, v in row.items()}
        if c:
            q[""] = c
        return q

    def __getitem__(self, i):
        return dict(name=self.labels[i], entries=[[self.form(i)]])


def packed(path, digest):
    # Reader checks canonical JSON byte for byte. Coefficients must also
    # round-trip through Q without changes or dropped explicit zeros.
    rows, labels = stream.Packed(), []

    def append(line):
        assert isinstance(line, dict) and "0" not in line.values()
        assert all(isinstance(s, str) for s in line.values())
        rows.append(line)

    with path.open(encoding="ascii", newline="") as f:
        reader = stream.Reader(f)
        assert reader.accept('{"blocks":[')
        for block in reader.array_items():
            assert set(block) == {"name", "entries"} and isinstance(block["name"], str)
            assert isinstance(block["entries"], list) and all(isinstance(row, list) for row in block["entries"])
            [[q]] = block["entries"]
            append(q)
            labels.append(block["name"])
        assert reader.accept(',"equations":[')
        for q in reader.array_items():
            append(q)
        assert reader.accept(",")
        rest = reader.tail()
        assert reader.digest.hexdigest() == digest
    assert rest["schema"] == "coxeter-global-affine-sdp-v1"
    assert isinstance(rest["variables"], list) and isinstance(rest["metadata"], dict)
    assert all(str(rows.numbers[j]) == s for s, j in rows.lookup.items())
    rows.finish(rest["variables"])
    blocks = Blocks(rows, labels, rest["variables"])
    equations = [blocks.form(j) for j in range(len(labels), len(rows))]
    assert len(equations) == len(rest["metadata"]["equality_labels"])
    return dict(rest, blocks=blocks, equations=equations)


def circuits(P, subs):
    """Scan for opposite rays and sums with unit rows, retaining only indices.

    Each free variable has its own positive unit. A negative unit will
    therefore force another round by itself. In its absence all available
    units have positive sign. A nonconstant row cancellable by such units
    has all variable coefficients negative and zero constant. The sole
    nonzero constant in an angular input is positive and cannot cancel.
    Exact scalar pass verification and the ordinary audit follow separately.
    """
    blocks = P["blocks"]
    free = {v for v, q in subs.items() if q == {v: Q(1)}}
    unit = {}
    for i in range(len(blocks)):
        row, c = blocks.rows[i]
        if len(row) == 1 and not c:
            j, a = next(iter(row.items()))
            if a == 1:
                unit[blocks.names[j]] = (i, 0)
    assert free <= unit.keys()
    seen, proofs = {}, []

    def image(i):
        return cr.substitute(blocks.form(i), subs)

    for i in range(len(blocks)):
        q = image(i)
        if not q:
            continue
        if "" in q:
            assert q[""] > 0
            continue
        assert q.keys() <= free
        a = q[min(q)]
        if a < 0 and all(v < 0 for v in q.values()):
            combination = [((i, 0), Q(1))] + [(unit[k], -v) for k, v in q.items()]
            proofs.append(dict(kind="positive_zero_sum", combination=combination))
            # The row vanishes already. If it has an opposite, its
            # opposite vanishes modulo these same raw equations.
            continue
        if len(q) == 1 or all(v > 0 for v in q.values()):
            continue
        # Hash buckets are an index only. Retain collisions and compare
        # rational rows in full before claiming a proportionality.
        key = hash(tuple((k, q[k]/a) for k in sorted(q)))
        for j in seen.get((key, a < 0), ()):
            old = image(j)
            b = old[min(old)]
            if q == conic.times(a/b, old):
                assert a/b < 0
                proofs.append(dict(kind="positive_zero_sum",
                                   combination=[((j, 0), -a/b), ((i, 0), Q(1))]))
                break
        seen.setdefault((key, a > 0), []).append(i)
    return proofs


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
    refs.update(("scripts/fold_compact_angular_faces.py", "scripts/compact_angular_stream.py"))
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
    P = packed(original, digest)
    assert P["metadata"]["regime"] == "angle"
    contract = gate.scientific_contract(P)
    assert contract["threshold"] == record["scientific_contract"]["threshold"]
    assert contract["intrinsic_feature_coordinates"] == 26
    source = digest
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
    proofs = circuits(P, v)
    complete = not proofs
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
