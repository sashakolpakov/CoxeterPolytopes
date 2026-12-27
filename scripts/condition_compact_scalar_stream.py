"""First scalar conditioning pass, streaming each checked group to disk.

Use --prepared PASS --verified REPLAY --reference POINT --output FRESH
under the one-thread long 5 GB watchdog with --parent-lock. The downstream
audit authenticates the final progress line against the watchdog ledger,
then checks source_bindings(verified, reference, solver_gate). This is
exactly the source set of export_ready_compact_scalar_batches.py plus
scripts/condition_compact_scalar_stream.py. Both scripts remain bound.
The four representation files and the checkpoint retain the original
schema. Only the later audit, export and preflight can authorize a solve.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import gzip
import json
import os
import sys
import time

from export_ready_compact_scalar_batches import DiskForm, IndexedBlocks
from export_ready_global_scalar_streamed import ROOT, load_scalar, write_matrix


def source_bindings(verified, reference, solver_gate):
    """Shared list for this producer and its downstream checkpoint verifier."""
    scripts = (
        "export_ready_compact_scalar_batches", "export_ready_global_scalar_streamed",
        "prepare_compact_angular_packed", "run_bounded_scientific_long_5gb_20261122",
        "export_ready_global_sdp_20261125", "compact_angular_stream",
        "fold_compact_angular_packed", "fold_compact_angular_faces",
        "prepare_compact_angular_pass", "verify_conic_reduction_chain_20261125",
        "run_sdpa_checkpoint_20261125",
    )
    modules = (
        "conic", "cone_reduction", "feasibility", "conditioning", "equilibration",
        "slater_margin", "solver_gate", "sdpa_cli", "checkpoint_solver",
    )
    paths = [Path(__file__).resolve(), verified/"result.json", reference]
    paths.extend(ROOT/"scripts"/(name+".py") for name in scripts)
    paths.extend(ROOT/"research/global_formulation"/(name+".py") for name in modules)
    return {str(path.relative_to(ROOT)): solver_gate.file_digest(path) for path in paths}


def verified_inputs(prepared, verified, solver_gate):
    """Check the retained single-stage reduction, registration and exact files."""
    check = json.loads((verified/"result.json").read_text())
    if check.get("status") != "EXACT_CONIC_REDUCTION_CHAIN_VERIFIED":
        raise ValueError("The reduction chain has not been verified")
    solver_gate.require_clean_audit(check["fixed_point_audit"])
    artifacts = check["bound_artifacts"]
    for name, sha in artifacts.items():
        if solver_gate.file_digest(ROOT/name) != sha:
            raise ValueError("A verified artifact changed")
    assert check["presolve_fixed_point"] and check["all_exact_reduction_proofs_verified"]
    assert check["all_original_coordinates_reconstructed"]
    assert check["verified_stages"] == check["total_stages"] == 1
    assert check["final_preparation_receipt_sha256"] == solver_gate.file_digest(prepared/"result.json")
    assert check["scientific_registration"] == solver_gate.check_registered_input(
        check["frozen_input_sha256"], prepared.parent/"registration/result.json")
    for path in (prepared/"compiled.exact.json", prepared/"substitutions.exact.json"):
        assert artifacts[str(path.relative_to(ROOT))] == solver_gate.file_digest(path)
    return check


class IntervalBlocks(IndexedBlocks):
    """Names are in memory. Decode coefficients only when thin_intervals reads them."""
    def __getitem__(self, i):
        if not 0 <= i < len(self):
            raise IndexError(i)
        return dict(name=self.blocks.labels[i], entries=[[DiskForm(self, i)]])


def check_intervals(problem, conditioning, progress):
    """Let the standard routine inspect all entries and require its identity case."""
    index = IntervalBlocks(problem["blocks"])
    view = dict(problem, blocks=index)
    try:
        same, change, scales, intervals = conditioning.thin_intervals(view, progress=progress)
        assert not intervals["pairs"] and same is view
        assert change == {v: {v: F(1)} for v in problem["variables"]}
        assert len(scales) == len(index) and all(s == 1 for s in scales)
    finally:
        index.entry.cache_clear()
    return change, intervals


def equilibrate_to_file(problem, reference, digest, path, conic, equilibration, progress):
    """Run the ordinary inverse checker on every group before emitting its rows.

    With no equations and only scalar cones, the column unit uses the
    reference alone. A block's single positive multiplier depends only on
    its own scaled entries. Each group covers its entire variable support.
    """
    assert not problem["equations"]
    columns = {v: 1/equilibration.unit(max(abs(reference.get(v, F(0))), F(1, 10**12)))
               for v in problem["variables"]}
    assert all(c > 0 for c in columns.values())
    change = {v: {v: c} for v, c in columns.items()}
    seen, scales, diagonals = set(), [], []

    @lru_cache(maxsize=131072)
    def rational(num, den):
        return F(num, den)

    def group(source):
        used = sorted({v for b in source for v in b["entries"][0][0] if v})
        seen.update(used)
        model = conic.model(used, source)
        scaled, local, factors, diag, proof = equilibration.equilibrate(model, reference)
        assert proof["all_affine_inverse_identities_checked"] and proof["original_feasible_set_preserved"]
        assert proof["reference_only_selects_units_and_adds_no_constraints"]
        assert local == {v: change[v] for v in used}
        assert proof["column_scales"] == {v: columns[v] for v in used}
        assert factors == proof["block_scales"] and diag == proof["diagonal_congruences"]
        assert scaled["variables"] == used and scaled["schema"] == problem["schema"]
        assert not scaled["equations"]
        for old, new, s, d in zip(source, scaled["blocks"], factors, diag, strict=True):
            assert old["name"] == new["name"] and s > 0 and d == [F(1)]
            [[row]] = new["entries"]
            shared = {k: rational(c.numerator, c.denominator) for k, c in row.items()}
            assert shared == row
            scales.append(rational(s.numerator, s.denominator))
            diagonals.append([rational(1, 1)])
            yield dict(name=new["name"], entries=[[shared]])

    def blocks():
        pending, terms, groups = [], 0, 0
        for block in problem["blocks"]:
            [[row]] = block["entries"]
            pending.append(block)
            terms += len(row)
            if len(pending) >= 8192 or terms >= 250000:
                yield from group(pending)
                pending, terms = [], 0
                groups += 1
                if groups % 64 == 0:
                    progress("scaled_groups_written", groups=groups, cones=len(scales))
        if pending:
            yield from group(pending)
        assert seen == set(columns)
        assert len(scales) == len(diagonals) == len(problem["blocks"])

    # conic.model validates every group's entries above and checks the
    # global variable list here. write_matrix consumes blocks() exactly once.
    result = conic.model(problem["variables"], [], metadata=dict(
        original_model_sha256=digest, positive_invertible_column_units=True,
        positive_diagonal_congruences=True))
    result["blocks"] = blocks()
    scaled_digest = write_matrix(path, result, conic)
    rational.cache_clear()
    units = dict(column_scales=columns, block_scales=scales, diagonal_congruences=diagonals,
                 all_affine_inverse_identities_checked=True, original_feasible_set_preserved=True,
                 reference_only_selects_units_and_adds_no_constraints=True)
    return scaled_digest, change, units


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    parser = ArgumentParser(description=__doc__)
    for name in ("prepared", "verified", "reference", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    prepared, verified, reference, out = [(ROOT/x).resolve() for x in
        (args.prepared, args.verified, args.reference, args.output)]
    if out.exists() or any(not p.is_relative_to(ROOT/"results")
                           for p in (prepared, verified, reference, out)):
        raise ValueError("Use retained inputs and fresh output for conditioning")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, cone_reduction as cr, conditioning, equilibration, solver_gate
    before = source_bindings(verified, reference, solver_gate)
    start = time.monotonic()
    out.mkdir()

    def progress(stage, **details):
        item = dict(stage=stage, elapsed_seconds=time.monotonic()-start, **details)
        with (out/"progress.jsonl").open("a") as log:
            log.write(json.dumps(item)+"\n")
        print(json.dumps(item), flush=True)

    check = verified_inputs(prepared, verified, solver_gate)
    digest = check["prepared_matrix_sha256"]
    problem = load_scalar(prepared/"compiled.exact.json", digest)
    substitutions = {v: {w: F(c) for w, c in q.items()}
                     for v, q in json.loads((prepared/"substitutions.exact.json").read_text()).items()}
    assert conic.digest_bytes(conic.canonical(substitutions)) == check["prepared_substitutions_sha256"]
    with (gzip.open(reference, "rt") if reference.suffix == ".gz" else reference.open()) as source:
        supplied = {v: F(c) for v, c in json.load(source).items()}
    progress("verified_input_loaded", variables=len(problem["variables"]), cones=len(problem["blocks"]))
    change, intervals = check_intervals(problem, conditioning, progress)
    progress("interval_inverse_identities_verified", pairs=len(intervals["pairs"]))
    substitutions = {v: cr.substitute(q, change) for v, q in substitutions.items()}
    del change
    # The reference chooses units only and imposes no feasibility restrictions.
    reference_units = {v: max(F(1, 10**6), min(F(10**6), abs(supplied.get(v, F(1)))))
                       for v in problem["variables"]}
    del supplied
    matrix = out/"equilibrated.exact.json"
    scaled_digest, change, units = equilibrate_to_file(
        problem, reference_units, digest, matrix, conic, equilibration, progress)
    del problem, reference_units
    progress("unit_inverse_identities_verified")
    substitutions = {v: cr.substitute(q, change) for v, q in substitutions.items()}
    del change
    assert solver_gate.file_digest(matrix) == scaled_digest
    conic.write_json(out/"equilibrated_substitutions.exact.json", substitutions)
    del substitutions
    conic.write_json(out/"interval_conditioning.exact.json", intervals)
    conic.write_json(out/"equilibration.exact.json", units)
    artifacts = {str((out/name).relative_to(ROOT)): solver_gate.file_digest(out/name) for name in
                 ("equilibrated.exact.json", "equilibrated_substitutions.exact.json",
                  "interval_conditioning.exact.json", "equilibration.exact.json")}
    assert artifacts[str(matrix.relative_to(ROOT))] == scaled_digest
    checkpoint = dict(status="EQUIVALENT_REPRESENTATION_AWAITING_FINAL_AUDIT", solver_ready=False,
                      frozen_input_sha256=check["frozen_input_sha256"],
                      verified_reduction_receipt=str((verified/"result.json").relative_to(ROOT)),
                      all_scaling_inverse_identities_verified=True, source_bindings=before,
                      bound_artifacts=artifacts)
    checkpoint_path = out/"representation_checkpoint.json"
    conic.write_json(checkpoint_path, checkpoint)
    assert all(solver_gate.file_digest(ROOT/k) == v for k, v in check["bound_artifacts"].items())
    assert source_bindings(verified, reference, solver_gate) == before
    progress("equivalent_representation_checkpoint_written", sha256=solver_gate.file_digest(checkpoint_path))


if __name__ == "__main__":
    main()
