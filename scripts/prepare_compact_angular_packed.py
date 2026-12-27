"""Stream an exact scalar pass after face closure with the usual v2 proof.

Blocks are written in canonical JSON order. The full verifier and fixed-point
audit see the serialized entries through a row index. Only their storage
changes. A separate chain replay and conditioned export are still mandatory.
"""
from argparse import ArgumentParser
from array import array
from collections.abc import Mapping
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import gc
import json
import os
import time

from fold_compact_angular_packed import ROOT, conic, cr, file, fractions, gate, packed, read


@lru_cache(16384)
def number(value):
    return Q(value)


class DiskForm(Mapping):
    """A reference to an on-disk affine row, including during cr.discover."""
    __slots__ = ("table", "i")

    def __init__(self, table, i):
        self.table = table
        self.i = i

    def __getitem__(self, name):
        return self.table.entry(self.i)[1][name]

    def __iter__(self):
        return iter(self.table.entry(self.i)[1])

    def __len__(self):
        return len(self.table.entry(self.i)[1])

    def items(self):
        return self.table.entry(self.i)[1].items()


class Table:
    def __init__(self, source, offsets):
        self.source, self.offsets = source, offsets

    def __len__(self):
        return len(self.offsets)-1

    @lru_cache(64)
    def entry(self, i):
        a, b = self.offsets[i], self.offsets[i+1]-1
        self.source.seek(a)
        encoded = self.source.read(b-a)
        raw = json.loads(encoded)
        [[form]] = raw["entries"]
        return raw["name"], {k: number(v) for k, v in form.items()}

    def __getitem__(self, i):
        if not 0 <= i < len(self):
            raise IndexError(i)
        return dict(name=self.entry(i)[0], entries=[[DiskForm(self, i)]])


class BlockMaps:
    """Each nonconstant row embeds with the scalar identity."""
    def __init__(self):
        self.targets = array('q')
        self.other = {}

    def constant(self, pivots):
        self.other[len(self.targets)] = pivots
        self.targets.append(-1)

    def copy(self, j, ratio):
        if ratio != 1:
            self.other[len(self.targets)] = ratio
        self.targets.append(j)

    def __iter__(self):
        for i, j in enumerate(self.targets):
            if j < 0:
                yield dict(source=i, kind="constant_PSD", pivots=self.other[i])
            else:
                yield dict(source=i, kind="principal_congruence", target=j,
                           keep=[0], scale=self.other.get(i, Q(1)), embedding=[[Q(1)]])


def write_proof(path, proof):
    with path.open("xb") as f:
        f.write(b'{"block_maps":[')
        for i, row in enumerate(proof["block_maps"]):
            if i:
                f.write(b',')
            f.write(conic.canonical(row))
        f.write(b']')
        for name in sorted(proof.keys()-{"block_maps"}):
            f.write(b','+conic.canonical(name)+b':')
            f.write(conic.canonical(proof[name]))
        f.write(b'}')


def construct(P, rounds, dest, progress):
    additions = [q for s in rounds for q in s["inferred_equations"]]
    subs, history = cr.linear_elimination(P["variables"], P["equations"]+additions)
    progress("elimination_checked", rank=len(history))
    maps, offsets = BlockMaps(), array("Q")
    counts = dict(forced_equations=len(additions), eliminated_variables=len(history),
                  removed_constant_cones=0, removed_duplicate_cones=0, removed_PSD_dimensions=0)
    seen, used = {}, set()
    with dest.open("xb") as f:
        f.write(b'{"blocks":[')
        for i, block in enumerate(P["blocks"]):
            [[source]] = block["entries"]
            q = cr.substitute(source, subs)
            if not any(q):
                maps.constant(conic.psd_pivots([[q.get("", Q())]]))
                counts["removed_constant_cones"] += 1
                continue
            key, scale = cr.block_key([[q]])
            if key in seen:
                j, old = seen[key]
                # cr.verify_pass will compare the entire proportional row.
                maps.copy(j, scale/old)
                counts["removed_duplicate_cones"] += 1
                continue
            j = len(offsets)
            if j:
                f.write(b',')
            offsets.append(f.tell())
            f.write(conic.canonical(dict(name=block["name"], entries=[[q]])))
            seen[key] = j, scale
            used.update(k for k in q if k)
            maps.copy(j, Q(1))
        offsets.append(f.tell()+1)
        free = [v for v in P["variables"] if subs[v] == {v: Q(1)}]
        null = [v for v in free if v not in used]
        variables = [v for v in free if v in used]
        assert set(variables) == used
        tail = dict(schema=P["schema"], variables=variables, equations=[], metadata={})
        f.write(b'],'+conic.canonical(tail)[1:])
    if null:
        removed = set(null)
        subs = {k: {v: a for v, a in q.items() if v not in removed} for k, q in subs.items()}
    progress("scalar_maps_constructed", variables=len(variables), cones=len(offsets)-1, **counts)
    proof = dict(schema="exact-cone-reduction-pass-v2", face_rounds=rounds,
                 inferred_equations=additions, elimination=history, substitutions=subs,
                 null_directions_fixed_zero=null, block_maps=maps, counts=counts)
    return tail, offsets, proof


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared watchdog with assertions")
    p = ArgumentParser()
    for key in ("model", "faces", "output"):
        p.add_argument("--"+key, type=Path, required=True)
    args = p.parse_args()
    folder, prev, out = [(ROOT/x).resolve() for x in (args.model, args.faces, args.output)]
    assert folder.is_relative_to(ROOT/"results") and prev.parent == folder == out.parent
    start = time.monotonic()
    out.mkdir()

    def progress(stage, **fields):
        row = dict(stage=stage, elapsed_seconds=time.monotonic()-start, **fields)
        with (out/"progress.jsonl").open("a") as f:
            f.write(json.dumps(row)+"\n")
        print(json.dumps(row), flush=True)

    original = folder/"model.json"
    reg = folder/"registration/result.json"
    record = read(prev/"result.json")
    assert record["status"] == "EXACT_FACE_CHECKPOINT_NOT_SOLVER_READY" and not record["solver_ready"]
    assert record["closure_complete"] is True
    refs = {file(x) for x in (original, reg, Path(__file__), prev/"result.json", prev/"rounds.exact.json")}
    refs.update(record["source_bindings"])
    refs.update("scripts/"+name+".py" for name in ("fold_compact_angular_packed",
                "fold_compact_angular_faces", "compact_angular_stream", "prepare_compact_angular_pass",
                "verify_conic_reduction_chain_20261125"))
    refs.update("research/global_formulation/"+name for name in (
        "conic.py", "cone_reduction.py", "feasibility.py", "solver_gate.py", "constraint_policy.json"))

    def bind():
        return {f: gate.file_digest(ROOT/f) for f in sorted(refs)}

    before = bind()
    assert all(before[f] == h for f, h in record["source_bindings"].items())
    assert before[file(prev/"rounds.exact.json")] == record["rounds_sha256"]
    conic.write_json(out/"source_bindings.json", before)
    digest = before[file(original)]
    assert record["frozen_input_sha256"] == record["source_matrix_sha256"] == digest
    registration = gate.check_registered_input(digest, reg)
    assert registration["kind"] == "checked_constraint_extension"
    assert registration == record["scientific_registration"]
    P = packed(original, digest)
    assert P["metadata"]["regime"] == "angle"
    contract = gate.scientific_contract(P)
    assert contract == record["scientific_contract"]
    rounds = fractions(read(prev/"rounds.exact.json"))
    assert len(rounds) == record["rounds"]
    progress("loaded_source", variables=len(P["variables"]), cones=len(P["blocks"]))
    dest = out/"compiled.exact.json"
    proof_path = out/"reduction_proof.exact.json"
    tail, offsets, proof = construct(P, rounds, dest, progress)
    assert len(proof["elimination"]) == record["verified_rank_before_discovery"]
    target = gate.file_digest(dest)
    subs = proof["substitutions"]
    with dest.open("rb") as f:
        C = dict(tail, blocks=Table(f, offsets))
        verified = cr.verify_pass(P, C, proof)
        assert all(verified.values())
        progress("pass_equivalence_verified", **verified)
        write_proof(proof_path, proof)
        conic.write_json(out/"substitutions.exact.json", subs)
        del proof, P, rounds
        gc.collect()
        progress("proof_written")
        audit = cr.audit(C)
        conic.write_json(out/"fixed_point_audit.json", audit)
        progress("post_pass_audit", fixed_point=audit["passed"], **audit["counts"])
    assert target == gate.file_digest(dest)
    assert bind() == before and registration == gate.check_registered_input(digest, reg)
    chain = [dict(source_matrix_sha256=digest, target_matrix_sha256=target, source_model=file(original),
                  target_model=file(dest), proof=file(proof_path), proof_sha256=gate.file_digest(proof_path),
                  exact_equivalence_replayed=True)]
    status = "EXACT_REDUCTION_FIXED_POINT" if audit["passed"] else "EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY"
    result = dict(status=status, frozen_input=file(original), frozen_input_sha256=digest,
                  source_matrix_sha256=digest, source_bindings=before, scientific_contract=contract,
                  scientific_registration=registration, solver_ready=False, accepted_bounds_changed=False,
                  geometric_constraints_added=False, presolve_fixed_point=audit["passed"],
                  conditioning_and_native_preflight_still_required=True, prepared_matrix_sha256=target,
                  prepared_substitutions_sha256=conic.digest_bytes(conic.canonical(subs)),
                  compiled_variables=len(C["variables"]), compiled_cones=len(C["blocks"]),
                  reduction_chain=chain, elapsed_seconds=time.monotonic()-start)
    conic.write_json(out/"result.json", result)
    progress("checkpoint_written", status=status)


if __name__ == "__main__":
    main()
