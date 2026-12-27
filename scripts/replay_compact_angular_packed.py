"""Supplementary exact replay of a single packed scalar pass.

Reconstruct every reduced entry from the frozen input and compare the entire
canonical serialization. The general chain verifier and the conditioned
preflight remain separate workflow requirements. This script cannot authorize
an export or a solve.
"""
from argparse import ArgumentParser
from array import array
from fractions import Fraction as Q
from pathlib import Path
import gc
import json
import os
import time

import compact_angular_stream as stream
from prepare_compact_angular_packed import ROOT, Table, conic, cr, file, fractions, gate, packed, read


class Maps:
    """Decode every field of the scalar maps and retain all production checks."""
    def __init__(self):
        self.indices = array("q")
        self.data = {}

    def add(self, item):
        i = len(self.indices)
        assert type(item["source"]) is int and item["source"] == i
        if item["kind"] == "constant_PSD":
            assert set(item) == {"kind", "source", "pivots"}
            self.indices.append(-1)
            self.data[i] = fractions(item["pivots"])
        else:
            assert item["kind"] == "principal_congruence"
            assert set(item) == {"kind", "source", "scale", "target", "keep", "embedding"}
            assert item["keep"] == [0] and item["embedding"] == [["1"]]
            target, scale = item["target"], Q(item["scale"])
            assert type(target) is int and target >= 0 and scale > 0
            self.indices.append(target)
            if scale != 1:
                self.data[i] = scale

    def __iter__(self):
        for i,t in enumerate(self.indices):
            if t < 0:
                yield {"kind":"constant_PSD", "source":i, "pivots":self.data[i]}
            else:
                yield {"kind":"principal_congruence", "source":i, "target":t,
                       "embedding":[[Q(1)]], "keep":[0], "scale":self.data.get(i,Q(1))}


def load_proof(path):
    maps = Maps()
    with path.open(encoding="ascii", newline="") as source:
        reader = stream.Reader(source)
        assert reader.accept('{"block_maps":[')
        for item in reader.array_items():
            maps.add(item)
        assert reader.accept(",")
        tail = "{" + reader.buffer[reader.at:] + source.read()
    raw = json.loads(tail)
    assert stream.encoded(raw) == tail
    assert set(raw) == {"schema","substitutions","elimination","counts","face_rounds",
                        "inferred_equations","null_directions_fixed_zero"}
    assert raw["schema"] == "exact-cone-reduction-pass-v2"
    return dict(fractions(raw), block_maps=maps)


def reconstruct(P, proof, f):
    """Use the first source of each target, checking all remaining maps later."""
    def compare(data):
        if f.read(len(data)) != data:
            raise ValueError("Canonical reduced matrix differs from reconstruction")

    subs = proof["substitutions"]
    assert set(subs) == set(P["variables"])
    names = [v for v in P["variables"] if subs[v] == {v:Q(1)}]
    allowed = set(names) | {""}
    offsets = array("Q")
    compare(b'{"blocks":[')
    for mapping in proof["block_maps"]:
        if mapping["kind"] == "constant_PSD":
            continue
        index = mapping["target"]
        if index < len(offsets):
            continue
        assert index == len(offsets)
        if index:
            compare(b',')
        offsets.append(f.tell())
        block = P["blocks"][mapping["source"]]
        [[a]] = block["entries"]
        entry = cr.substitute(a,subs)
        assert entry.keys() <= allowed and any(entry)
        scaled = {k:v/mapping["scale"] for k,v in entry.items()}
        compare(conic.canonical({"name":block["name"], "entries":[[scaled]]}))
    offsets.append(f.tell()+1)
    tail = dict(schema=P["schema"], equations=[], metadata={}, variables=names)
    compare(b'],'+conic.canonical(tail)[1:])
    assert not f.read(1)
    return dict(tail, blocks=Table(f,offsets))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial watchdog with assertions")
    parser = ArgumentParser()
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    prepared, out = [(ROOT/p).resolve() for p in (args.prepared,args.output)]
    assert prepared.is_relative_to(ROOT/"results") and out.parent == prepared.parent
    started = time.monotonic()
    out.mkdir()

    def progress(stage, **values):
        row = dict(stage=stage, elapsed_seconds=time.monotonic()-started, **values)
        with (out/"progress.jsonl").open("a") as log:
            log.write(json.dumps(row)+"\n")
        print(json.dumps(row), flush=True)

    report = prepared/"result.json"
    prior = read(report)
    assert prior["status"] == "EXACT_REDUCTION_FIXED_POINT" and prior["presolve_fixed_point"]
    item, = prior["reduction_chain"]
    original = prepared.parent/"model.json"
    reg = original.parent/"registration/result.json"
    proof_path = prepared/"reduction_proof.exact.json"
    compiled = prepared/"compiled.exact.json"
    inverse = prepared/"substitutions.exact.json"
    assert file(proof_path) == item["proof"] and file(compiled) == item["target_model"]
    assert file(original) == item["source_model"] == prior["frozen_input"]
    paths = {file(p) for p in (original,reg,report,proof_path,compiled,inverse,Path(__file__),
             prepared/"fixed_point_audit.json",ROOT/"scripts/prepare_compact_angular_packed.py")}
    paths.update(prior["source_bindings"])

    def bind():
        return {k:gate.file_digest(ROOT/k) for k in sorted(paths)}

    before = bind()
    assert all(before[k]==v for k,v in prior["source_bindings"].items())
    src = before[file(original)]
    assert src == prior["frozen_input_sha256"] == item["source_matrix_sha256"] == prior["source_matrix_sha256"]
    assert before[file(proof_path)] == item["proof_sha256"]
    assert before[file(compiled)] == item["target_matrix_sha256"] == prior["prepared_matrix_sha256"]
    assert gate.check_registered_input(src,reg) == prior["scientific_registration"]
    P = packed(original,src)
    assert gate.scientific_contract(P) == prior["scientific_contract"]
    proof = load_proof(proof_path)
    count = len(P["variables"])
    source_cones = len(P["blocks"])
    assert len(proof["block_maps"].indices) == source_cones
    progress("frozen_input_and_proof_loaded",variables=count,cones=source_cones)
    with compiled.open("rb") as f:
        C = reconstruct(P,proof,f)
        assert len(C["variables"]) == prior["compiled_variables"]
        assert len(C["blocks"]) == prior["compiled_cones"]
        progress("reconstructed_all_target_bytes",bytes=compiled.stat().st_size,
                 variables=len(C["variables"]),cones=len(C["blocks"]))
        checked = cr.verify_pass(P,C,proof)
        assert all(checked.values())
        progress("all_original_maps_replayed",**checked)
        expected = fractions(read(inverse))
        assert set(expected) == set(P["variables"])
        assert all(cr.substitute({v:Q(1)},proof["substitutions"]) == expected[v] for v in P["variables"])
        assert conic.digest_bytes(conic.canonical(expected)) == prior["prepared_substitutions_sha256"]
        del P, proof, expected
        gc.collect()
        progress("all_original_coordinates_recovered",coordinates=count)
        audit = cr.audit(C)
        gate.require_clean_audit(audit)
        assert audit == read(prepared/"fixed_point_audit.json")
    assert bind() == before and gate.check_registered_input(src,reg) == prior["scientific_registration"]
    result = dict(status="PACKED_SCALAR_RECONSTRUCTION_VERIFIED", solver_ready=False,
                  production_chain_and_conditioning_still_required=True, accepted_bounds_changed=False,
                  source_bindings=before,original_coordinates=count,original_cones=source_cones,
                  all_target_bytes_reconstructed=compiled.stat().st_size,checks=checked,
                  fixed_point_audit=audit,elapsed_seconds=time.monotonic()-started)
    conic.write_json(out/"result.json",result)
    progress("supplementary_replay_finished",status=result["status"])


if __name__ == "__main__":
    main()
