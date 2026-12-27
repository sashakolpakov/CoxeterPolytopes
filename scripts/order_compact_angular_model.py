"""Reduce fill from the new face equations without changing the angular LP.

The elimination routine takes the first available column in each equation.
Put the new local variables ahead of the old marginals, using incidence
counts to break ties. Check the entire original byte string after inversion.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from pathlib import Path
import gc
import json
import os
import re
import sys

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_bytes())


def key(path):
    return str(Path(path).resolve().relative_to(ROOT))


def reorder(model, inherited):
    frequency = Counter()
    for block in model["blocks"]:
        frequency.update(block["entries"][0][0].keys())
    for row in model["equations"]:
        frequency.update(row.keys())
    # Maintain the existing transport-forest order inside the ancestor LP.
    # The specific count is only a heuristic for the cost of substitution.
    return sorted(model["variables"], key=lambda v: (1, 0) if v in inherited else (0, frequency[v]))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the shared watchdog with assertions")
    p = ArgumentParser()
    p.add_argument("--dimension", type=int, required=True, choices=(9, 10))
    p.add_argument("--parent", required=True)
    p.add_argument("--name", required=True)
    args = p.parse_args()
    assert all(re.fullmatch("[a-z][a-z0-9]+", s) for s in (args.parent, args.name))
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    from run_compact_distance_model import register

    base = ROOT / "results" / "compact_distance_20261223" / f"n{args.dimension}"
    old, out = base / (args.parent + "lp"), base / (args.name + "lp")
    assert not out.exists()
    previous = old / "registration/result.json"
    parent_hash = gate.file_digest(old / "model.json")
    assert gate.check_registered_input(parent_hash, previous)["kind"] == "checked_constraint_extension"
    parent = read(old / "result.json")
    record, family = read(old / "local_lifts.json"), read(old / "family.json")
    assert parent["model_sha256"] == record["source_model_sha256"] == parent_hash
    assert parent["objective_sha256"] == gate.file_digest(old / "objective.json")
    assert record["status"].endswith("PASSED")
    prior = read(previous)
    ancestor = base / "whole1lp/model.json"
    assert gate.file_digest(ancestor) == prior["parent_input_sha256"]
    refs = {key(__file__), key(ancestor), key(previous), "scripts/run_compact_distance_model.py",
            "research/global_formulation/conic.py", *record["source_bindings"],
            *(key(old / (n + ".json")) for n in
              ("result", "reference", "objective", "family", "local_lifts", "model"))}

    def bindings():
        return {f: gate.file_digest(ROOT / f) for f in sorted(refs)}

    before = bindings()
    assert all(before[f] == v for f, v in record["source_bindings"].items())
    inherited = set(read(ancestor)["variables"])
    model = read(old / "model.json")
    assert model["metadata"]["regime"] == "angle" and model["metadata"]["objective_coordinate"] == "slack"
    original = model["variables"]
    assert inherited < set(original)
    perm = reorder(model, inherited)
    assert sorted(original) == sorted(perm) and original != perm
    model["variables"] = perm
    out.mkdir()
    with (out / "model.json").open("xb") as stream:
        stream.write(conic.canonical(model))
    del model
    gc.collect()
    restored = read(out / "model.json")
    assert restored["variables"] == perm
    restored["variables"] = original
    assert conic.canonical(restored) == (old / "model.json").read_bytes()
    del restored
    gc.collect()
    for name in ("reference.json", "objective.json"):
        with (out / name).open("xb") as stream:
            stream.write((old / name).read_bytes())
        assert (out / name).read_bytes() == (old / name).read_bytes()
    problem = conic.read_model(out / "model.json")
    assert gate.scientific_contract(problem) == prior["scientific_contract"]
    point = {k: Fraction(v) for k, v in read(out / "reference.json").items()}
    assert conic.check_point(problem, point)["candidate_sha256"] == record["zero_reference"]
    del problem, point
    gc.collect()
    digest = gate.file_digest(out / "model.json")
    proof = dict(original_sha256=parent_hash, restored_original_bytes=True,
                 order_sha256=conic.digest_bytes(conic.canonical(perm)),
                 moved=sum(a != b for a, b in zip(original, perm, strict=True)),
                 original_variables=len(original), inherited_variables=len(inherited))
    record.update(source_model_sha256=digest, source_bindings=before, permutation=proof,
                  status="ANGULAR_ORDER_REPLAY_PASSED")
    family.update(family_id=f"angular_order_{args.dimension}_{args.name}",
                  local_lift_receipt=key(out / "local_lifts.json"), source_references=sorted(refs),
                  implementation_modules=sorted(refs),
                  independence_status="Column order only. The complete input is recovered byte for byte.")
    conic.write_json(out / "local_lifts.json", record)
    conic.write_json(out / "family.json", family)
    assert before == bindings()
    register(old / "model.json", out / "model.json", out)
    assert before == bindings()
    parent.update(status="ANGULAR_ORDER_REGISTERED", model_sha256=digest, permutation=proof,
                  optimization_performed=False, accepted_bounds_changed=False)
    conic.write_json(out / "result.json", parent)
    print(proof, flush=True)


if __name__ == "__main__":
    main()
