"""Reuse a first exact cone-reduction pass for a registered scalar extension.

Run with the shared scientific watchdog's --parent-lock. Use --model CHILD,
--parent-prepared PARENT/pass1 and --output CHILD/pass1. The child must have
the parent's ordered variables, equations and cone prefix. Every extra cone
must be scalar. Replay the enlarged ordinary v2 proof, audit the new target,
then follow the usual independent chain replay, conditioning and preflight.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
import gc
import hashlib
import json
import os
from pathlib import Path
import sys
import time

from solve_compact_distance_lp import ROOT, inherited_lock


def read(path):
    return json.loads(path.read_bytes())


def relative(path):
    return str(Path(path).resolve().relative_to(ROOT))


def canonical_blocks(blocks, count, conic):
    """Hash the exact canonical JSON array without retaining a second model."""
    h = hashlib.sha256(b"[")
    for i in range(count):
        if i:
            h.update(b",")
        h.update(conic.canonical(blocks[i]))
    h.update(b"]")
    return h.hexdigest()


def extend(source, n_old, target, proof, cr):
    """Retain nonconstant images, merging only exactly identical positive rays."""
    updates = proof["substitutions"]
    maps, counts = proof["block_maps"], proof["counts"]
    assert len(maps)==n_old and all(m["source"]==i for i,m in enumerate(maps))
    seen = {}
    for index, block in enumerate(target["blocks"]):
        if len(block["entries"])==1:
            key, scale = cr.block_key(block["entries"])
            if key is not None:
                seen.setdefault(key,(index,scale))

    null = set(proof["null_directions_fixed_zero"])
    if null:
        raw, _ = cr.linear_elimination(source["variables"],
                                        source["equations"]+proof["inferred_equations"])
        for block in source["blocks"][n_old:]:
            [[form]] = block["entries"]
            if null.intersection(cr.substitute(form,raw)):
                raise ValueError("An appended row uses a removed gauge. Use the ordinary preparer.")
        del raw

    for b in range(n_old,len(source["blocks"])):
        block = source["blocks"][b]
        [[original]] = block["entries"]
        form = cr.substitute(original,updates)
        if not any(form) and form.get("",0)>=0:
            counts["removed_constant_cones"] += 1
            maps.append(dict(source=b,kind="constant_PSD",pivots=[form.get("",Q(0))]))
            continue
        # Keep a negative constant as an explicit image. The standard audit
        # reconstructs its exact contradiction after pass equivalence is checked.
        M = [[form]]
        key, scale = cr.block_key(M)
        if key in seen:
            index, previous_scale = seen[key]
            ratio = scale/previous_scale
            [[old]] = target["blocks"][index]["entries"]
            assert ratio>0 and form=={v:ratio*c for v,c in old.items()}
            counts["removed_duplicate_cones"] += 1
        else:
            index, ratio = len(target["blocks"]), Q(1)
            seen[key] = index,scale
            target["blocks"].append(dict(name=block["name"],entries=M))
        maps.append(dict(source=b,kind="principal_congruence",target=index,scale=ratio,
                         keep=[0],embedding=[[Q(1)]]))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions and --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=Path,required=True)
    parser.add_argument("--parent-prepared",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    model,parent,out = ((ROOT/p).resolve() for p in (args.model,args.parent_prepared,args.output))
    if (not all(p.is_relative_to(ROOT/"results") for p in (model,parent,out)) or
        out.parent!=model or model==parent.parent or out.exists()):
        raise ValueError("Use a registered child and a fresh output directory inside it")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import cone_reduction as cr, conic, solver_gate as gate
    from verify_conic_reduction_chain_20261125 import fractions

    start = time.monotonic()
    parent_receipt = parent/"result.json"
    parent_receipt_digest = gate.file_digest(parent_receipt)
    old = read(parent_receipt)
    assert old["status"] in ("EXACT_REDUCTION_FIXED_POINT","EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY")
    assert old["solver_ready"] is False and len(old["reduction_chain"])==1
    item, = old["reduction_chain"]
    original, parent_original = model/"model.json", (ROOT/old["frozen_input"]).resolve()
    assert parent_original==parent.parent/"model.json"
    parent_proof,parent_target,parent_subs = (parent/k for k in
        ("reduction_proof.exact.json","compiled.exact.json","substitutions.exact.json"))
    assert item["source_model"]==relative(parent_original) and item["target_model"]==relative(parent_target)
    assert item["proof"]==relative(parent_proof) and item["exact_equivalence_replayed"] is True
    reg,parent_reg = model/"registration/result.json", parent_original.parent/"registration/result.json"
    paths = {relative(p) for p in (parent_receipt,parent_original,parent_proof,parent_target,parent_subs,
            original,reg,parent_reg,Path(__file__),cr.__file__,conic.__file__,gate.__file__,
            ROOT/"scripts/solve_compact_distance_lp.py",ROOT/"scripts/verify_conic_reduction_chain_20261125.py",
            ROOT/"research/global_formulation/feasibility.py",ROOT/"research/global_formulation/constraint_policy.json")}
    paths.update(relative(ROOT/p) for p in old["source_bindings"])
    def bindings():
        return {name:gate.file_digest(ROOT/name) for name in sorted(paths)}
    before = bindings()
    assert before[relative(parent_receipt)]==parent_receipt_digest
    assert all(before[name]==sha for name,sha in old["source_bindings"].items())
    assert before[relative(parent_proof)]==item["proof_sha256"]
    parent_sha, child_sha = before[relative(parent_original)],before[relative(original)]
    assert parent_sha==old["frozen_input_sha256"]
    assert read(reg)["parent_input_sha256"]==parent_sha
    registration = gate.check_registered_input(child_sha,reg)
    old_registration = gate.check_registered_input(parent_sha,parent_reg)
    assert old_registration==old["scientific_registration"]
    out.mkdir()
    conic.write_json(out/"source_bindings.json",before)
    def progress(stage, **details):
        line = json.dumps(dict(stage=stage,elapsed_seconds=time.monotonic()-start,**details))
        with (out/"progress.jsonl").open("a") as stream:
            stream.write(line+"\n")
        print(line,flush=True)
    def digest(value):
        return conic.digest_bytes(conic.canonical(value))

    base = conic.read_model(parent_original)
    assert digest(base)==item["source_matrix_sha256"] and gate.scientific_contract(base)==old["scientific_contract"]
    variables, equations, n_old = base["variables"],base["equations"],len(base["blocks"])
    prefix = canonical_blocks(base["blocks"],n_old,conic)
    del base
    gc.collect()
    P = conic.read_model(original)
    assert P["variables"]==variables and P["equations"]==equations
    added = len(P["blocks"])-n_old
    assert added>0 and canonical_blocks(P["blocks"],n_old,conic)==prefix
    assert all(len(b["entries"])==1 and len(b["entries"][0])==1 for b in P["blocks"][n_old:])
    source_sha = digest(P)
    contract = gate.scientific_contract(P)
    progress("checked_literal_scalar_extension",parent_cones=n_old,added_scalar_cones=added)

    target = conic.read_model(parent_target)
    assert digest(target)==item["target_matrix_sha256"]==old["prepared_matrix_sha256"]
    assert not target["equations"] and not target["metadata"]
    assert len(target["variables"])==old["compiled_variables"] and len(target["blocks"])==old["compiled_cones"]
    proof = fractions(read(parent_proof))
    assert proof["schema"]=="exact-cone-reduction-pass-v2"
    subs = {v:{k:Q(w) for k,w in row.items()} for v,row in read(parent_subs).items()}
    sub_sha = digest(subs)
    assert subs==proof["substitutions"] and sub_sha==old["prepared_substitutions_sha256"]
    free = target["variables"]
    assert free==[v for v in variables if subs[v]=={v:Q(1)}]
    extend(P,n_old,target,proof,cr)
    # Full ordinary verification includes every parent source-face implication,
    # the elimination and null gauges, every old congruence and every new row.
    cr.verify_pass(P,target,proof)
    progress("pass_equivalence_verified",variables=len(free),cones=len(target["blocks"]),**proof["counts"])
    del P,equations
    gc.collect()

    chain_target,chain_proof = out/"compiled.exact.json",out/"reduction_proof.exact.json"
    matrix_sha = digest(target)
    conic.write_json(chain_target,target)
    conic.write_json(chain_proof,proof)
    conic.write_json(out/"substitutions.exact.json",subs)
    del proof,subs
    gc.collect()
    chain = [dict(source_matrix_sha256=source_sha,target_matrix_sha256=matrix_sha,
                  source_model=relative(original),target_model=relative(chain_target),proof=relative(chain_proof),
                  proof_sha256=gate.file_digest(chain_proof),exact_equivalence_replayed=True)]
    report = dict(solver_ready=False,conditioning_and_native_preflight_still_required=True,
                  frozen_input=relative(original),frozen_input_sha256=child_sha,source_matrix_sha256=source_sha,
                  prepared_matrix_sha256=matrix_sha,prepared_substitutions_sha256=sub_sha,
                  compiled_variables=len(free),compiled_cones=len(target["blocks"]),reduction_chain=chain,
                  scientific_contract=contract,scientific_registration=registration,source_bindings=before,
                  warm_parent_pass=relative(parent_receipt),appended_scalar_cones=added,
                  accepted_bounds_changed=False,geometric_constraints_added=False)
    try:
        audit = cr.audit(target)
    except cr.Contradiction as exc:
        conic.write_json(out/"contradiction.exact.json",exc.proof)
        report.update(status="EXACT_POST_REDUCTION_OBSTRUCTION_REQUIRES_CHAIN_REVIEW",presolve_fixed_point=False)
    else:
        conic.write_json(out/"fixed_point_audit.json",audit)
        progress("post_pass_audit",fixed_point=audit["passed"],**audit["counts"])
        report.update(status="EXACT_REDUCTION_FIXED_POINT" if audit["passed"] else
                      "EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY",presolve_fixed_point=audit["passed"])
    assert before==bindings()
    assert gate.check_registered_input(child_sha,reg)==registration
    assert gate.check_registered_input(parent_sha,parent_reg)==old_registration
    conic.write_json(out/"result.json",dict(report,elapsed_seconds=time.monotonic()-start))
    progress("checkpoint_written",status=report["status"])


if __name__=="__main__":
    main()
