"""Exact scalar verification split at the substitution map.

For large scalar matrices one batch replays all positive faces and the
linear elimination. Another checks the image of every source block.
A second audit and independent replay of both portions follow. Only
scalar cones, one pass, no gauges, and identity embeddings are accepted.
The export still needs separate conditioning, audit and native preflight.
"""
from argparse import ArgumentParser
from array import array
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import sys
import time

from prepare_compact_angular_checkpoint import (
    ROOT, Table, conic, cr, file, fractions, gate, index_target, load_proof, packed, read,
)

PHASES = ("linear", "maps", "audit", "relinear", "remaps")
STATUS = ("SCALAR_LINEAR_SECTION_CHECKED", "EXACT_REDUCTION_FIXED_POINT",
          "SCALAR_REPEAT_AUDIT_CHECKED", "SCALAR_LINEAR_SECTION_REPLAYED",
          "EXACT_CONIC_REDUCTION_CHAIN_VERIFIED")


def equations(P, proof, progress):
    """The v2 face and affine part of cone_reduction.verify_pass."""
    assert proof["schema"] == "exact-cone-reduction-pass-v2"
    eq = list(P["equations"])
    forced = []
    for item in proof["face_rounds"]:
        old, history = cr.linear_elimination(P["variables"],eq)
        del history
        allowed = cr.verify_source_faces(P,item["faces"],old)
        assert all(conic.canonical(row) in allowed for row in item["inferred_equations"])
        forced.extend(item["inferred_equations"])
        eq.extend(item["inferred_equations"])
        del old,allowed
    assert forced == proof["inferred_equations"]
    progress("all_positive_combinations_checked", equations=len(eq), inferred=len(forced))
    subs, steps = cr.linear_elimination(P["variables"],eq)
    assert conic.canonical(steps) == conic.canonical(proof["elimination"])
    assert not proof["null_directions_fixed_zero"]
    assert subs == proof["substitutions"]
    assert set(subs) == set(P["variables"])
    free = [x for x in P["variables"] if subs[x] == {x:Q(1)}]
    allowed = set(free)|{""}
    assert all(q.keys() <= allowed for q in subs.values())
    progress("elimination_replayed",rank=len(steps),free=len(free))
    return free


def images(P,proof,compiled,positions,free,rebuild,progress):
    """On replay regenerate the entire ordered canonical stream including its tail."""
    subs = proof["substitutions"]
    assert not proof["null_directions_fixed_zero"]
    assert len(proof["block_maps"].indices)==len(P["blocks"])
    assert [v for v in P["variables"] if subs[v]=={v:Q(1)}]==free
    assert positions[0]==len(b'{"blocks":[')
    tail = dict(schema=P["schema"], variables=free, equations=[], metadata={})
    seen = constants = 0
    with compiled.open("rb") as source, compiled.open("rb") as comparison:
        table = Table(source,positions)
        assert comparison.read(positions[0]) == b'{"blocks":['
        for i,item in enumerate(proof["block_maps"]):
            assert item["source"]==i
            block = P["blocks"][i]
            [[form]] = block["entries"]
            q = cr.substitute(form,subs)
            if item["kind"] == "constant_PSD":
                assert not any(q)
                pivots = conic.psd_pivots([[q.get("",Q())]])
                assert pivots == item["pivots"]
                constants += 1
                continue
            assert item["kind"]=="principal_congruence" and item["keep"]==[0]
            assert item["embedding"]==[[Q(1)]] and item["scale"]>0
            j = item["target"]
            assert 0<=j<=seen and j<len(table)
            if j==seen and rebuild:
                # First images in construct have unit scale. Their ordered
                # names and exact rational coefficients determine every byte.
                assert item["scale"]==1
                if j:
                    assert comparison.read(1)==b','
                assert comparison.tell()==positions[j]
                data = conic.canonical(dict(name=block["name"],entries=[[q]]))
                assert comparison.read(len(data))==data
                assert comparison.tell()+1==positions[j+1]
            else:
                # The only allowed embedding is [1], so scalar equality
                # is both the principal-submatrix and full congruence test.
                name,row = table.entry(j)
                if j==seen:
                    assert name==block["name"] and item["scale"]==1
                assert q==(row if item["scale"]==1 else conic.times(item["scale"],row))
            seen += int(j==seen)
        assert seen==len(table)
        if not rebuild:
            comparison.seek(positions[-1]-1)
        assert comparison.read()==b'],'+conic.canonical(tail)[1:]
        assert comparison.tell()==compiled.stat().st_size
    assert constants==proof["counts"]["removed_constant_cones"]
    assert len(P["blocks"])-constants-seen==proof["counts"]["removed_duplicate_cones"]
    progress("all_scalar_images_checked",source=len(P["blocks"]),target=seen,
             constants=constants,reconstructed=rebuild)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    p = ArgumentParser()
    p.add_argument("--phase",choices=PHASES,required=True)
    for k in ("model","previous","ledger","output"):
        p.add_argument("--"+k,type=Path,required=True)
    args = p.parse_args()
    step = PHASES.index(args.phase)
    start = time.monotonic()
    model,prev,ledger,out = [(ROOT/x).resolve() for x in
                             (args.model,args.previous,args.ledger,args.output)]
    assert model.is_relative_to(ROOT/"results") and ledger.is_relative_to(ROOT/"results")
    assert prev.parent==out.parent==model and not out.exists()
    out.mkdir()

    def progress(stage,**kw):
        data = dict(stage=stage,elapsed_seconds=time.monotonic()-start,**kw)
        with (out/"progress.jsonl").open("a") as dest:
            dest.write(json.dumps(data)+"\n")
        print(json.dumps(data),flush=True)

    before = {}
    def bind(path):
        path = Path(path).resolve()
        key = file(path)
        if key not in before:
            before[key] = gate.file_digest(path)
        return before[key]

    script = Path(__file__).resolve()
    runner = ROOT/"scripts/run_bounded_scientific_long_5gb_20261122.py"
    checker = script if step else ROOT/"scripts/prepare_compact_angular_audited.py"
    bind(script)
    bind(ledger)
    result_hash = bind(prev/"result.json")
    job = read(ledger)
    assert job["status"]=="PASS_BOUNDED_RESEARCH_CHECK" and job["threads"]==1
    assert job["lock_owner"]=="wrapper" and job["runner_sha256"]==bind(runner)
    assert job["checker_sha256"]==bind(checker)
    cmd = job["command"]
    assert cmd[0]==file(checker) and cmd[cmd.index("--model")+1]==file(model)
    assert cmd[cmd.index("--output")+1]==file(prev)
    last = json.loads(job["stdout"].strip().splitlines()[-1])
    assert last["sha256"]==result_hash and last["solver_ready"] is False
    prior = read(prev/"result.json")
    assert prior["solver_ready"] is False
    assert prior["status"]==(STATUS[step-1] if step else "DRAFT_AUDIT_ONLY")
    if step:
        assert cmd[cmd.index("--phase")+1]==PHASES[step-1]
        earlier = (ROOT/cmd[cmd.index("--previous")+1]).resolve()
        earlier_ledger = (ROOT/cmd[cmd.index("--ledger")+1]).resolve()
        assert earlier.parent==model
        assert cmd==[file(checker),"--phase",PHASES[step-1],"--model",file(model),
                     "--previous",file(earlier),"--ledger",file(earlier_ledger),"--output",file(prev)]
        assert {file(earlier/"result.json"),file(earlier_ledger)} <= prior["bound_artifacts"].keys()
        assert last["stage"]=="section_closed" and last["phase"]==PHASES[step-1]
    else:
        assert last["stage"]=="draft_audit_checkpoint" and prior["byteorder"]==sys.byteorder
        assert prior["exact_equivalence_replayed"] is False
    for name,sha in prior["bound_artifacts"].items():
        assert bind(ROOT/name)==sha
    audit = prior["fixed_point_audit"]
    gate.require_clean_audit(audit)
    original,reg = model/"model.json",model/"registration/result.json"
    src = bind(original)
    bind(reg)
    assert src==prior["frozen_input_sha256"]
    registered = gate.check_registered_input(src,reg)
    assert registered["kind"]=="checked_constraint_extension"
    if step==0:
        draft = (ROOT/cmd[cmd.index("--draft")+1]).resolve()
        faces = (ROOT/cmd[cmd.index("--faces")+1]).resolve()
        assert draft.parent==faces.parent==model
        assert cmd==[file(checker),"--model",file(model),"--faces",file(faces),
                     "--draft",file(draft),"--output",file(prev)]
        assert file(draft/"result.json") in prior["bound_artifacts"]
        assert file(faces/"result.json") in prior["bound_artifacts"]
    else:
        draft,faces = ROOT/prior["draft"],ROOT/prior["faces"]
        assert prior["scientific_registration"]==registered
    work = draft if step<2 else (prev if step==2 else ROOT/prior["prepared"])
    assert work.parent==model
    compiled,proof_path = work/"compiled.exact.json",work/"reduction_proof.exact.json"
    target = bind(compiled)
    proof_hash = bind(proof_path)
    assert target==prior["prepared_matrix_sha256"]
    state = read(draft/"result.json")
    assert state["status"]=="SCALAR_DRAFT_NOT_SOLVER_READY"
    assert state["matrix_sha256"]==target and state["proof_sha256"]==proof_hash
    assert state["frozen_input_sha256"]==src
    nv,nc = state["variables"],state["cones"]
    if step>=2:
        receipt = bind(work/"result.json")
        record = read(work/"result.json")
        chain = [dict(source_matrix_sha256=src,target_matrix_sha256=target,
                      source_model=file(original),target_model=file(compiled),
                      proof=file(proof_path),proof_sha256=proof_hash,exact_equivalence_replayed=True)]
        assert record["reduction_chain"]==chain and record["status"]==STATUS[1]
        assert record["presolve_fixed_point"] is True and record["solver_ready"] is False
        bind(work/"fixed_point_audit.json")
        assert read(work/"fixed_point_audit.json")==audit
        inverse = work/"substitutions.exact.json"
        bind(inverse)
        if step>2:
            assert receipt==prior["final_preparation_receipt_sha256"]
    if step==2:
        target_model,offsets = index_target(compiled,target)
        assert len(offsets)==nc+1 and len(target_model["variables"])==nv
        with compiled.open("rb") as f:
            target_model["blocks"] = Table(f,offsets)
            repeat = cr.audit(target_model)
        gate.require_clean_audit(repeat)
        assert repeat==audit
        contract = record["scientific_contract"]
        progress("independent_audit",passed=True)
    else:
        P = packed(original,src)
        contract = gate.scientific_contract(P)
        assert contract["intrinsic_feature_coordinates"]==26 and P["metadata"]["regime"]=="angle"
        proof = load_proof(proof_path)
        checkpoint = read(faces/"result.json")
        assert checkpoint["closure_complete"] is True and checkpoint["scientific_contract"]==contract
        assert checkpoint["scientific_registration"]==registered
        assert proof["face_rounds"]==fractions(read(faces/"rounds.exact.json"))
        assert len(proof["elimination"])==checkpoint["verified_rank_before_discovery"]
        progress("frozen_source_checked",variables=len(P["variables"]),cones=len(P["blocks"]))
        subs = proof["substitutions"]
        assert set(subs)==set(P["variables"])
        sub_hash = conic.digest_bytes(conic.canonical(subs))
        if step in (0,3):
            free = equations(P,proof,progress)
            assert len(free)==nv
        else:
            free = [v for v in P["variables"] if subs[v]=={v:Q(1)}]
            assert len(free)==nv and sub_hash==prior["prepared_substitutions_sha256"]
        if step>=3:
            stored = fractions(read(inverse))
            assert stored==subs and sub_hash==record["prepared_substitutions_sha256"]
            assert all(cr.substitute({v:Q(1)},subs)==stored[v] for v in P["variables"])
        if step==0:
            positions = prev/"positions.u64"
            assert bind(positions)==prior["index_sha256"]
        else:
            positions = ROOT/prior["index_path"]
            assert file(positions) in prior["bound_artifacts"]
        if step in (1,4):
            assert sys.byteorder==prior["byteorder"]
            offsets = array("Q")
            offsets.frombytes(positions.read_bytes())
            assert len(offsets)==nc+1 and all(a<b for a,b in zip(offsets,offsets[1:]))
            images(P,proof,compiled,offsets,free,step==4,progress)

    if step:
        assert prior["scientific_contract"]==contract
    if step==2:
        positions = out/"positions.u64"
        with positions.open("xb") as f:
            offsets.tofile(f)
        bind(positions)
        sub_hash = record["prepared_substitutions_sha256"]
    assert all(gate.file_digest(ROOT/name)==v for name,v in before.items())
    assert gate.check_registered_input(src,reg)==registered
    data = dict(status=STATUS[step],frozen_input=file(original),frozen_input_sha256=src,
                solver_ready=False,accepted_bounds_changed=False,scientific_registration=registered,
                scientific_contract=contract,prepared_matrix_sha256=target,compiled_variables=nv,
                compiled_cones=nc,prepared_substitutions_sha256=sub_hash,bound_artifacts=before,
                fixed_point_audit=audit,byteorder=sys.byteorder,index_path=file(positions),
                draft=file(draft),faces=file(faces),phase=args.phase)
    if step==1:
        for path in (compiled,proof_path):
            assert path.is_file() and not path.is_symlink()
            os.link(path,out/path.name,follow_symlinks=False)
            assert gate.file_digest(out/path.name)==before[file(path)]
        conic.write_json(out/"substitutions.exact.json",subs)
        conic.write_json(out/"fixed_point_audit.json",audit)
        conic.write_json(out/"source_bindings.json",before)
        chain = [dict(source_matrix_sha256=src,target_matrix_sha256=target,
                      source_model=file(original),target_model=file(out/compiled.name),
                      proof=file(out/proof_path.name),proof_sha256=proof_hash,exact_equivalence_replayed=True)]
        data.update(presolve_fixed_point=True,source_bindings=before,source_matrix_sha256=src,
                    reduction_chain=chain,geometric_constraints_added=False,
                    conditioning_and_native_preflight_still_required=True)
    if step>=2:
        data.update(prepared=file(work),final_preparation_receipt_sha256=receipt)
    if step==4:
        data.update(presolve_fixed_point=True,all_exact_reduction_proofs_verified=True,
                    all_original_coordinates_reconstructed=True,verified_stages=1,total_stages=1,
                    stages=1,replay_method="scalar_sections_with_canonical_reconstruction",
                    reduction_chain_sha256=conic.digest_bytes(conic.canonical(chain)),
                    all_target_bytes_reconstructed=compiled.stat().st_size,
                    checks=dict(all_source_constraints_accounted_for=True,all_congruences_verified_exactly=True,
                                all_face_equations_have_positive_source_proofs=True))
    data["elapsed_seconds"] = time.monotonic()-start
    conic.write_json(out/"result.json",data)
    progress("section_closed",phase=args.phase,sha256=gate.file_digest(out/"result.json"),solver_ready=False)


if __name__=="__main__":
    main()
