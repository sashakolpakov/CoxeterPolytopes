"""Post-scaling audit and native export in two guarded sections.

Stage one audits every scalar row, binds the exact byte index and checks
the conditioning receipt. Stage two authenticates the source and audit
ledgers, reopens the identical bytes, exports and runs the native gate.
"""
from argparse import ArgumentParser
from array import array
from fractions import Fraction as F
import json
import os
from pathlib import Path
import sys
import time

from export_ready_compact_scalar_indexed import (
    ROOT, Table, conic, cr, file, solver_gate, slater_margin, MarginBlocks, index_scaled,
)


from condition_compact_scalar_stream import source_bindings, verified_inputs


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    parser = ArgumentParser(description=__doc__)
    for key in ("prepared", "verified", "reference", "output", "checkpoint-ledger"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--audit-ledger",type=Path)
    args = parser.parse_args()
    last_stage = args.audit_ledger is not None
    if last_stage:
        assert sys.argv[-2]=="--audit-ledger"
    prefix = sys.argv[1:-2] if last_stage else sys.argv[1:]
    assert prefix[-2]=="--checkpoint-ledger"
    prepared, verified, reference, out = [(ROOT / p).resolve() for p in
                                          (args.prepared, args.verified, args.reference, args.output)]
    assert all(p.is_relative_to(ROOT/"results") for p in (prepared, verified, reference, out))
    producer = ROOT/"scripts/condition_compact_scalar_stream.py"
    extra = {file(Path(__file__)): solver_gate.file_digest(Path(__file__))}
    indexed = ROOT/"scripts/export_ready_compact_scalar_indexed.py"
    extra[file(indexed)] = solver_gate.file_digest(indexed)
    before = source_bindings(verified, reference, solver_gate)
    started=time.monotonic()
    def progress(stage,**details):
        item=dict(stage=stage,elapsed_seconds=time.monotonic()-started,**details)
        with (out/'progress.jsonl').open('a') as stream:stream.write(json.dumps(item)+'\n')
        print(json.dumps(item),flush=True)
    check = verified_inputs(prepared, verified, solver_gate)
    artifacts = dict(check['bound_artifacts'])
    checkpoint_path=out/'representation_checkpoint.json'
    ledger=(ROOT/args.checkpoint_ledger).resolve()
    assert ledger.is_relative_to(ROOT/'results') and prefix[-2]=='--checkpoint-ledger'
    assert not any((out/name).exists() for name in
                   ('input.dat-s','solver_ready.json','result.json'))
    paths=(ledger,checkpoint_path)
    bindings={str(p.relative_to(ROOT)):solver_gate.file_digest(p) for p in paths}
    prior=json.loads(ledger.read_text())
    assert prior['status']=='PASS_BOUNDED_RESEARCH_CHECK' and prior['lock_owner']=='wrapper'
    assert prior['runner_sha256']==before['scripts/run_bounded_scientific_long_5gb_20261122.py']
    script=file(producer)
    assert prior['checker_sha256']==before[script] and prior['command']==[script,*prefix[:-2]]
    last=json.loads(prior['stdout'].splitlines()[-1])
    assert last['stage']=='equivalent_representation_checkpoint_written'
    assert last['sha256']==bindings[str(checkpoint_path.relative_to(ROOT))]
    checkpoint=json.loads(checkpoint_path.read_text())
    assert checkpoint['status']=='EQUIVALENT_REPRESENTATION_AWAITING_FINAL_AUDIT'
    assert checkpoint['solver_ready'] is False and checkpoint['all_scaling_inverse_identities_verified'] is True
    assert checkpoint['frozen_input_sha256']==check['frozen_input_sha256']
    assert checkpoint['verified_reduction_receipt']==str((verified/'result.json').relative_to(ROOT))
    assert checkpoint['source_bindings']==before
    scaled=(out/'equilibrated.exact.json')
    exact={str((out/name).relative_to(ROOT)):solver_gate.file_digest(out/name) for name in
           ('equilibrated.exact.json','equilibrated_substitutions.exact.json',
            'interval_conditioning.exact.json','equilibration.exact.json')}
    assert checkpoint['bound_artifacts']==exact
    scaled_digest=exact[str(scaled.relative_to(ROOT))]
    index_path = out/"conditioned.u64"
    audit_path = out/"fixed_point_audit.json"
    snapshot = out/"conditioned_audit.json"
    if not last_stage:
        assert not any(p.exists() for p in (index_path,audit_path,snapshot))
        P, positions = index_scaled(scaled, scaled_digest, check['prepared_matrix_sha256'])
        source = scaled.open("rb")
        P["blocks"] = Table(source, positions)
        substitutions={v:{w:F(c) for w,c in q.items()} for v,q in
                       json.loads((out/'equilibrated_substitutions.exact.json').read_text()).items()}
        substitutions_digest=conic.digest_bytes(conic.canonical(substitutions))
        del substitutions
        progress('conditioned_matrix_reloaded',variables=len(P['variables']),cones=len(P['blocks']))
        audit=cr.audit(P)
        progress('post_conditioning_audit_completed',passed=audit['passed'],**audit['counts'])
        conic.write_json(out/'fixed_point_audit.json',audit)
        if not audit['passed']:
            conic.write_json(out/'result.json',dict(status='POST_CONDITIONING_REDUCTION_REQUIRED',solver_ready=False,audit=audit))
            raise ValueError('Conditioning exposed another exact reduction; no solver input is authorized')
        assert P['variables']
        source.close()
        with index_path.open("xb") as f:
            positions.tofile(f)
        tracked = {**artifacts,**bindings,**exact,**before,**extra}
        assert all(solver_gate.file_digest(ROOT/k)==h for k,h in tracked.items())
        solver_gate.require_clean_audit(audit)
        conic.write_json(snapshot,dict(status="FINAL_AUDIT_AWAITING_EXPORT",solver_ready=False,
            byteorder=sys.byteorder,variables=len(P["variables"]),cones=len(P["blocks"]),
            prepared_substitutions_sha256=substitutions_digest,inputs=tracked,
            index_sha256=solver_gate.file_digest(index_path),audit_sha256=solver_gate.file_digest(audit_path)))
        progress("audit_checkpoint",sha256=solver_gate.file_digest(snapshot),solver_ready=False)
        return
    final_ledger=(ROOT/args.audit_ledger).resolve()
    assert final_ledger.is_relative_to(ROOT/"results")
    items={file(p):solver_gate.file_digest(p) for p in (final_ledger,snapshot,index_path,audit_path)}
    job=json.loads(final_ledger.read_bytes())
    assert job["status"]=="PASS_BOUNDED_RESEARCH_CHECK" and job["threads"]==1
    assert job["lock_owner"]=="wrapper" and job["runner_sha256"]==prior["runner_sha256"]
    assert job["checker_sha256"]==extra[file(Path(__file__))]
    assert job["command"]==[file(Path(__file__)),*prefix]
    last=json.loads(job["stdout"].strip().splitlines()[-1])
    assert last["stage"]=="audit_checkpoint" and not last["solver_ready"]
    assert last["sha256"]==items[file(snapshot)]
    stop=json.loads(snapshot.read_bytes())
    assert stop["status"]=="FINAL_AUDIT_AWAITING_EXPORT" and stop["solver_ready"] is False
    assert stop["byteorder"]==sys.byteorder and stop["index_sha256"]==items[file(index_path)]
    assert stop["inputs"]=={**artifacts,**bindings,**exact,**before,**extra}
    assert stop["audit_sha256"]==items[file(audit_path)]
    audit=json.loads(audit_path.read_bytes())
    solver_gate.require_clean_audit(audit)
    substitutions_digest=stop["prepared_substitutions_sha256"]
    extra.update(items)
    positions=array("Q")
    positions.frombytes(index_path.read_bytes())
    assert len(positions)==stop["cones"]+1 and positions[0]==len(b'{"blocks":[')
    assert all(a<b for a,b in zip(positions,positions[1:]))
    source=scaled.open("rb")
    source.seek(positions[-1]-1)
    raw=source.read()
    assert raw.startswith(b'],"equations":[],')
    P=json.loads(b'{'+raw[2:])
    assert raw==b'],'+conic.canonical(P)[1:]
    assert len(set(P["variables"]))==len(P["variables"])==stop["variables"] and not P["equations"]
    P["blocks"]=Table(source,positions)
    progress("audited_matrix_reopened",variables=len(P["variables"]),cones=len(P["blocks"]))
    smallest,largest,coefficient_count=None,F(0),0
    for block in P['blocks']:
        for row in block['entries']:
            for q in row:
                for c in q.values():
                    if c:
                        magnitude=abs(c);coefficient_count+=1
                        smallest=magnitude if smallest is None else min(smallest,magnitude)
                        largest=max(largest,magnitude)
    scale_report=dict(full_matrix_affine_coefficients=coefficient_count,
        minimum_nonzero_absolute_coefficient=smallest,maximum_absolute_coefficient=largest,
        coefficient_range_is_not_a_condition_number=True,
        scalar_cones=len(P['blocks']), PSD_blocks=0, largest_PSD_block=1)
    conic.write_json(out/'representation_statistics.json',scale_report)
    assert slater_margin.E not in P['variables'] and not P['equations']
    Q = dict(variables=[*P['variables'], slater_margin.E],
             blocks=MarginBlocks(P['blocks']), equations=[])
    slater_margin.write_input(out/'input.dat-s',Q)
    del Q['blocks']
    progress('native_file_written')
    seed=slater_margin.strict_initial(P,out/'initial.dat')
    conic.write_json(out/'initialization.json',seed)
    for path in (verified/'result.json',reference,prepared/'compiled.exact.json',prepared/'substitutions.exact.json',
                 out/'equilibrated.exact.json',out/'equilibrated_substitutions.exact.json',
                 out/'interval_conditioning.exact.json',out/'equilibration.exact.json',out/'fixed_point_audit.json',
                 Path(__file__),ROOT/'research/global_formulation/cone_reduction.py',
                 ROOT/'research/global_formulation/solver_gate.py',ROOT/'research/global_formulation/constraint_policy.json',
                 ROOT/'research/global_formulation/conditioning.py',ROOT/'research/global_formulation/equilibration.py',
                 ROOT/'research/global_formulation/slater_margin.py'):
        artifacts[str(path.relative_to(ROOT))]=solver_gate.file_digest(path)
    assert all(solver_gate.file_digest(ROOT/k)==v for k,v in check['bound_artifacts'].items())
    assert solver_gate.file_digest(out/'equilibrated.exact.json')==scaled_digest
    if any(solver_gate.file_digest(ROOT/name)!=sha for name,sha in before.items()):
        raise ValueError('An export helper changed during conditioning')
    assert all(solver_gate.file_digest(ROOT/k)==v for k,v in {**bindings,**exact}.items())
    source.close()
    assert all(solver_gate.file_digest(ROOT/k)==v for k,v in extra.items())
    artifacts.update(extra)
    artifacts.update(bindings)
    artifacts.update(before)
    artifacts.update(check['scientific_registration']['bound_artifacts'])
    receipt=dict(schema='solver-ready-v1',status='SOLVER_READY',presolve_fixed_point=True,
        all_exact_reduction_proofs_verified=True,all_scaling_inverse_identities_verified=True,
        fixed_point_audit=audit,scientific_contract=check['scientific_contract'],
        frozen_input_sha256=check['frozen_input_sha256'],bound_artifacts=artifacts,
        native_input_sha256=solver_gate.file_digest(out/'input.dat-s'),
        native_free_variables=len(Q['variables']),native_block_sizes=solver_gate.native_shape(out/'input.dat-s')[1],
        auxiliary_problem='common PSD margin',accepted_bounds_changed=False)
    conic.write_json(out/'solver_ready.json',receipt)
    gate=solver_gate.verify_native(out/'input.dat-s',out/'solver_ready.json')
    report=dict(status='VERIFIED_FIXED_POINT_SDP_EXPORTED',solver_ready=True,
        frozen_input_sha256=check['frozen_input_sha256'],prepared_matrix_sha256=scaled_digest,
        prepared_substitutions_sha256=substitutions_digest,
        variables=len(P['variables']),cones=len(P['blocks']),strict_auxiliary_seed=seed,preflight=gate,
        numerical_representation=scale_report,
        constraints_added_or_dropped_without_equivalence_proof=False,accepted_bounds_changed=False,
        elapsed_seconds=time.monotonic()-started)
    conic.write_json(out/'result.json',report);print(json.dumps(conic.plain(report)),flush=True)


if __name__=='__main__':main()
