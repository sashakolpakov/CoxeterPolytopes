"""Resume a verified scalar conditioning checkpoint with disk-backed rows.

The checkpoint and its original producer stay unchanged. Recheck the
reduction receipt, source hashes, checkpoint bytes and completion ledger,
then present one exact scalar row at a time to the same fixed-point audit.
The SDPA writer sees a lazy view with the common margin on each diagonal.
No numerical solve is launched here.
"""
from argparse import ArgumentParser
from array import array
from fractions import Fraction as F
import json
import os
from pathlib import Path
import sys
import time

from prepare_compact_angular_packed import ROOT, Table, conic, cr, file, gate as solver_gate, number
import compact_angular_stream as scalar
from research.global_formulation import slater_margin


class MarginBlocks:
    """Materialize a single augmented scalar form per lookup."""
    def __init__(self, table):
        self.table = table

    def __len__(self):
        return len(self.table)+1

    def __getitem__(self, i):
        if not 0 <= i < len(self):
            raise IndexError(i)
        if i == len(self.table):
            return dict(name="margin_upper_bound",
                        entries=[[conic.form(1, **{slater_margin.E: -1})]])
        name, form = self.table.entry(i)
        assert slater_margin.E not in form
        return dict(name=name, entries=[[dict(form, **{slater_margin.E: F(-1)})]])


def index_scaled(path, digest, matrix_digest):
    positions = array("Q")
    prefix = '{"blocks":['
    at = len(prefix)
    with path.open(encoding="ascii", newline="") as f:
        reader = scalar.Reader(f)
        assert reader.accept(prefix)
        for block in reader.array_items():
            assert set(block) == {"name", "entries"} and isinstance(block["name"], str)
            [[q]] = block["entries"]
            assert isinstance(q, dict) and q and all(
                isinstance(v, str) and v != "0" and str(number(v)) == v for v in q.values())
            positions.append(at)
            at += len(scalar.encoded(block))+1
        assert positions and reader.accept(',"equations":[],')
        positions.append(at)
        rest = reader.tail()
        assert reader.digest.hexdigest() == digest
    assert rest["schema"] == "coxeter-global-affine-sdp-v1" and rest["metadata"] == dict(
        original_model_sha256=matrix_digest, positive_invertible_column_units=True,
        positive_diagonal_congruences=True)
    assert rest["variables"] and len(set(rest["variables"])) == len(rest["variables"])
    with path.open("rb") as f:
        f.seek(at-1)
        assert f.read() == b'],"equations":[],' + conic.canonical(rest)[1:]
    return dict(rest, equations=[]), positions


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    parser = ArgumentParser(description=__doc__)
    for key in ("prepared", "verified", "reference", "output", "checkpoint-ledger"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    prepared, verified, reference, out = [(ROOT / p).resolve() for p in
                                          (args.prepared, args.verified, args.reference, args.output)]
    assert all(p.is_relative_to(ROOT/"results") for p in (prepared, verified, reference, out))
    producer = ROOT/"scripts/export_ready_compact_scalar_batches.py"
    extra = {file(Path(__file__)): solver_gate.file_digest(Path(__file__))}
    executed_sources=[producer,*[ROOT/'scripts'/(s+'.py') for s in
        ('export_ready_global_scalar_streamed','prepare_compact_angular_packed',
         'run_bounded_scientific_long_5gb_20261122','export_ready_global_sdp_20261125','compact_angular_stream','fold_compact_angular_packed',
         'fold_compact_angular_faces','prepare_compact_angular_pass','verify_conic_reduction_chain_20261125')],
        verified/'result.json', reference,*[ROOT/'research/global_formulation'/(n+'.py') for n in
        ('conic','cone_reduction','feasibility','conditioning','equilibration','slater_margin','solver_gate',
         'sdpa_cli','checkpoint_solver')],ROOT/'scripts/run_sdpa_checkpoint_20261125.py']
    before={str(p.relative_to(ROOT)):solver_gate.file_digest(p) for p in executed_sources}
    started=time.monotonic()
    def progress(stage,**details):
        item=dict(stage=stage,elapsed_seconds=time.monotonic()-started,**details)
        with (out/'progress.jsonl').open('a') as stream:stream.write(json.dumps(item)+'\n')
        print(json.dumps(item),flush=True)
    check=json.loads((verified/'result.json').read_text())
    if check.get('status')!='EXACT_CONIC_REDUCTION_CHAIN_VERIFIED':raise ValueError('The reduction chain has not been verified')
    solver_gate.require_clean_audit(check['fixed_point_audit'])
    artifacts=dict(check['bound_artifacts'])
    for name,sha in artifacts.items():
        if solver_gate.file_digest(ROOT/name)!=sha:raise ValueError('A verified artifact changed')
    assert check['presolve_fixed_point'] and check['all_exact_reduction_proofs_verified']
    assert check['all_original_coordinates_reconstructed'] and check['verified_stages']==check['total_stages']==1
    assert check['final_preparation_receipt_sha256']==solver_gate.file_digest(prepared/'result.json')
    assert check['scientific_registration']==solver_gate.check_registered_input(
        check['frozen_input_sha256'],prepared.parent/'registration/result.json')
    for src in (prepared/'compiled.exact.json',prepared/'substitutions.exact.json'):
        assert artifacts[str(src.relative_to(ROOT))]==solver_gate.file_digest(src)
    checkpoint_path=out/'representation_checkpoint.json'
    ledger=(ROOT/args.checkpoint_ledger).resolve()
    assert ledger.is_relative_to(ROOT/'results') and sys.argv[-2]=='--checkpoint-ledger'
    assert not any((out/name).exists() for name in
                   ('input.dat-s','solver_ready.json','result.json','fixed_point_audit.json'))
    paths=(ledger,checkpoint_path)
    bindings={str(p.relative_to(ROOT)):solver_gate.file_digest(p) for p in paths}
    prior=json.loads(ledger.read_text())
    assert prior['status']=='PASS_BOUNDED_RESEARCH_CHECK' and prior['lock_owner']=='wrapper'
    assert prior['runner_sha256']==before['scripts/run_bounded_scientific_long_5gb_20261122.py']
    script=file(producer)
    assert prior['checker_sha256']==before[script] and prior['command']==[script,*sys.argv[1:-2]]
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
        scalar_cones=sum(len(b['entries'])==1 for b in P['blocks']),
        PSD_blocks=sum(len(b['entries'])>1 for b in P['blocks']),
        largest_PSD_block=max(len(b['entries']) for b in P['blocks']))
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
