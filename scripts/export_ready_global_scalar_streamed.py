#!/usr/bin/env python3
"""Memory-bounded scalar export with the production inverse checks and preflight.

Version of export_ready_global_sdp_20261125.py for a verified canonical
scalar model with no interval pairs. Only row storage, batching of independent
block scales and canonical serialization differ. All final audits operate
on the full matrix. The ordinary export remains necessary for other inputs.
"""
import argparse
from fractions import Fraction as F
import gzip
import json
import os
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]


from functools import lru_cache
import compact_angular_stream as scalar
from fold_compact_angular_packed import Blocks


def load_scalar(path, digest):
    """Decode exactly the canonical one-dimensional blocks of the verified pass."""
    rows, labels = scalar.Packed(), []
    with path.open(encoding="ascii", newline="") as f:
        reader = scalar.Reader(f)
        assert reader.accept('{"blocks":[')
        for block in reader.array_items():
            assert set(block) == {"name", "entries"} and isinstance(block["name"], str)
            assert isinstance(block["entries"], list) and all(isinstance(r, list) for r in block["entries"])
            [[a]] = block["entries"]
            assert isinstance(a, dict) and "0" not in a.values()
            rows.append(a)
            labels.append(block["name"])
        assert reader.accept(',"equations":[],')
        rest = reader.tail()
        assert reader.digest.hexdigest() == digest
    assert rest["schema"] == "coxeter-global-affine-sdp-v1" and rest["metadata"] == {}
    assert isinstance(rest["variables"], list) and rest["variables"]
    assert all(str(rows.numbers[j]) == s for s, j in rows.lookup.items())
    rows.finish(rest["variables"])
    return dict(rest, blocks=Blocks(rows, labels, rest["variables"]), equations=[])


def equilibrate_scalar(problem, reference, digest, conic, equilibration):
    """Apply the ordinary equilibration in bounded groups with one column map.

    Each column unit depends only on the supplied reference. Each block
    scale depends only on its own entries in those units. A group contains
    all variables used by its blocks, with the same reference values.
    """
    assert not problem["equations"]
    columns = {v: 1/equilibration.unit(max(abs(reference.get(v, F(0))), F(1, 10**12)))
               for v in problem["variables"]}
    assert all(s > 0 for s in columns.values())
    change = {v: {v: c} for v, c in columns.items()}
    blocks, scales, diagonals = [], [], []
    seen = set()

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
        for old, new, s, d in zip(source, scaled["blocks"], factors, diag, strict=True):
            assert old["name"] == new["name"] and s > 0 and d == [F(1)]
            [[row]] = new["entries"]
            shared = {k: rational(c.numerator, c.denominator) for k, c in row.items()}
            assert shared == row
            blocks.append(dict(name=new["name"], entries=[[shared]]))
            scales.append(rational(s.numerator, s.denominator))
            diagonals.append([rational(1, 1)])

    pending, terms = [], 0
    for block in problem["blocks"]:
        [[a]] = block["entries"]
        pending.append(block)
        terms += len(a)
        if len(pending) >= 8192 or terms >= 250000:
            group(pending)
            pending, terms = [], 0
    if pending:
        group(pending)
    assert seen == set(columns) and len(blocks) == len(problem["blocks"])
    result = conic.model(problem["variables"], blocks, metadata=dict(
        original_model_sha256=digest, positive_invertible_column_units=True,
        positive_diagonal_congruences=True))
    units = dict(column_scales=columns, block_scales=scales, diagonal_congruences=diagonals,
                 all_affine_inverse_identities_checked=True, original_feasible_set_preserved=True,
                 reference_only_selects_units_and_adds_no_constraints=True)
    return result, change, units


def write_matrix(path, model, conic):
    """Stream canonical JSON in sorted-key order and return its exact digest."""
    import hashlib
    digest = hashlib.sha256()
    with path.open("xb") as f:
        def write(data):
            digest.update(data)
            f.write(data)
        assert set(model) == {"blocks", "equations", "metadata", "schema", "variables"}
        write(b'{"blocks":[')
        for i, block in enumerate(model["blocks"]):
            if i:
                write(b',')
            write(conic.canonical(block))
        tail = {k: v for k, v in model.items() if k != "blocks"}
        write(b'],'+conic.canonical(tail)[1:])
    return digest.hexdigest()


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):raise RuntimeError('Use the scientific watchdog')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared',required=True);parser.add_argument('--verified',required=True)
    parser.add_argument('--reference',required=True);parser.add_argument('--output',required=True)
    args=parser.parse_args();prepared=(ROOT/args.prepared).resolve();verified=(ROOT/args.verified).resolve()
    reference=(ROOT/args.reference).resolve();out=(ROOT/args.output).resolve()
    if out.exists() or any(not p.is_relative_to(ROOT/'results') for p in (prepared,verified,reference,out)):
        raise ValueError('Use retained inputs and fresh output')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,cone_reduction as cr,conditioning,equilibration,slater_margin,solver_gate
    executed_sources=[Path(__file__),*[ROOT/'scripts'/(s+'.py') for s in
        ('export_ready_global_sdp_20261125','compact_angular_stream','fold_compact_angular_packed',
         'fold_compact_angular_faces','prepare_compact_angular_pass','verify_conic_reduction_chain_20261125')],
        verified/'result.json', reference,*[ROOT/'research/global_formulation'/(n+'.py') for n in
        ('conic','cone_reduction','feasibility','conditioning','equilibration','slater_margin','solver_gate',
         'sdpa_cli','checkpoint_solver')],ROOT/'scripts/run_sdpa_checkpoint_20261125.py']
    before={str(p.relative_to(ROOT)):solver_gate.file_digest(p) for p in executed_sources}
    started=time.monotonic();out.mkdir()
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
    P=load_scalar(prepared/'compiled.exact.json',check['prepared_matrix_sha256'])
    substitutions={v:{w:F(c) for w,c in q.items()} for v,q in json.loads((prepared/'substitutions.exact.json').read_text()).items()}
    assert conic.digest_bytes(conic.canonical(substitutions))==check['prepared_substitutions_sha256']
    with (gzip.open(reference,'rt') if reference.suffix=='.gz' else reference.open()) as stream:
        supplied={v:F(c) for v,c in json.load(stream).items()}
    progress('verified_input_loaded',variables=len(P['variables']),cones=len(P['blocks']))
    P,change,_,intervals=conditioning.thin_intervals(P,progress=lambda **d:progress(**d))
    assert not intervals['pairs'] and change=={v:{v:F(1)} for v in P['variables']}
    progress('interval_inverse_identities_verified',pairs=len(intervals['pairs']))
    substitutions={v:cr.substitute(q,change) for v,q in substitutions.items()}
    for item in intervals['pairs']:
        supplied[item['coordinate']]=conic.value(item['defining_row'],supplied)/item['delta']
    # A failed candidate only selects units. It adds no feasible-point restrictions.
    reference_units={v:max(F(1,10**6),min(F(10**6),abs(supplied.get(v,F(1))))) for v in P['variables']}
    P,change,units=equilibrate_scalar(P,reference_units,check['prepared_matrix_sha256'],conic,equilibration)
    progress('unit_inverse_identities_verified')
    substitutions={v:cr.substitute(q,change) for v,q in substitutions.items()}
    scaled_digest=write_matrix(out/'equilibrated.exact.json',P,conic)
    assert solver_gate.file_digest(out/'equilibrated.exact.json')==scaled_digest
    conic.write_json(out/'equilibrated_substitutions.exact.json',substitutions)
    conic.write_json(out/'interval_conditioning.exact.json',intervals)
    conic.write_json(out/'equilibration.exact.json',units)
    checkpoint=dict(status='EQUIVALENT_REPRESENTATION_AWAITING_FINAL_AUDIT',solver_ready=False,
        frozen_input_sha256=check['frozen_input_sha256'],verified_reduction_receipt=str((verified/'result.json').relative_to(ROOT)),
        all_scaling_inverse_identities_verified=True,source_bindings=before,
        bound_artifacts={str((out/name).relative_to(ROOT)):solver_gate.file_digest(out/name) for name in
            ('equilibrated.exact.json','equilibrated_substitutions.exact.json','interval_conditioning.exact.json','equilibration.exact.json')})
    conic.write_json(out/'representation_checkpoint.json',checkpoint)
    progress('equivalent_representation_checkpoint_written')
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
    Q=slater_margin.augmented(P);slater_margin.write_input(out/'input.dat-s',Q)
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
        prepared_substitutions_sha256=conic.digest_bytes(conic.canonical(substitutions)),
        variables=len(P['variables']),cones=len(P['blocks']),strict_auxiliary_seed=seed,preflight=gate,
        numerical_representation=scale_report,
        constraints_added_or_dropped_without_equivalence_proof=False,accepted_bounds_changed=False,
        elapsed_seconds=time.monotonic()-started)
    conic.write_json(out/'result.json',report);print(json.dumps(conic.plain(report)),flush=True)


if __name__=='__main__':main()
