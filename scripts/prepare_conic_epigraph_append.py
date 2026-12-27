"""Replay a first conic pass after appending free coordinates and scalar cones."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import sys
import time

import prepare_conic_scalar_append as scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial scientific watchdog with assertions and --parent-lock')
    os.environ['COXETER_SHARED_LOCK_FD'] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    for name in ('model','parent-prepared','output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    model, parent, out = ((ROOT/p).resolve() for p in (args.model,args.parent_prepared,args.output))
    if (any(not p.is_relative_to(ROOT/'results') for p in (model,parent,out)) or
            out.parent != model or model == parent.parent or out.exists()):
        raise ValueError('Use a registered child, a parent first pass and a fresh child output')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import cone_reduction as cr, conic, solver_gate as gate
    from verify_conic_reduction_chain_20261125 import fractions
    rel, read = scalar.relative, scalar.read
    start = time.monotonic()

    def digest(value):
        return conic.digest_bytes(conic.canonical(value))

    def progress(stage, **data):
        line = json.dumps(dict(stage=stage,elapsed_seconds=time.monotonic()-start,**data))
        with (out/'progress.jsonl').open('a') as stream:
            stream.write(line+'\n')
        print(line,flush=True)

    previous = parent/'result.json'
    receipt_hash = gate.file_digest(previous)
    old = read(previous)
    assert old['status'] in ('EXACT_REDUCTION_FIXED_POINT','EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY')
    item, = old['reduction_chain']
    assert old['solver_ready'] is False and item['exact_equivalence_replayed'] is True
    src, original = parent.parent/'model.json', model/'model.json'
    target_path = parent/'compiled.exact.json'
    proof_path = parent/'reduction_proof.exact.json'
    subs_path = parent/'substitutions.exact.json'
    reg, old_reg = model/'registration/result.json', parent.parent/'registration/result.json'
    assert old['frozen_input'] == item['source_model'] == rel(src)
    assert item['target_model'] == rel(target_path) and item['proof'] == rel(proof_path)
    source_paths = set(old['source_bindings']) | {rel(p) for p in (
        previous,src,original,target_path,proof_path,subs_path,reg,old_reg,__file__,scalar.__file__,
        cr.__file__,conic.__file__,gate.__file__,ROOT/'scripts/solve_compact_distance_lp.py',
        ROOT/'scripts/verify_conic_reduction_chain_20261125.py',ROOT/'research/global_formulation/feasibility.py',
        ROOT/'research/global_formulation/constraint_policy.json')}

    def bind():
        return {k:gate.file_digest(ROOT/k) for k in sorted(source_paths)}

    before = bind()
    assert before[rel(previous)] == receipt_hash and before[rel(proof_path)] == item['proof_sha256']
    assert all(before[k] == v for k,v in old['source_bindings'].items())
    parent_hash, child_hash = before[rel(src)], before[rel(original)]
    assert parent_hash == old['frozen_input_sha256'] == read(reg)['parent_input_sha256']
    registered = gate.check_registered_input(child_hash,reg)
    parent_registration = gate.check_registered_input(parent_hash,old_reg)
    assert parent_registration == old['scientific_registration']
    out.mkdir()
    conic.write_json(out/'source_bindings.json',before)
    base = conic.read_model(src)
    assert digest(base) == item['source_matrix_sha256'] and gate.scientific_contract(base) == old['scientific_contract']
    parent_vars, equations, n_old = base['variables'],base['equations'],len(base['blocks'])
    prefix = scalar.canonical_blocks(base['blocks'],n_old,conic)
    del base
    gc.collect()
    child = conic.read_model(original)
    assert child['variables'][:len(parent_vars)] == parent_vars and child['equations'] == equations
    new_vars = child['variables'][len(parent_vars):]
    assert new_vars and not set(new_vars).intersection(parent_vars)
    new_blocks = child['blocks'][n_old:]
    assert new_blocks and scalar.canonical_blocks(child['blocks'],n_old,conic) == prefix
    assert all(len(b['entries']) == len(b['entries'][0]) == 1 for b in new_blocks)
    # Each appended coordinate is free in the inherited affine elimination and
    # survives in a literal positive scalar cone, even after the old substitutions.
    visible = set()
    for block in new_blocks:
        [[row]] = block['entries']
        if len(row) == 1:
            name, scale = next(iter(row.items()))
            if scale > 0:
                visible.add(name)
    assert set(new_vars) <= visible
    source_sha = digest(child)
    contract = gate.scientific_contract(child)
    added = len(new_blocks)
    progress('checked_scalar_epigraph_extension',parent_cones=n_old,added_scalar_cones=added,added_variables=len(new_vars))

    target = conic.read_model(target_path)
    assert digest(target) == item['target_matrix_sha256'] == old['prepared_matrix_sha256']
    assert not target['metadata'] and not target['equations']
    assert len(target['variables']) == old['compiled_variables'] and len(target['blocks']) == old['compiled_cones']
    proof = fractions(read(proof_path))
    assert proof['schema'] == 'exact-cone-reduction-pass-v2'
    subs = {v:{k:Q(a) for k,a in q.items()} for v,q in read(subs_path).items()}
    assert digest(subs) == old['prepared_substitutions_sha256'] and proof['substitutions'] == subs
    assert set(subs) == set(parent_vars) and target['variables'] == [v for v in parent_vars if subs[v] == {v:Q(1)}]
    for name in new_vars:
        subs[name] = {name:Q(1)}
    proof['substitutions'] = subs
    target['variables'].extend(new_vars)
    scalar.extend(child,n_old,target,proof,cr)
    cr.verify_pass(child,target,proof)
    progress('pass_equivalence_verified',variables=len(target['variables']),cones=len(target['blocks']),**proof['counts'])
    del child,new_blocks,equations
    gc.collect()
    matrix_sha,subs_sha = digest(target),digest(subs)
    new_target,new_proof = out/'compiled.exact.json',out/'reduction_proof.exact.json'
    conic.write_json(new_target,target)
    conic.write_json(out/'substitutions.exact.json',subs)
    conic.write_json(new_proof,proof)
    del proof,subs
    gc.collect()
    chain = [dict(source_matrix_sha256=source_sha,target_matrix_sha256=matrix_sha,source_model=rel(original),
                  target_model=rel(new_target),proof=rel(new_proof),proof_sha256=gate.file_digest(new_proof),
                  exact_equivalence_replayed=True)]
    report = dict(solver_ready=False,conditioning_and_native_preflight_still_required=True,
                  frozen_input=rel(original),frozen_input_sha256=child_hash,source_matrix_sha256=source_sha,
                  prepared_matrix_sha256=matrix_sha,prepared_substitutions_sha256=subs_sha,
                  compiled_variables=len(target['variables']),compiled_cones=len(target['blocks']),reduction_chain=chain,
                  scientific_contract=contract,scientific_registration=registered,source_bindings=before,
                  warm_parent_pass=rel(previous),parent_input_sha256=parent_hash,appended_scalar_cones=added,
                  appended_identity_substitutions=len(new_vars),accepted_bounds_changed=False,geometric_constraints_added=False)
    try:
        audit = cr.audit(target)
    except cr.Contradiction as exc:
        conic.write_json(out/'contradiction.exact.json',exc.proof)
        report.update(status='EXACT_POST_REDUCTION_OBSTRUCTION_REQUIRES_CHAIN_REVIEW',presolve_fixed_point=False)
    else:
        conic.write_json(out/'fixed_point_audit.json',audit)
        report.update(status='EXACT_REDUCTION_FIXED_POINT' if audit['passed'] else 'EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY',
                      presolve_fixed_point=audit['passed'])
        progress('post_pass_audit',fixed_point=audit['passed'],**audit['counts'])
    assert before == bind() and registered == gate.check_registered_input(child_hash,reg)
    assert parent_registration == gate.check_registered_input(parent_hash,old_reg)
    conic.write_json(out/'result.json',dict(report,elapsed_seconds=time.monotonic()-start))
    progress('checkpoint_written',status=report['status'])


if __name__ == '__main__':
    main()
