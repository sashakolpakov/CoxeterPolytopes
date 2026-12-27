"""Serial, resumable face closure for the larger compact angular LPs.

A face file is never a pass or a preflight. Finishing constructs the
ordinary pass-v2 proof, checks it with the repository checker and audits
the result. Full chain replay and conditioned export are separate jobs.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json,os,sys,time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation import conic,cone_reduction as cr,solver_gate as gate
from verify_conic_reduction_chain_20261125 import fractions


def file(path):
    return str(path.resolve().relative_to(ROOT))


def canonical_digest(value):
    return conic.digest_bytes(conic.canonical(value))


def read(path):
    return json.loads(path.read_bytes())


def check(proof,P):
    """Recreate and verify all proven equations before resuming a batch."""
    eq=list(P['equations'])
    u,history=cr.linear_elimination(P['variables'],eq)
    for item in proof:
        allowed=cr.verify_source_faces(P,item['faces'],u)
        added=item['inferred_equations']
        assert added and all(conic.canonical(v) in allowed and cr.substitute(v,u) for v in added)
        eq.extend(added)
        rank=len(history)
        u,history=cr.linear_elimination(P['variables'],eq)
        assert len(history)>rank
    return eq,u,history


def advance(P,rounds,limit,progress,elapsed):
    """One discover step at a time, in the order of cr.close_faces."""
    eq,u,history=check(rounds,P)
    for i in range(limit):
        t=elapsed()
        mapped,faces=cr.discover(P,u)
        if not mapped:
            progress('faces_stable',rounds=len(rounds),equality_rank=len(history))
            return True
        allowed=cr.verify_source_faces(P,faces,u)
        added=[v for v in allowed.values() if cr.substitute(v,u)]
        assert added
        eq.extend(added)
        rank=len(history)
        u,history=cr.linear_elimination(P['variables'],eq)
        assert len(history)>rank
        rounds.append(dict(faces=faces,inferred_equations=added))
        progress('exact_face_closure',round=len(rounds),new_equations=len(added),equality_rank=len(history))
        if elapsed()+max(1.5*(elapsed()-t),120)>770:
            break
    return False


def scalar_pass(P,rounds,progress):
    """Every nonconstant scalar has the identity principal embedding."""
    additions=[v for item in rounds for v in item['inferred_equations']]
    variables=P['variables']
    subs,history=cr.linear_elimination(variables,P['equations']+additions)
    maps,blocks,seen,used=[],[],{},set()
    counts=dict(forced_equations=len(additions),eliminated_variables=len(history),
                removed_constant_cones=0,removed_duplicate_cones=0,removed_PSD_dimensions=0)
    for i,B in enumerate(P['blocks']):
        [[q]]=B['entries']
        v=cr.substitute(q,subs)
        if not any(v):
            matrix=[[v.get('',Q(0))]]
            pivots=conic.psd_pivots(matrix)
            maps.append(dict(kind='constant_PSD',source=i,pivots=pivots))
            counts['removed_constant_cones']+=1
            continue
        K=[[v]]
        key,scale=cr.block_key(K)
        if key in seen:
            j,z=seen[key]
            ratio=scale/z
            assert v==conic.times(ratio,blocks[j]['entries'][0][0])
            counts['removed_duplicate_cones']+=1
        else:
            j,ratio=len(blocks),Q(1)
            seen[key]=(j,scale)
            blocks.append(dict(name=B['name'],entries=K))
            used.update(x for x in v if x)
        maps.append(dict(source=i,kind='principal_congruence',target=j,
                         scale=ratio,keep=[0],embedding=[[Q(1)]]))
    free=[v for v in variables if subs[v]=={v:Q(1)}]
    null=[v for v in free if v not in used]
    if null:
        removed=set(null)
        subs={k:{v:a for v,a in q.items() if v not in removed} for k,q in subs.items()}
    C=conic.model([v for v in free if v in used],blocks)
    proof=dict(schema='exact-cone-reduction-pass-v2',face_rounds=rounds,inferred_equations=additions,
               elimination=history,substitutions=subs,null_directions_fixed_zero=null,
               block_maps=maps,counts=counts)
    progress('scalar_maps_constructed',variables=len(C['variables']),cones=len(blocks),**counts)
    verified=cr.verify_pass(P,C,proof)
    assert all(verified.values())
    progress('pass_equivalence_verified',**verified)
    return C,proof


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run under the shared watchdog with assertions')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--model',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--faces',type=Path)
    parser.add_argument('--max-rounds',type=int,default=4)
    parser.add_argument('--finish',action='store_true')
    args=parser.parse_args()
    root=(ROOT/args.model).resolve()
    out=(ROOT/args.output).resolve()
    prev=(ROOT/args.faces).resolve() if args.faces else None
    assert root.is_relative_to(ROOT/'results') and out.parent==root and not out.exists()
    assert not prev or prev.parent==root
    assert 1<=args.max_rounds<=100
    start=time.monotonic()
    def elapsed():
        return time.monotonic()-start
    def progress(stage,**data):
        obj=dict(stage=stage,elapsed_seconds=elapsed(),**data)
        with (out/'progress.jsonl').open('a') as log:
            log.write(json.dumps(obj)+'\n')
        print(json.dumps(obj),flush=True)
    orig=root/'model.json'
    reg=root/'registration/result.json'
    refs=[orig,reg,Path(__file__),ROOT/'scripts/verify_conic_reduction_chain_20261125.py']
    refs.extend(ROOT/'research/global_formulation'/x for x in
                ('conic.py','cone_reduction.py','feasibility.py','solver_gate.py','constraint_policy.json'))
    if prev:
        refs.extend((prev/'result.json',prev/'rounds.exact.json'))
    def bind():
        return {file(x):gate.file_digest(x) for x in refs}
    before=bind()
    digest=before[file(orig)]
    registration=gate.check_registered_input(digest,reg)
    assert registration['kind']=='checked_constraint_extension'
    out.mkdir()
    conic.write_json(out/'source_bindings.json',before)
    P=conic.read_model(orig)
    assert P['metadata']['regime']=='angle' and all(len(B['entries'])==1 for B in P['blocks'])
    contract=gate.scientific_contract(P)
    source=canonical_digest(P)
    progress('loaded_source',variables=len(P['variables']),cones=len(P['blocks']))
    rounds=[]
    seed=dict(frozen_input=file(orig),frozen_input_sha256=digest,source_matrix_sha256=source,
              source_bindings=before,scientific_contract=contract,scientific_registration=registration,
              solver_ready=False,accepted_bounds_changed=False,geometric_constraints_added=False)
    def unchanged():
        assert bind()==before and registration==gate.check_registered_input(digest,reg)
    if prev:
        x=read(prev/'result.json')
        assert x['status']=='EXACT_FACE_CHECKPOINT_NOT_SOLVER_READY' and x['solver_ready'] is False
        assert x['scientific_registration']==registration and x['frozen_input_sha256']==digest
        assert x['source_matrix_sha256']==source
        assert x['rounds_sha256']==before[file(prev/'rounds.exact.json')]
        for f,d in x['source_bindings'].items():
            assert gate.file_digest(ROOT/f)==d
        rounds=fractions(read(prev/'rounds.exact.json'))
        assert len(rounds)==x['rounds']
        assert x['closure_complete']==args.finish
    if not args.finish:
        stable=advance(P,rounds,args.max_rounds,progress,elapsed)
        conic.write_json(out/'rounds.exact.json',rounds)
        result=dict(seed,status='EXACT_FACE_CHECKPOINT_NOT_SOLVER_READY',
                    presolve_fixed_point=False,rounds=len(rounds),closure_complete=stable,
                    rounds_sha256=gate.file_digest(out/'rounds.exact.json'),elapsed_seconds=elapsed())
    else:
        assert prev
        C,proof=scalar_pass(P,rounds,progress)
        subs=proof['substitutions']
        conic.write_json(out/'compiled.exact.json',C)
        conic.write_json(out/'substitutions.exact.json',subs)
        conic.write_json(out/'reduction_proof.exact.json',proof)
        target=canonical_digest(C)
        chain=[dict(source_matrix_sha256=source,target_matrix_sha256=target,source_model=file(orig),
                    target_model=file(out/'compiled.exact.json'),proof=file(out/'reduction_proof.exact.json'),
                    proof_sha256=gate.file_digest(out/'reduction_proof.exact.json'),exact_equivalence_replayed=True)]
        audit=cr.audit(C)
        conic.write_json(out/'fixed_point_audit.json',audit)
        progress('post_pass_audit',fixed_point=audit['passed'],**audit['counts'])
        result=dict(seed,status=('EXACT_REDUCTION_FIXED_POINT' if audit['passed']
                                 else 'EXACT_REDUCTION_CHECKPOINT_NOT_SOLVER_READY'),
                    presolve_fixed_point=audit['passed'],conditioning_and_native_preflight_still_required=True,
                    prepared_matrix_sha256=target,prepared_substitutions_sha256=canonical_digest(subs),
                    compiled_variables=len(C['variables']),compiled_cones=len(C['blocks']),
                    reduction_chain=chain,elapsed_seconds=elapsed())
    unchanged()
    conic.write_json(out/'result.json',result)
    progress('checkpoint_written',status=result['status'],closure_complete=result.get('closure_complete'))


if __name__=='__main__':
    main()
