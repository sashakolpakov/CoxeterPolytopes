"""Register the retained-angle extension and verify matching primal and dual values."""
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction as Q
import os,sys,json,gc
ROOT = Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the scientific watchdog')
    p = ArgumentParser()
    p.add_argument('--parent',required=True)
    p.add_argument('--role',choices=('lp','sdp'),required=True)
    p.add_argument('--check-only',action='store_true')
    args = p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,strengthening
    from research.global_formulation import compact_retained_angles as model
    from research.global_formulation.compact_distance_coupling import verify_lower
    from check_compact_joint_optima import chain
    from check_compact_joint_separation import paths
    from check_compact_single_wall_laws import build
    from run_compact_distance_model import register
    base = (ROOT/args.parent).resolve()
    assert base.is_relative_to(ROOT/'results')
    source = base/('joint'+args.role)
    folder = base/('retained'+args.role)
    sdp = args.role=='sdp'
    def key(f):
        return str(f.relative_to(ROOT))
    def read(f):
        return json.loads(f.read_text())
    n = read(base/'scope.json')['dimension']
    assert n in (9,10)
    gate.check_registered_input(gate.file_digest(source/'model.json'),source/'registration/result.json')
    files = [key(Path(__file__).resolve()),'research/global_formulation/compact_retained_angles.py',
             model.DESCRIPTION,'scripts/check_compact_chain_angles.py','scripts/check_compact_joint_optima.py',
             'research/global_formulation/compact_label_moments.py',key(base/'scope.json')]
    files += [key(source/k) for k in ('model.json','registration/result.json','objective.json','lower.json')]
    files += read(source/'family.json')['implementation_modules']
    for tag in ('chainsep4','prefend5','prefend9','walllaw3','endrect2'):
        path = ROOT/f'results/compact_{tag}_20261223.json'
        r = read(path)
        f = r['command'][0]
        assert r['status']=='PASS_BOUNDED_RESEARCH_CHECK'
        assert r['checker_sha256']==gate.file_digest(ROOT/f),tag
        files.extend((key(path),f))
    if sdp and not args.check_only:
        files.append(key(base/'retainedlp/model.json'))
    files = list(dict.fromkeys(files))
    def bind():
        return {f:gate.file_digest(ROOT/f) for f in files}
    before = bind()
    cases = model.local(n)
    parent = conic.read_model(source/'model.json')
    P,stats = model.build(parent,n,sdp,paths)
    assert P['metadata']['intrinsic_feature_coordinates']==26
    assert len(set(b['name'] for b in P['blocks']))==len(P['blocks'])
    assert stats['positions']==n and stats['rectangles']==4
    print('local',cases,stats,'size',len(P['variables']),len(P['blocks']),flush=True)
    old = chain(parent,n)
    law,_ = build(parent,n,Q(23,50))
    row = {b['name']:b['entries'][0][0] for b in P['blocks'][len(parent['blocks']):]}
    key1,key2 = 'light_end_square_A'+str(n),f'joint_end_A{n}_0'
    sep = {key1:conic.value(row[key1],old),key2:conic.value(row[key2],law)}
    assert max(sep.values())<0
    v = {k:(old[k]+9*law[k])/10 for k in old}
    lower = read(source/'lower.json')
    obj = {k:Q(u) for k,u in read(source/'objective.json').items()}
    verify_lower(P,n,lower)
    assert 1-conic.value(obj,v)==Q(lower['bound'])==Q(9,10)
    check = conic.check_point(P,v)
    digest = check['candidate_sha256']
    print('attainment',n,args.role,digest,flush=True)
    del parent,check
    gc.collect()
    assert before==bind()
    if args.check_only:
        return
    extra = None
    if sdp:
        extra = strengthening.compare_and_test(conic.read_model(base/'retainedlp/model.json'),P,None)
    folder.mkdir()
    for name,doc in [('model',P),('objective',read(source/'objective.json')),
                     ('lower',lower),('reference',v)]:
        conic.write_json(folder/(name+'.json'),doc)
    conic.write_json(folder/'local_lifts.json',dict(status='RETAINED_ANGLE_LIFT_PASSED',
        source_bindings=before,exact_lp_retention=extra,old_point_excluded=sep,
        local_cases=cases,comparisons=stats,lower_certificate_replayed=True,
        independent_source_review='pending'))
    conic.write_json(folder/'family.json',dict(family_id=f'compact_{n}_retained_{args.role}',
        parameter_domain=f'Every compact chamber of dimension {n}. No label or distance cutoff.',
        uniform_lift_argument=model.DESCRIPTION,source_references=files,
        moment_registry='All rows evaluated on the same original marked vertex and summed by occurrence.',
        implementation_modules=files,local_lift_receipt=key(folder/'local_lifts.json'),
        rank_conditions_treatment='Moment rank unrestricted. Exact retention at fixed dimension.',
        independence_status='Separating old rows on original coordinates. No increase in certified optimum.'))
    register(source/'model.json',folder/'model.json',folder)
    frozen = conic.read_model(folder/'model.json')
    verify_lower(frozen,n,read(folder/'lower.json'))
    point = {k:Q(u) for k,u in read(folder/'reference.json').items()}
    assert conic.check_point(frozen,point)['candidate_sha256']==digest
    assert 1-conic.value({k:Q(u) for k,u in read(folder/'objective.json').items()},point)==Q(9,10)
    assert before==bind()
    conic.write_json(folder/'result.json',dict(status='EXACT_MINIMUM_VERIFIED',dimension=n,
        role=args.role,minimum=Q(9,10),attaining_point_for_upper=digest,lower_certificate=gate.file_digest(folder/'lower.json'),
        original_sha256=gate.file_digest(folder/'model.json'),accepted_bounds_changed=False,
        external_review='pending',native_solver_invoked=False))


if __name__=='__main__':
    main()
