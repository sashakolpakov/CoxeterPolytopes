"""Freeze the joint-angle extension and replay the inherited lower certificate."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import ast,os,sys,json,gc
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial watchdog')
    p = ArgumentParser()
    p.add_argument('--parent',required=True)
    p.add_argument('--label',default='joint')
    p.add_argument('--role',choices=('lp','sdp'),required=True)
    p.add_argument('--local-only',action='store_true')
    a = p.parse_args()
    base = (ROOT/a.parent).resolve()
    if not base.is_relative_to(ROOT/'results') or not a.label.isalnum():
        raise ValueError('Use project research directory and alphanumeric label')
    n = json.loads((base/'scope.json').read_text())['dimension']
    assert n in (9,10)
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,strengthening
    from research.global_formulation import compact_joint_angles as model
    from research.global_formulation.compact_distance_coupling import verify_lower
    from check_compact_time_rectangle import comparison
    from run_compact_distance_model import register
    sdp = a.role=='sdp'
    source = base/('terminal'+a.role)
    folder = base/(a.label+a.role)
    origin = source/'registration/result.json'
    gate.check_registered_input(gate.file_digest(source/'model.json'),origin)
    def key(path):
        return str(path.relative_to(ROOT))
    paths = [key(Path(__file__).resolve()),'research/global_formulation/compact_joint_angles.py',
             'scripts/check_compact_time_rectangle.py',key(origin),key(source/'lower.json'),
             key(source/'result.json'),key(source/'reference.json'),key(source/'objective.json'),
             *json.loads((source/'family.json').read_text())['implementation_modules']]
    if not a.local_only:
        paths += [model.DESCRIPTION,'research/global_formulation/compact_small_side.md']
        for tag in ('stemcover2','stemcover4','threeside3','sidesquare2','fivecorner1',
                    'tilt1','shortsix1','shortwall8','shortwall9','sharedaxis2','sharedaxis4',
                    'sharedaxis5','pairseven1','fullrank1','timebox2'):
            path = f'results/compact_{tag}_20261223.json'
            r = json.loads((ROOT/path).read_text())
            assert r['status']=='PASS_BOUNDED_RESEARCH_CHECK',tag
            file = r['command'][0]
            assert gate.file_digest(ROOT/file)==r['checker_sha256'],tag
            paths.extend((path,file))
        if sdp:
            paths.append(key(base/(a.label+'lp')/'model.json'))
    paths = list(dict.fromkeys(paths))
    def bindings():
        return {f:gate.file_digest(ROOT/f) for f in paths}
    before = bindings()
    print('current joint files',len(before),before[paths[1]],flush=True)
    cases = model.local(n,sdp)
    parent = conic.read_model(source/'model.json')
    P = model.build(parent,n,sdp,comparison)
    assert P['metadata']['intrinsic_feature_coordinates']==26
    labels = [b['name'] for b in P['blocks']]
    assert len(labels)==len(set(labels))
    old = {k:Q(v) for k,v in json.loads((source/'reference.json').read_text()).items()}
    assert conic.check_point(parent,old)['candidate_sha256']==json.loads(
        (source/'result.json').read_text())['attaining_point_for_upper']
    sep = {}
    for block in P['blocks'][len(parent['blocks']):]:
        if len(block['entries'])==1:
            row = block['entries'][0][0]
            if set(row)<=set(old):
                value = conic.value(row,old)
                if value<0:
                    sep[block['name']] = value
    assert f'five_contacts_D{n}' in sep and f'time_rectangle_D{n}_0_2' in sep
    lower = json.loads((source/'lower.json').read_text())
    verify_lower(P,n,lower)
    print('local fixtures',cases,'separates',list(sep),'array sizes',
          len(P['variables']),len(P['equations']),len(P['blocks']),flush=True)
    del parent
    gc.collect()
    if a.local_only:
        assert before==bindings()
        return
    extra = None
    if sdp:
        extra = strengthening.compare_and_test(conic.read_model(base/(a.label+'lp')/'model.json'),P,None)
    if folder.exists() or before!=bindings():
        raise ValueError('Use fresh folder and unchanged sources')
    folder.mkdir()
    conic.write_json(folder/'model.json',P)
    conic.write_json(folder/'objective.json',json.loads((source/'objective.json').read_text()))
    conic.write_json(folder/'lower.json',lower)
    # Units only. The parent solution cannot be extended.
    conic.write_json(folder/'scales.json',{k:abs(old.get(k,Q(1))) or Q(1) for k in P['variables']})
    sources = dict(status='JOINT_ANGLE_LIFT_PASSED',source_bindings=before,
        exact_lp_retention=extra,old_point_excluded=sep,local_cases=cases,
        lower_certificate_replayed=True,reference_for_conditioning_only=True,
        independent_source_review='pending')
    family = dict(family_id=f'compact_{n}_{a.label}_{a.role}',
        parameter_domain=f'All compact chambers of dimension {n}. No label or distance cutoff.',
        uniform_lift_argument=model.DESCRIPTION,source_references=paths,
        moment_registry='One marked farthest vertex. Conditional joint laws sum to the same endpoint moments.',
        implementation_modules=paths,local_lift_receipt=key(folder/'local_lifts.json'),
        rank_conditions_treatment='Moment rank unrestricted. Exact retention of full fixed-dimension parent.',
        independence_status='Checked violations in old coordinates. No strict increase in the minimum claimed.')
    conic.write_json(folder/'family.json',family)
    conic.write_json(folder/'local_lifts.json',sources)
    register(source/'model.json',folder/'model.json',folder)
    frozen = conic.read_model(folder/'model.json')
    verify_lower(frozen,n,json.loads((folder/'lower.json').read_text()))
    assert bindings()==before
    conic.write_json(folder/'inherited_bound.json',dict(status='EXACT_LOWER_ONLY',
        original_sha256=gate.file_digest(folder/'model.json'),lower_bound=lower['bound'],
        accepted_bounds_changed=False,external_review='pending'))


if __name__=='__main__':
    main()
