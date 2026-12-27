"""Adjoin the joint PSD blocks, retaining the LP diagonals explicitly."""
from argparse import ArgumentParser
from pathlib import Path
import os,sys,json
ROOT = Path(__file__).resolve().parents[1]


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog')
    parser = ArgumentParser()
    parser.add_argument('--parent',required=True)
    args = parser.parse_args()
    base = (ROOT/args.parent).resolve()
    assert base.is_relative_to(ROOT/'results')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,strengthening
    from research.global_formulation import compact_joint_angles as model
    from research.global_formulation.compact_distance_coupling import verify_lower
    from check_compact_time_rectangle import comparison
    from run_compact_distance_model import register
    LP,SDP,out = base/'jointlp',base/'terminalsdp',base/'jointsdp'
    assert not out.exists()
    n = json.loads((base/'scope.json').read_text())['dimension']
    assert n in (9,10)
    def key(f):
        return str(f.relative_to(ROOT))
    def read(f):
        return json.loads(f.read_text())
    paths = [key(Path(__file__).resolve())]
    for f in (LP,SDP):
        gate.check_registered_input(gate.file_digest(f/'model.json'),f/'registration/result.json')
        paths.extend(read(f/'family.json')['implementation_modules'])
        paths.extend(key(f/p) for p in ['model.json','registration/result.json','lower.json','objective.json'])
    paths += [key(LP/'scales.json'),key(LP/'local_lifts.json')]
    paths = list(dict.fromkeys(paths))
    def bind():
        return {p:gate.file_digest(ROOT/p) for p in paths}
    before = bind()
    cases = model.local(n,True)
    parent = conic.read_model(SDP/'model.json')
    old = conic.read_model(LP/'model.json')
    P = model.build(parent,n,True,comparison)
    assert set(P['variables'])>=set(old['variables'])
    assert P['metadata']['intrinsic_feature_coordinates']==26
    # The generic checker matches principal minors only by identical block names.
    # Keep each diagonal, also checking its row against the full matrix.
    matrices = {b['name']:b['entries'] for b in P['blocks'] if b['name'].startswith('law_') and len(b['entries'])>1}
    count = 0
    for b in old['blocks']:
        name,sep,i = b['name'].rpartition('_d')
        if sep and name in matrices:
            assert b['entries']==[[matrices[name][int(i)][int(i)]]]
            P['blocks'].append(b)
            count += 1
    assert count==sum(map(len,matrices.values()))>0
    assert len(set(b['name'] for b in P['blocks']))==len(P['blocks'])
    extra = strengthening.compare_and_test(old,P,None)
    lower = read(SDP/'lower.json')
    verify_lower(P,n,lower)
    assert read(SDP/'objective.json')==read(LP/'objective.json')
    assert before==bind()
    out.mkdir()
    for name,doc in [('model',P),('lower',lower),('objective',read(SDP/'objective.json')),
                     ('scales',dict.fromkeys(P['variables'],1) | read(LP/'scales.json'))]:
        conic.write_json(out/(name+'.json'),doc)
    source = read(LP/'local_lifts.json')
    source.update(source_bindings=before,local_cases=cases,exact_lp_retention=extra,
                  explicit_diagonals=count)
    family = read(LP/'family.json')
    family.update(family_id=f'compact_{n}_joint_sdp',source_references=paths,
                  implementation_modules=paths,local_lift_receipt=key(out/'local_lifts.json'))
    conic.write_json(out/'family.json',family)
    conic.write_json(out/'local_lifts.json',source)
    register(SDP/'model.json',out/'model.json',out)
    verify_lower(conic.read_model(out/'model.json'),n,read(out/'lower.json'))
    assert before==bind()
    conic.write_json(out/'inherited_bound.json',dict(status='EXACT_LOWER_ONLY',
        original_sha256=gate.file_digest(out/'model.json'),lower_bound=lower['bound'],
        accepted_bounds_changed=False,external_review='pending'))


if __name__=='__main__':
    main()
