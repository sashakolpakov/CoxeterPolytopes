"""Freeze compact LP/SDP inputs and register literal fixed-scope extensions."""
from argparse import ArgumentParser
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]


def register(parent,child,folder):
    import register_global_constraint_change_20261125 as register_job
    old = sys.argv
    try:
        sys.argv = [register_job.__file__,'--parent',str(parent),'--input',str(child),
                    '--family-record',str(folder/'family.json'),'--output',str(folder/'registration')]
        register_job.main()
    finally:
        sys.argv = old


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the scientific watchdog, with assertions enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--dimension',type=int,choices=(9,10),required=True)
    parser.add_argument('--output',required=True)
    args = parser.parse_args()
    out = (ROOT/args.output).resolve()
    if out.exists() or not out.is_relative_to(ROOT/'results'):
        raise ValueError('Use a fresh research output directory')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_distances as model,conic,solver_gate
    n = args.dimension
    paths = [str(Path(__file__).relative_to(ROOT)),model.DESCRIPTION,
             'scripts/finite57_literal_weights_audit_20261024.py',
             'results/compact_component_profiles_20261222.json',
             'results/compact_nonsingle_trial1_20261222.json',
             'results/compact_common_walls_20261222.json',
             *['research/global_formulation/'+p+'.py' for p in
               ('compact_distances','data','conic','solver_gate','strengthening')]]
    def hashes():
        return {key:solver_gate.file_digest(ROOT/key) for key in paths}
    before = hashes()
    for key in paths:
        if key.endswith('.json'):
            assert json.loads((ROOT/key).read_text())['status']=='PASS_BOUNDED_RESEARCH_CHECK'
    parent = None
    # Validate this new finite rank scope separately, before registering
    # anything as an extension within the scope.
    reference = {('A',r) for r in range(1,n+1)} | {('B',r) for r in range(2,n+1)}
    reference |= {('D',r) for r in range(4,n+1)} | {('E',r) for r in (6,7,8)}
    reference |= {('F',4),('H',3),('H',4),('I',2)}
    assert set(model.types(n))==reference
    out.mkdir(parents=True)
    conic.write_json(out/'scope.json',dict(dimension=n,all_possible_components=sorted(reference),
        dihedral_pool='I2 contains every integer label >=5',full_rank_supplied=True,
        all_parabolic_masses_zero_by_compactness=True,
        parent_scope='new compact marked-vertex scope',old_dimension_57_retention_claimed=False,
        geometric_review='pending',sources=before))
    for level,label in enumerate(('counts','lp','sdp')):
        problem,obj = model.build(n,level)
        contract = solver_gate.scientific_contract(problem)
        assert contract['threshold']==contract['upper_dimension']==n
        checks = model.local_checks(problem,n)
        replay = model.price_replay(problem,n)
        assert hashes()==before
        folder = out/label
        folder.mkdir()
        for name,value in [('model',problem),('objective',obj),('direct_certificate',replay),
                           ('reference',replay['attaining_point'])]:
            conic.write_json(folder/(name+'.json'),value)
        conic.write_json(folder/'local_lifts.json',dict(status='COMPACT_LOCAL_LIFT_PASSED',
            source_bindings=before,checks=checks,scientific_contract=contract,
            model_sha256=solver_gate.file_digest(folder/'model.json')))
        if parent:
            family = dict(family_id=f'compact_{n}_marked_distance_{label}',
                parameter_domain=f'All compact Coxeter {n}-polytopes, any strict interior centre and any farthest vertex, no upper bound on labels or edge lengths',
                uniform_lift_argument=model.DESCRIPTION,source_references=paths,
                moment_registry='One common marked-vertex registry for component and distance moments, with the 26 incident corner marginals',
                implementation_modules=paths,
                local_lift_receipt=str((folder/'local_lifts.json').relative_to(ROOT)),
                rank_conditions_treatment='Full rank n and conditioned ranks exact. All Gram rank-one and integer restrictions relaxed.',
                independence_status='Exact direct certificate and attaining point show whether the objective changes')
            conic.write_json(folder/'family.json',family)
            register(parent,folder/'model.json',folder)
        parent = folder/'model.json'
        print(label,n,len(problem['variables']),len(problem['equations']),len(problem['blocks']),
              'exact minimum',replay['exact_minimum_energy'],flush=True)
    if hashes()!=before:
        raise ValueError('A source changed during generation')


if __name__=='__main__':
    main()
