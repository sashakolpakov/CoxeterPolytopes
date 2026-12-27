"""Register the remaining-rank flow and reciprocal comparisons and check direct conic certificates."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog and enable assertions')
    parser = ArgumentParser()
    parser.add_argument('--parent',required=True)
    parser.add_argument('--label',default='paths')
    args = parser.parse_args()
    parent = (ROOT/args.parent).resolve()
    if not parent.is_relative_to(ROOT/'results') or not args.label.isalnum():
        raise ValueError('Use a project research directory and an alphanumeric label')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate,strengthening
    from research.global_formulation import compact_distance_paths as model
    from run_compact_distance_model import register
    n = json.loads((parent/'scope.json').read_text())['dimension']
    for level,role in enumerate(('lp','sdp'),1):
        origin = parent/('coupled'+role)
        folder = parent/(args.label+role)
        if folder.exists():
            raise FileExistsError(folder)
        registration = origin/'registration/result.json'
        solver_gate.check_registered_input(solver_gate.file_digest(origin/'model.json'),registration)
        paths = [str(Path(__file__).relative_to(ROOT)),model.DESCRIPTION,
                 'research/global_formulation/compact_distance_paths.py',
                 str(registration.relative_to(ROOT)),str((parent.parent/'prices2/result.json').relative_to(ROOT)),
                 *json.loads((origin/'family.json').read_text())['implementation_modules']]
        def bindings():
            return {k:solver_gate.file_digest(ROOT/k) for k in paths}
        before = bindings()
        P,obj = model.build(n,level)
        result = model.local_checks(P,n,role=='sdp')
        retained = None
        if role=='sdp':
            other = conic.read_model(parent/(args.label+'lp')/'model.json')
            retained = strengthening.compare_and_test(other,P,None)
        if before!=bindings():
            raise ValueError('Stale local check')
        folder.mkdir()
        sources = dict(status='RANK_PATH_LOCAL_LIFT_PASSED',source_bindings=before,
                       additional_lp_retention=retained,checked_lines=result['lines'],
                       point_sha256=result['point_sha256'],original_cones_checked=result['ncones'],
                       rank_one_recovery_claimed=False,external_review='pending')
        family = dict(family_id=f'compact_{n}_rank_path_{role}',
            parameter_domain=f'All compact Coxeter polytopes in dimension {n}, no distance or label cutoff',
            uniform_lift_argument=model.DESCRIPTION,source_references=paths,
            moment_registry='Same marked vertex and corner registry, with whole-rank flows and short singleton moments on the same states',
            implementation_modules=paths,local_lift_receipt=str((folder/'local_lifts.json').relative_to(ROOT)),
            rank_conditions_treatment='Integral rank paths before averaging. No moment-rank assertion.',
            independence_status='A higher original-array lower certificate separates the exact parent optimum')
        for key,item in [('model',P),('objective',obj),('reference',result['point']),
                         ('lower',result['lower']),('family',family),('local_lifts',sources)]:
            conic.write_json(folder/(key+'.json'),item)
        register(origin/'model.json',folder/'model.json',folder)
        source = conic.read_model(folder/'model.json')
        certificate = json.loads((folder/'lower.json').read_text())
        model.verify_lower(source,n,certificate)
        point = {k:Q(v) for k,v in json.loads((folder/'reference.json').read_text()).items()}
        check = conic.check_point(source,point)
        old = Q(json.loads((parent.parent/'prices2/result.json').read_text())['models'][f'n{n}_{role}']['upper'])
        bound = Q(certificate['bound'])
        assert bound>old
        upper = 1-conic.value(obj,point)
        assert upper==result['price'] and upper>=bound
        receipt = dict(status='EXACT_ORIGINAL_CONIC_BRACKET',dimension=n,role=role,
            parent_optimum=old,lower_bound=bound,upper_bound=upper,attaining_point_for_upper=check['candidate_sha256'],
            tight_component_price=certificate['tight'],original_variables=len(P['variables']),
            original_equalities=len(P['equations']),original_cones=len(P['blocks']),
            source_matrix_sha256=solver_gate.file_digest(folder/'model.json'),
            original_array_certificate_sha256=solver_gate.file_digest(folder/'lower.json'),
            independent_review_complete=False,accepted_bounds_changed=False)
        conic.write_json(folder/'result.json',receipt)
        print(json.dumps(conic.plain(receipt)),flush=True)


if __name__=='__main__':
    main()
