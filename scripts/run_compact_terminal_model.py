"""Register the terminal distance extension and verify the original-array LP and SDP certificates."""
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
    parser.add_argument('--label',default='terminal')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--check-only',action='store_true')
    modes.add_argument('--test-walls',action='store_true')
    args = parser.parse_args()
    parent = (ROOT/args.parent).resolve()
    if not parent.is_relative_to(ROOT/'results') or not args.label.isalnum():
        raise ValueError('Use a project research directory and an alphanumeric label')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate,strengthening
    from research.global_formulation import compact_terminal_model as model
    from run_compact_distance_model import register
    n = json.loads((parent/'scope.json').read_text())['dimension']
    local_files = [str(Path(__file__).relative_to(ROOT)),model.DESCRIPTION,
                   'research/global_formulation/compact_terminal_model.py',
                   *['research/global_formulation/compact_'+f+'.py' for f in
                     ('transverse','angle_gap','wall_scales','angle_support','basis',
                      'conditional_shadow','conditional_moments','moved_spin','label_moments')]]
    if args.test_walls:
        paths = local_files+json.loads((parent/'facesdp/family.json').read_text())['implementation_modules']
        before = {k:solver_gate.file_digest(ROOT/k) for k in paths}
        print('bindings',before,flush=True)
        print('local geometry',model.local_wall_test(n),flush=True)
        assert before=={k:solver_gate.file_digest(ROOT/k) for k in paths}
        return
    for level,role in enumerate(('lp','sdp'),1):
        origin = parent/('face'+role)
        folder = parent/(args.label+role)
        if folder.exists():
            raise FileExistsError(folder)
        registration = origin/'registration/result.json'
        solver_gate.check_registered_input(solver_gate.file_digest(origin/'model.json'),registration)
        paths = [*local_files,*model.price_receipts(ROOT),
                 str(registration.relative_to(ROOT)),str((origin/'result.json').relative_to(ROOT)),
                 *json.loads((origin/'family.json').read_text())['implementation_modules']]
        def bindings():
            return {k:solver_gate.file_digest(ROOT/k) for k in paths}
        before = bindings()
        P,obj = model.build(n,level)
        result = model.local_checks(P,n,role=='sdp')
        if args.check_only:
            print(role,result['price'],result['lines'],flush=True)
            continue
        retained = None
        if role=='sdp':
            other = conic.read_model(parent/(args.label+'lp')/'model.json')
            retained = strengthening.compare_and_test(other,P,None)
        if before!=bindings():
            raise ValueError('Stale local check')
        folder.mkdir()
        sources = dict(status='TERMINAL_DISTANCE_LIFT_PASSED',source_bindings=before,
                       additional_lp_retention=retained,checked_lines=result['lines'],
                       point_sha256=result['point_sha256'],original_cones_checked=result['ncones'],
                       rank_one_recovery_claimed=False,external_review='pending')
        family = dict(family_id=f'compact_{n}_terminal_{role}',
            parameter_domain=f'All compact Coxeter polytopes in dimension {n}, no distance or label cutoff',
            uniform_lift_argument=model.DESCRIPTION,source_references=paths,
            moment_registry='Same marked vertex and corner registry, with a common Gram matrix of all transverse vectors and a common matrix of edge times',
            implementation_modules=paths,local_lift_receipt=str((folder/'local_lifts.json').relative_to(ROOT)),
            rank_conditions_treatment='The Gram blocks are valid for all distributions on actual faces. No moment-rank assertion.',
            independence_status='The new lower bound exceeds a checked feasible cost for the parent')
        for key,item in [('model',P),('objective',obj),('reference',result['point']),
                         ('lower',result['lower']),('family',family),('local_lifts',sources)]:
            conic.write_json(folder/(key+'.json'),item)
        register(origin/'model.json',folder/'model.json',folder)
        source = conic.read_model(folder/'model.json')
        certificate = json.loads((folder/'lower.json').read_text())
        model.verify_lower(source,n,certificate)
        point = {k:Q(v) for k,v in json.loads((folder/'reference.json').read_text()).items()}
        check = conic.check_point(source,point)
        old = Q(json.loads((origin/'result.json').read_text())['upper_bound'])
        bound = Q(certificate['bound'])
        assert bound>old
        upper = 1-conic.value(obj,point)
        assert upper==result['price']==bound
        receipt = dict(status='EXACT_ORIGINAL_CONIC_OPTIMUM',dimension=n,role=role,
            parent_verified_upper=old,lower_bound=bound,upper_bound=upper,attaining_point_for_upper=check['candidate_sha256'],
            tight_component_price=certificate['tight'],original_variables=len(P['variables']),
            original_equalities=len(P['equations']),original_cones=len(P['blocks']),
            source_matrix_sha256=solver_gate.file_digest(folder/'model.json'),
            original_array_certificate_sha256=solver_gate.file_digest(folder/'lower.json'),
            independent_review_complete=False,accepted_bounds_changed=False)
        conic.write_json(folder/'result.json',receipt)
        print(json.dumps(conic.plain(receipt)),flush=True)


if __name__=='__main__':
    main()
