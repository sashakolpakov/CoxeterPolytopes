"""Solve the registered all-vertex angular LP and replay both vectors exactly."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def inherited_lock():
    target = (ROOT/'formal/.proof-batches/exclusive.lock').stat()
    for fd in range(3,256):
        try:
            st = os.fstat(fd)
        except OSError:
            continue
        if (st.st_dev,st.st_ino)==(target.st_dev,target.st_ino):
            return str(fd)
    raise RuntimeError('Use the scientific watchdog with --parent-lock')


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the scientific watchdog, with assertions enabled')
    os.environ['COXETER_SHARED_LOCK_FD'] = inherited_lock()
    parser = ArgumentParser()
    parser.add_argument('--model',required=True)
    parser.add_argument('--name',default='soplex')
    parser.add_argument('--seconds',default=300,type=int)
    parser.add_argument('--replay',action='store_true')
    args = parser.parse_args()
    folder = (ROOT/args.model).resolve()
    if not folder.is_relative_to(ROOT/'results') or not args.name.isalnum():
        raise ValueError('Use a registered project research model')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate
    from research.global_formulation import projected_lp_solver,projected_soplex
    def ready():
        a = solver_gate.file_digest(folder/'model.json')
        b = solver_gate.file_digest(folder/'objective.json')
        solver_gate.check_registered_input(a,folder/'registration/result.json')
        receipt = solver_gate.verify_native(folder/'ready/input.dat-s',folder/'ready/solver_ready.json')
        assert a==receipt['frozen_input_sha256']
        return dict(preflight=receipt,objective_hash=b,source_sha256=solver_gate.file_digest(Path(__file__)))
    initial = ready()
    problem = conic.read_model(folder/'model.json')
    obj = {k:Q(v) for k,v in json.loads((folder/'objective.json').read_text()).items()}
    assert problem["metadata"]["regime"]=="angle"
    assert problem["metadata"]["objective_coordinate"]=="slack"
    assert obj=={"slack":Q(1)}
    assert initial["objective_hash"]==json.loads((folder/"result.json").read_bytes())["objective_sha256"]
    target = folder/args.name
    if not args.replay:
        projected_soplex.solve_lp(problem,obj,seconds=args.seconds,output=target)
    report = json.loads((target/'result.json').read_text())
    audit = projected_lp_solver.verify_solution(problem,obj,report)
    assert ready()==initial
    print(audit,report['recovery_failures'],flush=True)
    assert audit['exact_optimum_verified']
    point = {k:Q(v) for k,v in report['primal']['values'].items()}
    replay = conic.check_point(problem,point)
    best=Q(audit["lower_bound"])
    assert best==conic.value(obj,point)==point["slack"]
    assert 0<=best<=point["total"]<=1
    useful = {k:str(v) for k,v in point.items() if v and k.startswith(('population_','copies_','energy_','triangles_','quadrilaterals_','silent_','heavy_exchange_'))}
    print("Maximum slack",float(best),"active coordinates",[(k,round(float(Q(v)),7)) for k,v in useful.items()][:32],flush=True)
    if not args.replay:
        conic.write_json(target/'original_check.json',dict(**initial,exact=audit,maximum_slack=best,strict_obstruction_in_relaxation=best==0,
             significant_coordinates=useful,all_cones_checked=len(replay['blocks']),
             point_sha256=replay['candidate_sha256'],accepted_bounds_changed=False))


if __name__=='__main__':
    main()
