"""Freeze and solve exact terminal LPs under the one-process scientific watchdog."""
import argparse
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.global_formulation import conic, solver_gate, projected_lp_solver as check
from research.global_formulation import rank_flow as rf
from check_extremal_projection import starting_prices

NAME = 'research/global_formulation/'
SOURCES = [
    NAME+n for n in ('rank_flow.md', 'rank_flow.py', 'extremal_prices.py', 'extremal_finite.md',
        'extremal_ideal.md', 'extremal_vertex_transfer.md', 'data.py', 'conic.py',
        'solver_gate.py', 'strengthening.py', 'projected_lp_solver.py')
] + ['scripts/'+n for n in ('run_rank_flow.py','check_rank_flow_tail.py',
    'check_extremal_projection.py','check_extremal_vertex_transfer.py','replay_extremal_inputs.py')]
DIMS = range(22,26)
digest = solver_gate.file_digest
write = conic.write_json


def load(p):
    return json.loads(p.read_text())


def bindings():
    return {k:digest(ROOT/k) for k in SOURCES}


def prices(path):
    assert digest(path/'tower.json') == '438a9220cd6efccb96d14326ba946fe643ecc292ac0b4dab4c584b76bc3ed084'
    return starting_prices(path)


def counts(n, ideal, vertices=2):
    # Formal quadrilateral marginals. This is not a geometric realization.
    h = n*int(ideal)
    e = Q(n*vertices+h,2)
    polygons = (n-1)*e/4
    cells = (n-2)*polygons/6
    ordinary = comb(n,2)*vertices
    cusp = Q((n-1)*h,2)
    return dict(finite_vertices=vertices, ideal_ends=h, edges=e, faces=polygons,
                cells=cells, quad=polygons, weight=cells, finite_1=ordinary,
                ideal_2=cusp, quadrilateral_1=ordinary, quadrilateral_2=cusp)


def point_for(n, problem, graph, path, kind):
    point = dict.fromkeys(problem['variables'], Q(0))
    point.update(counts(n, kind=='ideal'))
    gains = {a:row for a,_,_,row in graph.arcs}
    for arc in path:
        point[arc] = Q(1)
    for i, mode in enumerate(rf.MODES):
        point['gap_'+mode] = sum(gains[a][i][0] for a in path)
    return point


def local(n, graph, roots, problem):
    # A full coordinate check on a path through every edge. Construct a
    # prefix and suffix by the network itself, without optimizing costs.
    arcs = {a:(u,v) for a,u,v,_ in graph.arcs}
    @cache
    def prefix(u):
        if u == 'start':
            return ()
        a = graph.incoming[u][0]
        return prefix(arcs[a][0])+(a,)
    @cache
    def suffix(v):
        if v == 'end':
            return ()
        a = graph.out[v][0]
        return (a,)+suffix(arcs[a][1])
    reverse = {v:k for k,v in roots.items()}
    checks = {}
    # Check conservation and exact rank on all arcs using node labels.
    def left(u):
        if u in ('start', 'connected', 'disconnected', 'finite'):
            return n
        if u == 'end':
            return 0
        if u == 'ideal':
            return n-1
        return int(u[1:].split('_')[0])
    for a,(u,v) in arcs.items():
        if u != 'start':
            assert left(u) >= left(v)
        steps = prefix(u)+(a,)+suffix(v)
        assert len(steps) == len(set(steps)) and steps[0] in reverse
        assert all(arcs[x][1] == arcs[y][0] for x,y in zip(steps,steps[1:]))
        kind = reverse[steps[0]]
        assert sum(left(arcs[x][0])-left(arcs[x][1]) for x in steps[1:]) == n-int(kind=='ideal')
        if kind not in checks:
            point = point_for(n,problem,graph,steps,kind)
            report = conic.check_point(problem,point)
            checks[kind] = report['candidate_sha256']
    assert set(checks) == set(rf.KINDS)
    reg = [entry[1] for bank in problem['metadata']['moment_coordinates'].values() for entry in bank]
    assert sorted(reg) == sorted(problem['variables']) and len(reg)==len(set(reg))
    # Atom-by-atom lift. Replace one finite corner and its matching polygon
    # copy by each intrinsic atom. Replay all balance rows and all cones.
    steps = (roots['connected'],)+suffix('connected')
    for j in range(26):
        point = point_for(n, problem, graph, steps, 'connected')
        for side in ('finite', 'quadrilateral'):
            point[side+'_1'] -= 1
            point[side+'_'+str(j)] += 1
        conic.check_point(problem, point)
    return dict(sectors=checks, atom_lifts=26, rank_flow_edges=len(arcs),
                formal_tests_only=True, full_polytope_realizability_asserted=False)


def freeze(out, table, tail):
    doc = load(tail)
    assert doc['status']=='NO_DESCENT_TAIL_ARITHMETIC_PASSED' and doc['terminal_dimensions']==list(DIMS)
    assert all(digest(ROOT/name)==d for name,d in doc['source_bindings'].items())
    src = bindings()
    src[str(tail.relative_to(ROOT))] = digest(tail)
    rates = prices(table)
    out.mkdir()
    write(out/'component_bounds.json', rates)
    src[str((out/'component_bounds.json').relative_to(ROOT))] = digest(out/'component_bounds.json')
    for n in DIMS:
        folder = out/str(n)
        folder.mkdir()
        graph, roots, base, problem = rf.build(n, rates)
        assert solver_gate.scientific_contract(base)==solver_gate.scientific_contract(problem)
        regress = local(n,graph,roots,problem)
        for key, item in [('base',base), ('model',problem)]:
            write(folder/(key+'.json'),item)
        write(folder/'arcs.json',graph.arcs)
        write(folder/'local.json',dict(status='RANK_FLOW_LIFT_REGRESSIONS_PASSED',
                  source_bindings=src, checks=regress))
        write(folder/'family.json',dict(family_id=f'part_I_and_joint_rank_energy_n{n}',
              parameter_domain=f'All terminal polytopes of dimension {n}, both kinds of maximum, all labels',
              uniform_lift_argument=rf.DOC,
              source_references=[rf.DOC,NAME+'extremal_finite.md',NAME+'extremal_ideal.md',doc['manuscript_sha256']],
              moment_registry='Common directed flows and common corner/face counts per unit terminal mass',
              implementation_modules=SOURCES, local_lift_receipt=str((folder/'local.json').relative_to(ROOT)),
              rank_conditions_treatment='Exact full rank flows. Original Gram identities used only before projection.',
              independence_status='Research projection. Catalogue columns conditional on pinned local inputs.'))
        write(folder/'freeze.json',dict(n=n,inputs={key:digest(folder/key) for key in
              ['base.json','model.json','family.json','arcs.json','local.json']},
              scope='separate fixed terminal dimension', variables=len(problem['variables']),
              equations=len(problem['equations']), inequalities=len(problem['blocks'])))
        print(n, 'variables',len(problem['variables']),'equations',len(problem['equations']),
              'inequalities',len(problem['blocks']),flush=True)
    assert all(digest(ROOT/p)==h for p,h in src.items())
    write(out/'sources.json',src)


def frozen(out, n):
    folder = out/str(n)
    for name,h in load(out/'sources.json').items():
        assert digest(ROOT/name)==h
    for name,h in load(folder/'freeze.json')['inputs'].items():
        assert digest(folder/name)==h
    solver_gate.check_registered_input(digest(folder/'model.json'),folder/'registration/result.json')
    rates = load(out/'component_bounds.json')
    graph, roots, base, problem = rf.build(n, rates)
    assert conic.plain(graph.arcs) == load(folder/'arcs.json')
    for name, model in [('base',base), ('model',problem)]:
        assert model == conic.read_model(folder/(name+'.json'))
    return graph, roots, problem


def optimize(n, graph, roots, problem, index, kind):
    mode = rf.MODES[index]
    arc = {a:(u,v,row[index]) for a,u,v,row in graph.arcs}
    penalty = {key:-100 for k,key in roots.items() if k != kind}
    objective = {'gap_'+mode:1, **penalty}
    @cache
    def best(u):
        if u == 'end':
            return (Q(0),None)
        return max((arc[a][2][0]+penalty.get(a,0)+best(arc[a][1])[0], a)
                   for a in graph.out[u])
    def potential(u):
        return best(u)[0]
    optimum = potential('start')
    path, witness = [], []
    node = 'start'
    while node != 'end':
        a = best(node)[1]
        path.append(a)
        node = arc[a][1]
        witness.append(arc[a][2][1])
    assert path[0]==roots[kind]
    point = point_for(n,problem,graph,path,kind)
    costs = {'budget_'+mode:1}
    for a,(u,v,(gain,_)) in arc.items():
        costs['positive_'+a]=potential(u)-potential(v)-gain-penalty.get(a,0)
    prices = {'flow_'+u:potential(u) for u in graph.out}
    dual = dict(upper_bound=str(optimum),
                scalar_multipliers=[str(costs.get(b['name'],0)) for b in problem['blocks']],
                equality_multipliers=[str(prices.get(v,0)) for v in problem['metadata']['equality_labels']])
    report = dict(schema='projected-scalar-lp-exact-optimization-v1', maximize=True,
        status='EXACT_LP_OPTIMUM_VERIFIED', model_sha256=conic.digest_bytes(conic.canonical(problem)),
        objective_sha256=conic.digest_bytes(conic.canonical(objective)),objective=objective,
        objective_value=str(optimum),primal=dict(values=conic.plain(point),objective=str(optimum)),
        dual=dual, method='acyclic LP, exact rational longest path and reduced costs',
        witness=witness, direction=mode, sector=kind, accepted_bounds_changed=False)
    replay(problem,report,index,kind,roots)
    return report


def replay(problem, report, index, kind, roots):
    objective = {'gap_'+rf.MODES[index]:1, **{v:-100 for k,v in roots.items() if k!=kind}}
    assert report['objective']==objective and report['sector']==kind and report['direction']==rf.MODES[index]
    audit = check.verify_solution(problem,objective,report)
    assert audit['exact_optimum_verified']
    conic.check_point(problem,{k:Q(v) for k,v in report['primal']['values'].items()})
    return audit


def experiments(out, verify):
    summary = []
    for n in DIMS:
        graph, roots, problem = frozen(out,n)
        folder = out/str(n)/'exact'
        if not verify:
            folder.mkdir()
        for kind in rf.KINDS:
            for index,mode in enumerate(rf.MODES):
                if kind!='disconnected' and index>=2:
                    continue  # identical columns on the other two sectors
                path = folder/(kind+'_'+mode+'.json')
                if not verify:
                    write(path,optimize(n,graph,roots,problem,index,kind))
                report = load(path)
                audit = replay(problem,report,index,kind,roots)
                row = dict(n=n,sector=kind,mode=mode,optimum=report['objective_value'],
                           witness=report['witness'],certificate_sha256=digest(path),audit=audit)
                summary.append(row)
                print(n, kind, mode, str(row['optimum']), ' '.join(row['witness']),flush=True)
    if verify:
        assert load(out/'optima.json')==summary
        write(out/'replay.json',dict(status='ORIGINAL_LP_PRIMALS_AND_DUALS_VERIFIED',
             checks=len(summary), report_sha256=digest(out/'optima.json'),
             all_sectors_excluded=all(Q(r['optimum'])<=0 for r in summary if r['mode']=='joint'),
             accepted_bound_changed=False))
    else:
        write(out/'optima.json',summary)


def main():
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run with assertions under the shared watchdog')
    parser = argparse.ArgumentParser()
    parser.add_argument('action',choices=('freeze','optimize','replay'))
    parser.add_argument('out',type=Path)
    parser.add_argument('--catalogue-dir',type=Path)
    parser.add_argument('--tail',type=Path)
    a = parser.parse_args()
    out = a.out.resolve()
    assert out.is_relative_to(ROOT/'results')
    if a.action=='freeze':
        freeze(out,a.catalogue_dir,a.tail.resolve())
    else:
        experiments(out,a.action=='replay')


if __name__=='__main__':
    main()
