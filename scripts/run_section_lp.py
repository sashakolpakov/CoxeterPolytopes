"""Freeze, condition and certify the uniform section LP under the research watchdog."""
import json
import os
from pathlib import Path
from fractions import Fraction as Q
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation import conic, solver_gate, section_lp as lp
from research.global_formulation import projected_lp_solver as verifier
from audit_rank_flow import condition

R=ROOT/'results'
PARENT=R/'rank_flow_20261221'
DIMENSIONS=range(22,26)
WITNESS='joint'
digest=solver_gate.file_digest
write=conic.write_json
SOURCES=[Path(__file__),ROOT/lp.DOC,ROOT/lp.__file__,ROOT/'scripts/audit_section_squares.py',
         ROOT/'scripts/audit_rank_flow.py',ROOT/verifier.__file__,ROOT/conic.__file__,
         R/'rank_flow_descent_20261221.json',PARENT/'original_audit.json']
SOURCES.extend(ROOT/'research/global_formulation'/('section_'+s+'.md') for s in
               ('connected','finite','ideal'))


def read(path):
    return json.loads(path.read_bytes())


def relative(path):
    return str(path.relative_to(ROOT))


def bind(files):
    return {relative(p):digest(p) for p in files}


def setup(paths,audit):
    note=read(audit)
    assert note['status']=='ORIGINAL_CHART_SQUARES_VERIFIED'
    assert note['checker_sha256']==digest(ROOT/'scripts/audit_section_squares.py')
    src=bind(SOURCES+[audit])
    rows={}
    for k,path in zip(lp.KINDS,paths,strict=True):
        sector='finite' if k=='disconnected' else k
        rec=note['results'][sector]
        path=path/(sector+'.json')
        report=read(path)
        assert digest(path)==rec['squares_sha256'] and report['counts']==rec['counts']
        raw=path.with_suffix('.jsonl.gz')
        assert digest(raw)==rec['charts_sha256']==report['archive_sha256']
        src.update(bind([raw,path]))
        src.update(report['source_bindings'])
        rows[k]=report['rows']
    for name,h in src.items():
        assert digest(ROOT/name)==h
    return rows,src


def parent(n):
    folder=PARENT/str(n)
    solver_gate.check_registered_input(digest(folder/'model.json'),folder/'registration/result.json')
    model=conic.read_model(folder/'model.json')
    hashes={r['experiment']:r['sha256'] for r in read(PARENT/'original_audit.json')['results'] if r['dimension']==n}
    points={}
    for k in lp.KINDS:
        name=k+'_'+WITNESS
        file=folder/'exact'/(name+'.json')
        assert digest(file)==hashes[name]
        points[k]={i:Q(v) for i,v in read(file)['primal']['values'].items()}
        assert points[k][model['metadata']['root_arcs'][k]]==1 and points[k]['gap_joint']>0
        conic.check_point(model,points[k])
    return model,points


def freeze(out,audit,*paths):
    rows,src=setup(paths,audit)
    out.mkdir()
    for n in DIMENSIONS:
        base,points=parent(n)
        cases=lp.coefficients(rows,n)
        d=out/str(n)
        d.mkdir()
        problem=lp.build(base,cases)
        assert solver_gate.scientific_contract(problem)['threshold']==n
        # Local regressions in every sector. Independently check a zero-mass
        # section and the cancellation for every affine comparison.
        tests={}
        for k in lp.KINDS:
            z=next(v for v,t in cases.items() if t[0]==k)
            point=lp.substitute(points[k],cases,z)
            tests[k]=conic.check_point(problem,point)['candidate_sha256']
        combined={}
        for block in problem['blocks']:
            label=block['name']
            if label=='joint_cap' or label.startswith(('square_','projection_')):
                if label not in ('joint_cap',*[w+'_'+k for w in ('square','projection') for k in lp.KINDS]):
                    continue
                combined=conic.plus(combined,conic.times(2 if label.startswith('projection_') else 1,
                                                    block['entries'][0][0]))
        assert combined.pop('gap_joint')==-1
        assert combined=={z:B-2*a+q for z,(_,a,q,B,_) in cases.items() if B-2*a+q}
        write(d/'sections.json',cases)
        write(d/'model.json',problem)
        sources={**src,**bind([d/'sections.json'])}
        write(d/'local.json',dict(status='SECTION_LIFT_REGRESSIONS_PASSED',
            source_bindings=sources,charts=len(cases),sectors=tests,checked_original_rows=True,
            exact_cancellation=True,geometric_coverage_conditional=True))
        write(d/'family.json',dict(family_id='supporting_squares_'+str(n),
            parameter_domain=f'All marked finite-volume polytopes at dimension {n} after descent',
            uniform_lift_argument=lp.DOC,source_references=[lp.DOC,relative(audit)],
            moment_registry='Previous rank profiles plus masses, energy and one pairing per sector',
            implementation_modules=list(sources),local_lift_receipt=relative(d/'local.json'),
            rank_conditions_treatment='Component schemas retained, shared Euclidean Gram data before projection',
            independence_status='New square multipliers. Conditional on manuscript routing and local geometry.'))
        print(n,len(cases),len(problem['variables']),len(problem['blocks']),flush=True)
    write(out/'sources.json',src)


def solve(out,replay):
    proof=read(out/'conditioning.json')
    assert proof['status']=='RANK_LP_CONDITIONING_IDENTITIES_VERIFIED'
    for name,h in {**read(out/'sources.json'),**proof['sources']}.items():
        assert digest(ROOT/name)==h
    summary=[]
    for n in DIMENSIONS:
        d=out/str(n)
        item=proof['results'][n-22]
        h=digest(d/'model.json')
        assert item['input_sha256']==h and item['chain_replay_sha256']==digest(d/'verified/result.json')
        solver_gate.require_clean_audit(item['audit'])
        solver_gate.check_registered_input(h,d/'registration/result.json')
        cases={v:(k,Q(a),Q(q),Q(B),label) for v,(k,a,q,B,label) in read(d/'sections.json').items()}
        p=conic.read_model(d/'model.json')
        base,parents=parent(n)
        assert lp.build(base,cases)==p
        for kind in (*lp.KINDS,None):
            name=kind or 'all'
            file=d/('proof_'+name+'.json')
            if not replay:
                write(file,lp.optimum(p,cases,parents,kind))
            cert=read(file)
            objective={'gap_joint':1}
            if kind:
                objective.update({v:Q(-100) for k,v in p['metadata']['root_arcs'].items() if k!=kind})
            assert cert['objective']==objective
            result=verifier.verify_solution(p,objective,cert)
            assert result['exact_optimum_verified']
            x={k:Q(v) for k,v in cert['primal']['values'].items()}
            assert x[p['metadata']['root_arcs'][cert['sector']]]==1
            assert kind is None or cert['sector']==kind
            conic.check_point(p,x)
            v=Q(cert['objective_value'])
            assert v<=0 and v==Q(result['upper_bound'])
            assert all(Q(y)*conic.value(t['entries'][0][0],x)==0 for t,y in
                zip(p['blocks'],cert['dual']['scalar_multipliers'],strict=True))
            summary.append(dict(dimension=n,sector=name,case=cert['active_section'],
                value=str(v),certificate_sha256=digest(file),audit=result))
            print(n,name,float(v),cert['active_section'],flush=True)
    if replay:
        assert summary==read(out/'optima.json')
        write(out/'replay.json',dict(status='ALL_TERMINAL_SECTION_LPS_VERIFIED',
            all_dimensions=[v['dimension'] for v in summary if v['sector']=='all'],
            objective_supremum=max(Q(v['value']) for v in summary),optima_sha256=digest(out/'optima.json'),
            conditional_on_source_geometric_reductions=True,accepted_bound_changed=False))
    else:
        write(out/'optima.json',summary)


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared watchdog with assertions')
    action=sys.argv[1]
    dest=Path(sys.argv[2]).resolve()
    assert dest.is_relative_to(R)
    if action=='freeze':
        freeze(dest,*(Path(p).resolve() for p in sys.argv[3:]))
    elif action=='condition':
        condition(dest)
    else:
        assert action in ('solve','replay')
        solve(dest,action=='replay')
