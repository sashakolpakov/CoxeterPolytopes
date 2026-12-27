"""Condition and independently verify the frozen scalar rank LPs."""
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation import conic, conditioning, equilibration, cone_reduction, solver_gate

digest = solver_gate.file_digest


def read(path):
    return json.loads(path.read_text())


def condition(out):
    report = []
    for n in range(22,26):
        folder = out/str(n)
        receipt = folder/'verified/result.json'
        record = read(receipt)
        assert record['status']=='EXACT_CONIC_REDUCTION_CHAIN_VERIFIED'
        assert record['all_exact_reduction_proofs_verified'] and record['all_original_coordinates_reconstructed']
        assert record['frozen_input_sha256']==digest(folder/'model.json')
        for name,h in record['bound_artifacts'].items():
            assert digest(ROOT/name)==h
        solver_gate.check_registered_input(record['frozen_input_sha256'],folder/'registration/result.json')
        prepared = folder/('pass'+str(record['stages']))
        p = conic.read_model(prepared/'compiled.exact.json')
        assert record['prepared_matrix_sha256']==conic.digest_bytes(conic.canonical(p))
        q, change, scales, intervals = conditioning.thin_intervals(p)
        assert p == q and not intervals['pairs'] and all(t==1 for t in scales)
        assert all(change[v]=={v:Q(1)} for v in p['variables'])
        scaled, units, multipliers, diag, info = equilibration.equilibrate(
            q, {v:Q(1) for v in q['variables']})
        assert info['all_affine_inverse_identities_checked']
        assert all(units[v]=={v:Q(1)} for v in p['variables'])
        assert all(t>0 for t in multipliers) and all(a==[Q(1)] for a in diag)
        audit = cone_reduction.audit(scaled)
        solver_gate.require_clean_audit(audit)
        report.append(dict(dimension=n, input_sha256=record['frozen_input_sha256'],
            chain_replay_sha256=digest(receipt), pairs=0, unit_columns=True,
            inverse_maps_verified=True, scales=multipliers,
            conditioned_sha256=conic.digest_bytes(conic.canonical(scaled)),audit=audit))
        print(n, 'conditioned', len(p['variables']), len(p['blocks']),audit['passed'],flush=True)
    sources = [Path(__file__), *[ROOT/'research/global_formulation'/(m+'.py') for m in
        ('conditioning','equilibration','cone_reduction','feasibility','solver_gate','conic')]]
    conic.write_json(out/'conditioning.json',dict(status='RANK_LP_CONDITIONING_IDENTITIES_VERIFIED',
        sources={str(p.relative_to(ROOT)):digest(p) for p in sources},
        numerical_solver_exported=False,results=report))


def audit_optima(out):
    rows = read(out/'optima.json')
    assert len(rows)==32 and read(out/'replay.json')['report_sha256']==digest(out/'optima.json')
    assert len({(r['n'],r['sector'],r['mode']) for r in rows})==32
    study = read(out/'conditioning.json')
    assert study['status']=='RANK_LP_CONDITIONING_IDENTITIES_VERIFIED'
    results = []
    for n in range(22,26):
        folder = out/str(n)
        assert study['results'][n-22]['input_sha256']==digest(folder/'model.json')
        p = conic.read_model(folder/'model.json')
        roots = p['metadata']['root_arcs']
        for row in rows:
            if row['n'] != n:
                continue
            case = row['sector']+'_'+row['mode']
            path = folder/'exact'/(case+'.json')
            assert digest(path)==row['certificate_sha256']
            cert = read(path)
            # No graph search, support construction or optimizer.
            goal = {'gap_'+row['mode']:Q(1),**{a:Q(-100) for k,a in roots.items() if k!=row['sector']}}
            assert cert['objective']==goal
            x = {k:Q(v) for k,v in cert['primal']['values'].items()}
            assert set(x)==set(p['variables'])
            assert x[roots[row['sector']]]==1 and all(x[a]==0 for k,a in roots.items() if k!=row['sector'])
            value = Q(row['optimum'])
            assert conic.value(goal,x)==value
            residual = conic.plus(goal,conic.form(-value))
            def accumulate(form,t):
                for name,c in form.items():
                    residual[name]=residual.get(name,Q(0))+t*c
            for block,t in zip(p['blocks'],cert['dual']['scalar_multipliers'],strict=True):
                assert len(block['entries'])==1
                f = block['entries'][0][0]
                t = Q(t)
                slack = conic.value(f,x)
                assert t>=0 and slack>=0 and t*slack==0
                accumulate(f,t)
            for f,t in zip(p['equations'],cert['dual']['equality_multipliers'],strict=True):
                assert conic.value(f,x)==0
                accumulate(f,Q(t))
            assert all(t==0 for t in residual.values())
            results.append(dict(dimension=n,experiment=case,optimum=value,
                                primal_dual_and_complementarity=True,sha256=digest(path)))
        print(n, 'source LP optimality and complementarity passed',flush=True)
    conic.write_json(out/'original_audit.json',dict(status='FROZEN_ROW_OPTIMALITY_VERIFIED',
        source_sha256=digest(Path(__file__)), report_sha256=digest(out/'optima.json'),
        conditioning_sha256=digest(out/'conditioning.json'), geometric_bound_updated=False,results=results))


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared research watchdog with assertions')
    dest = Path(sys.argv[2]).resolve()
    assert dest.is_relative_to(ROOT/'results')
    {'condition':condition,'replay':audit_optima}[sys.argv[1]](dest)
