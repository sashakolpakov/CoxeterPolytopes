"""Exact LP solve and replay on the frozen section models.

The original solve command stopped when comparing serialized rational
penalties against Fraction objects for the first proof. Preserve that
file, recompute its contents and compare JSON to JSON throughout.
"""
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from run_section_lp import (ROOT, R, DIMENSIONS, lp, conic, solver_gate,
                            parent, verifier, read, write, digest)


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
                candidate=lp.optimum(p,cases,parents,kind)
                if file.exists():
                    assert read(file)==conic.plain(candidate)
                else:
                    write(file,candidate)
            cert=read(file)
            objective={'gap_joint':1}
            if kind:
                objective.update({v:Q(-100) for k,v in p['metadata']['root_arcs'].items() if k!=kind})
            assert cert['objective']==conic.plain(objective)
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
        assert digest(Path(__file__))==read(out/'solver.json')['solver_sha256']
        write(out/'replay.json',dict(status='ALL_TERMINAL_SECTION_LPS_VERIFIED',
            all_dimensions=[v['dimension'] for v in summary if v['sector']=='all'],
            objective_supremum=max(Q(v['value']) for v in summary),optima_sha256=digest(out/'optima.json'),
            conditional_on_source_geometric_reductions=True,accepted_bound_changed=False))
    else:
        write(out/'optima.json',summary)
        write(out/'solver.json',dict(solver_sha256=digest(Path(__file__)),
            original_driver_sha256=digest(ROOT/'scripts/run_section_lp.py'),
            comparison='Match serialized objective to conic.plain(objective), then verify every rational coefficient'))


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared watchdog with assertions')
    action=sys.argv[1]
    dest=Path(sys.argv[2]).resolve()
    assert dest.is_relative_to(R) and action in ('solve','replay')
    solve(dest,action=='replay')
