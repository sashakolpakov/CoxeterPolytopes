"""Exact upper bound for the conditional distance arrays and replay of both sides."""
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
import sys,json,os,gc
ROOT = Path(__file__).resolve().parents[1]


def chain(P,n):
    from research.global_formulation import compact_conditional_moments as M
    from research.global_formulation.compact_distances import root,correlations
    v = dict.fromkeys(P['variables'],Q(0))
    d,D = f'A{n}',('A',n)
    for k in ('N_'+d,'state_none','num_none_'+d,f'path_none_0_{n}','bin_0_0'):
        v[k] = Q(1)
    v['corner_1'] = Q(comb(n,2))
    for k in ('E_'+d,'cost_none_'+d,'slot_0_0_2'):
        v[k] = Q('.9')
    W = [Q(0)]*n
    L,U = correlations(D)
    def aim(t):
        return Q(t/(1+root(1-t*t))*10**10//1,10**10)
    top = (n-1)//2
    W[top] = aim(Q('.91') if n==9 else root(Q(5,6)))
    for j in reversed(range(top)):
        W[j] = aim((L[j][j+1]+U[j][j+1])/(2*M.t(W[j+1])))
    X = list(map(Q,('.54','.62','.67','.69','.71')))
    for j in range(n):
        i = min(j,n-1-j)
        W[j] = W[i]
        v[f'X_{d}_{j}'] = X[i]
        v[f'Z_{d}_{j}'] = M.t(W[j])
        v[f'wall_scale_{d}_{j}'] = (1-W[j]**2)/(1+W[j]**2)
    for k,x in M.atom(M.scopes(n,D),D,W).items():
        if k in v:
            v[k] = x
    return v


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog')
    p = ArgumentParser()
    p.add_argument('--root',default='results/compact_distance_20261223')
    p.add_argument('--label',default='joint')
    p.add_argument('--output')
    p.add_argument('--replay',action='store_true')
    a = p.parse_args()
    assert a.label.isalnum()
    tree = (ROOT/a.root).resolve()
    assert tree.is_relative_to(ROOT/'results')
    out = tree/a.output if a.output else None
    if out:
        assert a.output.isalnum()
        if not a.replay:
            assert not out.exists()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate
    from research.global_formulation.compact_distance_coupling import verify_lower
    def sha(p):
        return sha256(p.read_bytes()).hexdigest()
    files = [Path(__file__).resolve(),*(ROOT/'research/global_formulation'/q for q in
        ('compact_conditional_moments.py','compact_conditional_shadow.py','compact_distances.py',
         'compact_distance_coupling.py','conic.py','data.py'))]
    def bindings():
        return {str(x.relative_to(ROOT)):sha(x) for x in files}
    before = bindings()
    result = {}
    fails = 0
    for n in (9,10):
        for role in ('lp','sdp'):
            F = tree/f'n{n}'/(a.label+role)
            if not F.exists() and not out:
                continue
            src = F/'model.json'
            record = F/'registration/result.json'
            solver_gate.check_registered_input(sha(src),record)
            P = conic.read_model(src)
            cert = json.loads((F/'lower.json').read_text())
            verify_lower(P,n,cert)
            v = chain(P,n)
            bad = []
            for B in P['blocks']:
                try:
                    conic.psd_pivots([[conic.value(e,v) for e in row] for row in B['entries']])
                except ValueError:
                    bad.append(B['name'])
            if bad:
                print('open',n,role,len(bad),bad[:18],flush=True)
                fails += 1
                continue
            check = conic.check_point(P,v)
            obj = json.loads((F/'objective.json').read_text())
            upper = 1-conic.value({k:Q(x) for k,x in obj.items()},v)
            assert upper==Q(cert['bound'])==Q(9,10)
            key = str(n)+role
            result[key] = dict(lower=upper,upper=upper,matrix=sha(src),lower_certificate=sha(F/'lower.json'),
                   witness=check['candidate_sha256'],equations=len(P['equations']),blocks=len(P['blocks']))
            print('verified',key,result[key],flush=True)
            del P,check
            gc.collect()
    assert not fails and before==bindings()
    if out:
        assert len(result)==4
        doc = dict(status='EXACT_ORIGINAL_CONIC_OPTIMA',checks=result,inputs=before,
                   geometric_review='pending',accepted_bounds_changed=False)
        if a.replay:
            assert json.loads((out/'result.json').read_text())==conic.plain(doc)
        else:
            out.mkdir()
            conic.write_json(out/'result.json',doc)


if __name__=='__main__':
    main()
