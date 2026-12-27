"""Check sharpened primal and dual brackets on frozen coupled distance models."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import isqrt
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def symmetric_point(problem):
    # A fractional number of A4 copies in the complement of one A2.
    p = dict.fromkeys(problem['variables'],Q(0))
    a,b = Q(9,100),Q(309,1000)
    m,k = Q(7,4),Q(21,16)
    p.update(N_A2=1,N_A4=m,E_A2=a,E_A4=b*m,P_A2_A4=m,P_A4_A4=k,
             V_A2_A4=a*m,V_A4_A2=b*m,V_A4_A4=b*k,
             state_A2=1,short_energy_A2=a,num_A2_A4=m,cost_A2_A4=b*m,marked_cost_A2_A4=a*m,
             corner_0=35-6*m,corner_1=1+6*m)
    for r,count in ((2,1),(4,m)):
        for i in range(r):
            for name,value in (('X',Q(1,5)),('T',Q(5,13)),('Z',Q(1,4)),
                               ('Y',Q(1,26)),('W',Q(1,5))):
                p[f'{name}_A{r}_{i}'] = value*count
    return {k:Q(v) for k,v in p.items()}


def gram_weights(K):
    n = len(K)
    A = [list(row)+[Q(1)] for row in K]
    for i in range(n):
        a = A[i][i]
        assert a>0
        A[i] = [v/a for v in A[i]]
        for j in range(n):
            if j!=i:
                A[j] = [v-A[j][i]*w for v,w in zip(A[j],A[i],strict=True)]
    c = 1/sum(row[-1] for row in A)
    y = [c*row[-1] for row in A]
    assert min(y)>=0 and sum(y)==1
    for row in K:
        assert sum(a*b for a,b in zip(row,y,strict=True))==c
    return y,c


def chain_point(model,problem,psd):
    K = model.majorant(('A',9))
    b = Q(659,1000)
    if psd:
        weights,B = gram_weights(K)
        scale = 10**22
        t = Q(isqrt((b/B)*scale**2//1),scale)
        x = B*t
    else:
        B = min((K[0][0]+K[-1][-1]+2*K[0][-1])/4,(1+model.correlations(('A',9))[1][0][-1])/2)
        x = (b+B)/2
    lines = model.lines()
    u,j = max(((c-x)/l,j) for j,(l,c) in enumerate(lines))
    s = u*u if psd else max(2*q*u-q*q for q in (Q(i,20) for i in range(1,6)))
    point = model.outer_point(problem,10)
    point['short_energy_A1'] = point['marked_cost_A1_A9'] = s
    point['E_A1'] = point['V_A1_A9'] = s
    point['short_half_A9'] = point['short_half_total'] = u
    for r,w in ((1,u),(9,x)):
        for i in range(r):
            T = 2*w/(1+w*w)
            for name,value in (('X',w),('T',T),('Z',T),('Y',w*w/(1+w*w)),('W',w)):
                key = f'{name}_A{r}_{i}'
                point[key] = value
                if 'conditional_'+key in point:
                    point['conditional_'+key] = value
    if not psd:
        return point,None
    l,c = lines[j]
    xi = u/(t*l)
    assert 0<=xi<=1
    parts = [('ordinary_floor_A1_A9',1-xi,None),
             ('conditional_gram_A9',xi,[Q(1)]+[-t*v for v in weights]),
             ('short_square_A9',Q(1),[Q(1),-u])]
    for node,w in enumerate(weights):
        for key in (f'conditional_distance_A9_{node}',f'short_curve_A9_{node}_{j}'):
            parts.append((key,2*xi*t*w,None))
    return point,((1-xi)*b+xi*(2*t*c-t*t*B)-u*u,parts)


def precise_lower(model,problem,n,psd,improved):
    rows = {}
    for S in model.states(n):
        r = S[1] if S else 0
        for D in model.types(n):
            if r+D[1]>n:
                continue
            value = (improved if improved and S==model.SINGLE and D==('A',9)
                     else model.price(n,S,D,psd))
            key = model.label(S)+'_'+model.code(D)
            rows[key] = (value[0],Q(D[1],n-r),value[1])
    bound = min(b/rho for b,rho,_ in rows.values())
    terms = []
    eq = {'mass':bound}
    for k,(b,rho,parts) in rows.items():
        terms.extend(parts)
        terms.append(('count_'+k,b-bound*rho,None))
    for S in model.states(n):
        name = model.label(S)
        size = n-(S[1] if S else 0)
        eq['rank_'+name] = bound/size
        if S:
            eq['marked_totals_'+name] = Q(-1,size)
    for D in model.types(n):
        eq['whole_energy_'+model.code(D)] = 1
    certificate = dict(bound=bound,equality_multipliers=eq,cone_terms=terms)
    model.verify_lower(problem,n,certificate)
    return certificate


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the scientific watchdog, with assertions enabled')
    parser = ArgumentParser()
    parser.add_argument('--root',required=True)
    parser.add_argument('--output',required=True)
    args = parser.parse_args()
    root = (ROOT/args.root).resolve()
    out = (ROOT/args.output).resolve()
    if not root.is_relative_to(ROOT/'results') or not out.is_relative_to(root) or out.exists():
        raise ValueError('Use retained inputs and a fresh output')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_distance_coupling as model,conic,solver_gate
    bindings = {str(Path(__file__).relative_to(ROOT)):solver_gate.file_digest(Path(__file__))}
    summary = {}
    payloads = {}
    for n in (9,10):
        last = None
        for psd in (False,True):
            mode = 'sdp' if psd else 'lp'
            tag = f'n{n}_{mode}'
            folder = root/f'n{n}'/('coupled'+mode)
            source = folder/'model.json'
            digest = solver_gate.file_digest(source)
            previous = json.loads((folder/'result.json').read_text())
            assert digest==previous['source_matrix_sha256']
            registration = folder/'registration/result.json'
            solver_gate.check_registered_input(digest,registration)
            for path in (source,registration,folder/'result.json'):
                bindings[str(path.relative_to(ROOT))] = solver_gate.file_digest(path)
            problem = conic.read_model(source)
            point,imp = (symmetric_point(problem),None) if n==9 else chain_point(model,problem,psd)
            verified = conic.check_point(problem,point)
            cost = sum(point['E_'+model.code(D)] for D in model.types(n))
            cert = precise_lower(model,problem,n,psd,imp)
            b = cert['bound']
            print(tag,'bracket',format(float(b),'.15f'),format(float(cost),'.15f'),
                  'exact',b==cost,flush=True)
            assert Q(previous['lower_bound'])<=b<=cost<=Q(previous['upper_bound'])
            assert cost-b<Q(1,10**(18 if psd else 6))
            if psd:
                assert b==last if n==9 else b>last
            last = cost
            summary[tag] = dict(lower=b,upper=cost,equal=b==cost,source_sha256=digest,
                point_sha256=verified['candidate_sha256'],original_blocks=len(verified['blocks']))
            payloads[tag] = (point,cert)
    out.mkdir()
    for tag,(point,cert) in payloads.items():
        conic.write_json(out/(tag+'_point.json'),point)
        conic.write_json(out/(tag+'_lower.json'),cert)
    for path,digest in bindings.items():
        assert solver_gate.file_digest(ROOT/path)==digest
    conic.write_json(out/'result.json',dict(status='CHECKED_PRIMAL_AND_DUAL_ORIGINAL_ARRAYS',
        models=summary,geometric_bound_changed=False,source_bindings=bindings))


if __name__=='__main__':
    main()
