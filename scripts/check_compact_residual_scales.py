"""Check upper bounds on residuals, on original matrices and without a solver."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import os,sys,json,argparse,gc
ROOT = Path(__file__).resolve().parents[1]


def tilted(P,n,scale,weight):
    from research.global_formulation.compact_distances import root,inverse,correlations
    from research.global_formulation.compact_label_moments import endpoints
    from check_compact_chain_angles import point
    from research.global_formulation.compact_conditional_shadow import t
    D = 'A',n
    d = 'A'+str(n)
    times = list(map(Q,['.800','.856','.910','.920','.927']))
    times += times[:n-5][::-1]
    X = list(map(Q,['.53','.63','.70','.736','.755']))
    X += X[:n-5][::-1]
    W = [Q(z/(1+root(1-z*z))*10**10//1,10**10) for z in times]
    T = [t(w) for w in W]
    H = [(1-w*w)/(1+w*w) for w in W]
    L,U = correlations(D)
    P0 = point(P,n,W,X,Q('.9'))
    C = inverse(D)
    N = range(n)
    R = [h*h*(scale**2-1) for h in H]
    S = [h*scale for h in H]
    for i in N:
        tag = f'{d}_{i}'
        j = 0 if 2*i>=n-1 else n-1
        P0['normal_product_'+tag+'_'+str(i)] = R[i]
        P0['wall_scale_'+tag] = S[i]
        P0['Z_'+tag] = T[i]-R[i]/5
        diag = C[j][j]-C[i][j]**2/C[i][i]
        beta = weight*H[i]/root(diag)
        P0['centre_transverse_'+tag] = beta*root(C[j][j])*(X[j]-(U[i][j]+L[i][j])*X[i]/2)
        for k in N:
            if k!=i:
                a = C[j][k]-C[j][i]*C[i][k]/C[i][i]
                P0[f'transverse_{tag}_{k}'] = beta*a/root(C[k][k])
    labels = [sum(endpoints(j,6))/2 for j in range(2,33)]
    spec = {}
    for i,j in combinations(N,2):
        c = (L[i][j]+U[i][j])/2
        B = P0[f'transverse_{d}_{i}_{j}']+P0[f'transverse_{d}_{j}_{i}']
        gap = T[i]*T[j]-c-B
        a = S[i]*S[j]
        # Choose a contact class, then check all inequalities on the resulting moments.
        g = gap/a
        if g>1+Q(1,10000):
            v = Q(0)
            spec[i,j] = 'dotted'
        else:
            floor = -min(P0[f'transverse_{d}_{i}_{j}'],P0[f'transverse_{d}_{j}_{i}'])
            z = min((q for q in labels if gap-q*a>=floor),key=lambda h:abs(g-h))
            spec[i,j] = labels.index(z)+2
            v = T[i]*T[j]-L[i][j]-B-endpoints(spec[i,j],6)[0]*a
        P0[f'normal_product_{d}_{i}_{j}'] = v
    return P0,spec


def diagnose(P,v,n,spec):
    from research.global_formulation.compact_distances import root,inverse,correlations
    from research.global_formulation.compact_label_moments import endpoints
    D = 'A',n
    d = 'A'+str(n)
    K = inverse(D)
    L,U = correlations(D)
    m = v['N_'+d]
    assert m==1
    T = [v[f'T_{d}_{i}'] for i in range(n)]
    H = [1-2*v[f'Y_{d}_{i}'] for i in range(n)]
    W = [v[f'wall_scale_{d}_{i}'] for i in range(n)]
    R = [v[f'normal_product_{d}_{i}_{i}'] for i in range(n)]
    def trans(i,j):
        return v[f'transverse_{d}_{i}_{j}'] if i!=j else Q(0)
    gaps = []
    second = []
    for i in range(n):
        assert T[i]**2==v[f'time_product_{d}_{i}_{i}']==1-H[i]**2
        assert W[i]**2==H[i]**2+R[i]
        assert R[i]>Q(1,20) and 3*R[i]>=H[i]**2
        def coefficient(j,upper):
            return root(K[j][j],upper)*trans(i,j)
        upper = Q(0)
        for j in range(n):
            if i==j:
                continue
            diag = K[j][j]-K[i][j]**2/K[i][i]
            b = coefficient(j,True)-sum(coefficient(k,False)/2
                     for k in range(n) if abs(k-j)==1)
            assert b>=0
            upper += root(diag,True)*b
        gaps.append(upper-W[i]+H[i])
        # Ell is deterministic here. Take s=W in 3r^2 <= 4sA+4(ell-s)^2.
        second.append(3*R[i]-4*W[i]*upper)
    for (i,j),a in spec.items():
        key = f'{d}_{i}_{j}'
        assert v['distinct_'+key]==1 and v['time_product_'+key]==T[i]*T[j]>=L[i][j]
        B = v['normal_product_'+key]+trans(i,j)+trans(j,i)
        assert B>=0
        p,q = T[i]*T[j]-U[i][j]-B,T[i]*T[j]-L[i][j]-B
        if a=='dotted':
            assert p>W[i]*W[j]
        else:
            l,h = endpoints(a,6)
            # Only an enclosure overlap is claimed for the suggested label.
            assert p<=q==l*W[i]*W[j]
        # Test (T) for all gap endpoints, thresholds and ratios.
        # A containing rectangle requires b > (tu-K)/(h_i h_j).
        # If this lower bound reaches 1 there is no such gap.
        # Otherwise exhibit a genuine label between the two bounds.
        if T[i]*T[j]-U[i][j]<H[i]*H[j]:
            assert any(q<=lo*W[i]*W[j] and hi*H[i]*H[j]<=T[i]*T[j]-U[i][j]
                       for lo,hi in (endpoints(m,6) for m in range(2,34))), (n,i,j,a,float(q/(W[i]*W[j])),float((T[i]*T[j]-U[i][j])/(H[i]*H[j])))
        assert p<=1-L[i][j]
    end = 4 if n==9 else 3
    J = list(range(end))+list(range(n-end,n))
    assert sum(R[i] for i in J)>=(Q(1,363) if n==9 else Q(25,2187))
    print('tilted',n,len(spec),'pairs','min R^2',float(min(R)),
          'first slack',float(min(gaps)),'second violation',float(min(second)),flush=True)
    assert min(gaps)>0 and min(second)>Q(1,50)


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog')
    p = argparse.ArgumentParser()
    p.add_argument('--scale',type=Q,default=Q(6,5))
    p.add_argument('--beta',type=Q,default=Q('.201'))
    p.add_argument('--small',action='store_true')
    args = p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic
    from research.global_formulation.compact_distance_coupling import verify_lower
    tree = ROOT/'results/compact_distance_20261223'
    bound = tree/'jointbounds/result.json'
    rec = json.loads(bound.read_text())
    files = [Path(__file__).resolve(),bound,*[ROOT/u for u in rec['inputs']],
             ROOT/'research/global_formulation/compact_label_moments.py',
             ROOT/'scripts/check_compact_chain_angles.py']
    def sha(f):
        return sha256(f.read_bytes()).hexdigest()
    def bindings():
        return {str(f.relative_to(ROOT)):sha(f) for f in files}
    before = bindings()
    assert all(before[f]==h for f,h in rec['inputs'].items())
    print('bindings',before,flush=True)
    ok = True
    for n in (9,10):
        for role in (['sdp'] if args.small else ['lp','sdp']):
            path = tree/f'n{n}'/('joint'+role)
            target = rec['checks'][str(n)+role]
            assert target['matrix']==sha(path/'model.json')
            P = conic.read_model(path/'model.json')
            v,spec = tilted(P,n,args.scale,args.beta)
            assert target['lower_certificate']==sha(path/'lower.json')
            cert = json.loads((path/'lower.json').read_text())
            verify_lower(P,n,cert)
            obj = {k:Q(u) for k,u in json.loads((path/'objective.json').read_text()).items()}
            assert 1-conic.value(obj,v)==Q(cert['bound'])==Q(9,10)
            diagnose(P,v,n,spec)
            bad = []
            for B in P['blocks']:
                if f'A{n}' not in B['name']:
                    continue
                try:
                    conic.psd_pivots([[conic.value(e,v) for e in row] for row in B['entries']])
                except ValueError as e:
                    bad.append((B['name'],str(e)[:35]))
            if bad:
                print('open',n,role,len(bad),bad[:15],flush=True)
                ok = False
            else:
                check = conic.check_point(P,v)
                print('verified',n,role,check['candidate_sha256'],flush=True)
            del P
            gc.collect()
    assert before==bindings() and ok


if __name__=='__main__':
    main()
