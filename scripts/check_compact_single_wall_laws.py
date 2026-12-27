"""Independent one-wall laws in the two connected chains. No solver."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import os,sys,gc,json,argparse
ROOT = Path(__file__).resolve().parents[1]


def sq(x):
    assert x>=0
    unit = 10**36
    a = Q(isqrt(x*unit**2//1),unit)
    assert a*a<=x<(a+Q(1,unit))**2
    return a


def build(P,n,mix):
    from research.global_formulation.compact_distances import inverse
    from check_compact_chain_angles import point
    D = ('A',n)
    N = range(n)
    C = inverse(D)
    def reflect(a):
        return a+a[:n-5][::-1]
    times = reflect(list(map(Q,['.853','.921','.942','.951','.954'])))
    X = reflect(list(map(Q,['.563','.663','.708','.738','.756'])))
    W = [Q(z/(1+sq(1-z*z))*10**12//1,10**12) for z in times]
    T = [2*w/(1+w*w) for w in W]
    H = [(1-w*w)/(1+w*w) for w in W]
    v = point(P,n,W,X,Q('.9'))
    Rad = {}
    def put(name,base,*terms):
        assert name in v
        r = sum((abs(c)/10**36 for c,x in terms if x),Q(0))
        v[name] = base+sum(c*sq(x) for c,x in terms)
        if r:
            Rad[name] = r
    d = f'A{n}'
    atom = {}
    for i in N:
        tag = f'{d}_{i}'
        j = 0 if 2*i>=n-1 else n-1
        c = C[i][j]/C[i][i]
        diag = C[j][j]-c*C[i][j]
        h,t = H[i],T[i]
        assert t*t+h*h==1 and h>0
        q = diag/4
        assert 0<q<1
        l2 = h*h/(1-q)
        assert 1>C[i][i]*l2*(1+c/2)**2,('native',n,i,float(t))
        r2 = l2*q
        assert r2==l2-h*h
        atom[i] = j,c,l2
        v[f'normal_product_{tag}_{i}'] = mix*r2
        put('wall_scale_'+tag,(1-mix)*h,(mix,l2))
        put('Z_'+tag,(1-mix)*t,(mix*t,1/(1+r2)))
        put('centre_transverse_'+tag,Q(0),(mix*X[j]/2,l2*C[j][j]),
            (-mix*c*X[i]/2,l2*C[i][i]))
        for k in N:
            if k!=i:
                a = C[j][k]-c*C[i][k]
                put(f'transverse_{tag}_{k}',Q(0),(mix*a/2,l2/C[k][k]))
    for i,k in combinations(N,2):
        j,c,b = atom[i]
        u,e,f = atom[k]
        a = C[j][u]-c*C[i][u]-e*C[j][k]+e*c*C[i][k]
        put(f'normal_product_{d}_{i}_{k}',Q(0),(mix*mix*a/4,b*f))
    return v,Rad


def robust(P,n,mix):
    from research.global_formulation import conic
    v,r = build(P,n,mix)
    def loss(row):
        return sum((abs(c)*r[k] for k,c in row.items() if k in r),Q(0))
    assert all(loss(row)==0 and conic.value(row,v)==0 for row in P['equations'])
    bad = []
    active = 0
    for block in P['blocks']:
        B = block['entries']
        E = [sum(map(loss,row)) for row in B]
        if not any(E):
            continue
        active += 1
        A = [[conic.value(w,v) for w in row] for row in B]
        for i,u in enumerate(E):
            A[i][i] -= u
        try:
            conic.psd_pivots(A)
        except ValueError as exc:
            bad.append((block['name'],float(A[0][0]) if len(B)==1 else str(exc)))
    if bad:
        print('open law',n,mix,len(bad),bad[:24],flush=True)
        return
    check = conic.check_point(P,v)
    print('law',n,mix,len(r),active,check['candidate_sha256'],flush=True)
    return v,r


def cover(n,v,rad):
    """The pure pair 1,2 is impossible throughout a closed time rectangle."""
    from research.global_formulation.compact_distances import root,inverse,correlations
    from research.global_formulation import conic
    D = ('A',n)
    C = inverse(D)
    L,U = correlations(D)
    w = Q(1,500)
    a,b = Q('.853'),Q('.921')
    P,F = (a-w)*(b-w)-U[0][1],(a+w)*(b+w)-L[0][1]
    assert P>0 and 4*P*P>(1-(a-w)**2)*(1-(b-w)**2)
    assert 2*F*F<(1-(a+w)**2)*(1-(b+w)**2)
    # All coefficients are rational. Overestimate both the contacts
    # and the factors needed to charge a tilt.
    row = {'': (a*a+b*b)/(w*w)-1}
    for i,t in enumerate((a,b)):
        d = f'A{n}_{i}'
        row[f'time_product_{d}_{i}'] = 1/(w*w)
        row['T_'+d] = -2*t/(w*w)
        H = root(1-(t+w)**2)
        for j in range(n):
            if i==j:
                continue
            diag = C[j][j]-C[i][j]**2/C[i][i]
            if diag>=4:
                continue
            coefficient = root(4-diag,True)/H
            for k in range(n):
                if k!=i and abs(k-j)<=1:
                    h = f'transverse_{d}_{k}'
                    u = root(C[k][k],True) if k==j else -root(C[k][k])/2
                    row[h] = row.get(h,Q(0))+coefficient*u
    deficit = -conic.value(row,v)-sum(abs(c)*rad.get(k,0) for k,c in row.items())
    print('tilt cover',n,len(row),float(deficit),flush=True)
    assert deficit>Q(3,50)
    # Earlier path and prefix scores on these times.
    for i in range(n):
        d = f'A{n}_{i}'
        assert v[f'normal_product_{d}_{i}']>Q(1,40)
        for j in range(i+1,n):
            assert v[f'distinct_{d}_{j}']==1 and v[f'time_product_{d}_{j}']>=U[i][j]


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog')
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate
    from research.global_formulation.compact_distance_coupling import verify_lower
    parser = argparse.ArgumentParser()
    parser.add_argument('--small',action='store_true')
    parser.add_argument('--mix',type=Q,default=Q('.46'))
    args = parser.parse_args()
    assert 0<args.mix<1
    tree = ROOT/'results/compact_distance_20261223'
    bound = tree/'jointbounds/result.json'
    rec = json.loads(bound.read_text())
    files = [Path(__file__).resolve(),bound,*[ROOT/u for u in rec['inputs']],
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
            solver_gate.check_registered_input(sha(path/'model.json'),path/'registration/result.json')
            P = conic.read_model(path/'model.json')
            result = robust(P,n,args.mix)
            if result is None:
                ok = False
                continue
            v,r = result
            cover(n,v,r)
            assert target['lower_certificate']==sha(path/'lower.json')
            cert = json.loads((path/'lower.json').read_text())
            verify_lower(P,n,cert)
            obj = {k:Q(u) for k,u in json.loads((path/'objective.json').read_text()).items()}
            assert set(obj).isdisjoint(r)
            assert 1-conic.value(obj,v)==Q(cert['bound'])==Q(9,10)
            print('verified',n,role,flush=True)
            del P
            gc.collect()
    assert before==bindings() and ok


if __name__=='__main__':
    main()
