"""Test path inequalities and one-variable squares on the saved joint optima.

No change to the registered arrays. The propagation argument uses the
exact squared correlation on each path, including the native angle.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import argparse,os,sys,json

def verify(D,path,e,depth):
    from research.global_formulation.compact_distances import root
    from research.global_formulation.compact_label_moments import endpoints
    from research.global_formulation.compact_distances import inverse
    size = len(path)
    kind,rank = D
    assert 4<=size<=rank and 0<e<Q('.02')
    if kind=='B':
        diag = [Q(2*(i+1)) if i+1<rank else Q(rank) for i in path]
        def corr(i,j):
            a,b = sorted((path[i]+1,path[j]+1))
            return Q(a,b)
    else:
        assert kind in ('A','D','E')
        C = inverse(D)
        diag = [C[i][i] for i in path]
        def corr(i,j):
            return C[path[i]][path[j]]**2/(diag[i]*diag[j])
    def bounds(i,j):
        k = corr(i,j)
        return root(k),root(k,True)
    H = [bounds(j,j+1) for j in range(size-1)]
    bonds = [(i,j,*bounds(i,j)) for i in range(size) for j in range(i+2,size)]
    spectrum = [endpoints(i,5) for i in range(3,34)]
    stats = [0,0,0]
    def check(a,b,k):
        stats[0] += 1
        data = [(a,b)]
        for l,h in H:
            x,y = data[-1]
            if y<l*l:
                return True
            left,right = l*l/y,min(1,(h+e)**2/x) if x else Q(1)
            if left>=1:
                return True
            data.append((left,right))
        # In all directions bounded away from one, no nonzero
        # residual can occur. On an adjacent such pair, if the
        # product gap is less than half the scale product, the
        # adjacent product equals its correlation exactly.
        for repeat in range(2):
            for i in list(reversed(range(size-1)))+list(range(size-1)):
                l,h = H[i]
                x,y = data[i]
                z,w = data[i+1]
                exact = max(y,w)<=1-3*e and (1-y)*(1-w)>=4*e*e
                L,R = (corr(i,i+1),)*2 if exact else (l*l,(h+e)**2)
                u,v = max(x,L/w),min(y,R/z) if z else y
                if u>v or u>=1:
                    return True
                data[i] = (u,v)
                data[i+1] = (max(z,L/v),min(w,R/u))
                if data[i+1][0]>data[i+1][1] or data[i+1][0]>=1:
                    return True
        # The native contact of a pure wall on axis i is
        # 1/sqrt(C_ii*(1-time_i^2)). The labels after 32 and
        # the dotted half-line all remain in the final interval.
        for i,(x,y) in enumerate(data):
            if y<=1-3*e:
                u,v = 1/(diag[i]*(1-x)),1/(diag[i]*(1-y))
                if v<spectrum[-1][0]**2 and all(v<a0*a0 or u>b0*b0 for a0,b0 in spectrum):
                    stats[1] += 1
                    return True
        for i,j,l,h in bonds:
            x,y = data[i]
            z,w = data[j]
            p = Q(0) if y<=1-3*e else e
            q = Q(0) if w<=1-3*e else e
            if y>=1 or w>=1:
                continue
            low = root(x*z)-h-root(p,True)-root(q,True)-root(p*q,True)
            high = root(y*w,True)-l
            if low<=0:
                continue
            u = low/root((1-x+p)*(1-z+q),True)
            den = root((1-y)*(1-w))
            if not den or high>=den:
                continue
            v = high/den
            if v<spectrum[-1][0] and all(v<a0 or u>b0 for a0,b0 in spectrum):
                stats[1] += 1
                return True
        if k<=0:
            print('unresolved band',D,path,str(e),float(a),float(b),flush=True)
            return False
        mid = (a+b)/2
        stats[2] = max(stats[2],depth-k+1)
        return check(a,mid,k-1) and check(mid,b,k-1)
    ok = check(Q(0),Q(1),depth)
    print('intervals',D,path,str(e),stats,ok,flush=True)
    return ok



def paths(D,size):
    from research.global_formulation.data import graph
    edges = graph(*D)
    def extend(P):
        if len(P)==size:
            if P[0]<P[-1]:
                yield tuple(P)
            return
        for j in sorted(edges[P[-1]]):
            if j not in P:
                yield from extend(P+[j])
    for i in range(len(edges)):
        yield from extend([i])


def central_interval():
    # Consecutive orthogonality on the seven middle positions of A9.
    # The root r solves 81*r^2-89*r+20=0. Then the pairs 3-5
    # and 5-7 have simple contacts, all other non-neighbours are dotted.
    from research.global_formulation.compact_distances import root
    from research.global_formulation.compact_label_moments import endpoints
    from itertools import combinations
    def K(i,j):
        return Q(i*(10-j),j*(10-i))
    def data(r):
        x = {5:r}
        for j in (4,3,2):
            x[j] = x[10-j] = K(j,j+1)/x[j+1]
        assert all(0<a<1 for a in x.values())
        return x
    assert 89**2-4*81*20==1441
    lo,hi = [(89+root(1441,flag))/162 for flag in (False,True)]
    assert Q('.7837')<lo<hi<Q('.7838')
    x,y = data(lo),data(hi)
    assert x[3]==x[7]==lo*Q(27,28) and K(3,5)==K(5,7)==Q(3,7)
    assert lo>Q(2,3)
    # With alpha=27/28, 28*(4*alpha*(r-2/3)^2-(1-r)*(1-alpha*r))
    # has coefficients 81, -89 and 20.
    alpha = Q(27,28)
    assert (3*alpha*28,28*(1+alpha-16*alpha/3),28*(16*alpha/9-1))==(81,-89,20)
    for i,j in combinations(range(2,9),2):
        if j==i+1 or (i,j) in ((3,5),(5,7)):
            continue
        a,b = min(x[i],y[i]),min(x[j],y[j])
        assert root(a*b)-root(K(i,j),True)>root((1-a)*(1-b),True)
    assert endpoints(11,6)[1]**2<1/(5*(1-lo))<1/(5*(1-hi))<endpoints(12,6)[0]**2
    print('A9 central obstruction verified',float(lo),float(hi),flush=True)


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog with assertions')
    base = Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(base))
    from research.global_formulation import conic
    from research.global_formulation.compact_distances import correlations
    from check_compact_joint_optima import chain
    p = argparse.ArgumentParser()
    p.add_argument('--eps',type=Q,default=Q(1,500))
    p.add_argument('--size',type=int,default=6)
    p.add_argument('--cover-only',action='store_true')
    a = p.parse_args()
    tree = base/'results/compact_distance_20261223'
    bound = tree/'jointbounds/result.json'
    doc = json.loads(bound.read_text())
    files = [Path(__file__).resolve(),bound,*[base/q for q in doc['inputs']],
             base/'research/global_formulation/compact_label_moments.py']
    def digest(path):
        return sha256(path.read_bytes()).hexdigest()
    def bindings():
        return {str(f.relative_to(base)):digest(f) for f in files}
    for f,h in doc['inputs'].items():
        assert digest(base/f)==h
    if not a.cover_only:
        for n in (9,10):
            lp = tree/f'n{n}'/'jointlp/soplex'
            files.extend([lp/'result.json',lp/'original_check.json'])
    before = bindings()
    print('bindings',before,flush=True)
    central_interval()
    ok = True
    from research.global_formulation.compact_distances import types
    for D in types(10):
        if D[1]<7:
            continue
        windows = list(paths(D,a.size))
        assert windows
        for path in windows:
            ok &= verify(D,path,a.eps,24)
    for n in (9,10):
        scope = n-a.size+1
        assert scope>0
        if a.cover_only:
            continue
        name = f'A{n}'
        L,H = correlations(('A',n))
        for role in ['lp','sdp']:
            src = tree/f'n{n}'/('joint'+role)/'model.json'
            chk = doc['checks'][str(n)+role]
            assert digest(src)==chk['matrix']
            P = conic.read_model(src)
            v = chain(P,n)
            assert conic.check_point(P,v)['candidate_sha256']==chk['witness']
            costs = []
            for i in range(scope):
                cost = sum(v[f'normal_product_{name}_{j}_{j}'] for j in range(i,i+a.size))
                for j in range(i,i+a.size-1):
                    key = f'{name}_{j}_{j+1}'
                    cost += v['time_product_'+key]-L[j][j+1]+2*(1-v['distinct_'+key])
                costs.append(cost)
            print('chain certificate',n,role,'maximum window score',float(max(costs)),flush=True)
            assert v['N_'+name]==1 and max(costs)<a.eps
            if role=='lp':
                path = src.parent/'soplex'
                pnt = {k:Q(t) for k,t in json.loads((path/'result.json').read_text())['primal']['values'].items()}
                assert conic.check_point(P,pnt)['candidate_sha256']==json.loads(
                    (path/'original_check.json').read_text())['point_sha256']
                assert pnt[f'N_B{n}']==1
                gaps = []
                for j in range(n):
                    h = f'B{n}_{j}'
                    for k,t,z in [('time',pnt['T_'+h],pnt[f'time_product_{h}_{j}']),
                                  ('reciprocal cosh',1-2*pnt['Y_'+h],1-pnt[f'time_product_{h}_{j}'])]:
                        r = Q(t*1000//1,1000)
                        gaps.append((z-2*r*t+r*r,j+1,k,r))
                s,j,k,r = min(gaps)
                print('B square',n,j,k,r,float(s),flush=True)
                ok &= s<0
            del P
    assert before==bindings() and ok


if __name__=='__main__':
    main()
