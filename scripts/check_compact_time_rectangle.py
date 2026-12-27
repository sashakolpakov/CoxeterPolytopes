"""Scalar time bounds at any gap of the Coxeter angle spectrum.

For t<=T and u<=U, tu-k < b sqrt((1-T^2)(1-U^2)) forces
Q/(lr)<b since the normalized scales l,r are at least the two reciprocal
hyperbolic cosines and Q<=tu-k. Hence Q<=a lr<=a (w l^2 + r^2/w)/2.
Outside the rectangle one squared deviation pays for 1-k >= Q.
This argument holds on each occurrence, including equal or disjoint
walls. Sum before substituting the upper enclosure for K.

This is a local separation test. It does not modify a registered model.
"""
from fractions import Fraction as Q
from itertools import combinations
import os
from pathlib import Path
import sys
import json
from hashlib import sha256


def comparison(V,D,i,j,label,x,y,T,U,w):
    from research.global_formulation.compact_distances import code,correlations
    from research.global_formulation.compact_label_moments import endpoints
    assert 0<=i<j<D[1] and label>=2 and w>0
    assert 0<=x<T<1 and 0<=y<U<1
    L,H = correlations(D)
    k,h = L[i][j],H[i][j]
    terms = 4
    while True:
        a = endpoints(label,terms)[1]
        b = endpoints(label+1,terms)[0]
        if a<b:
            break
        terms *= 2
    assert 0<=a<b<1
    assert T*U<=k or (T*U-k)**2 < b*b*(1-T*T)*(1-U*U)
    d = code(D)
    m = V['N_'+d]
    def terms(i,x,T):
        tag = f'{d}_{i}'
        p = V[f'time_product_{tag}_{i}']
        c = V[f'normal_product_{tag}_{i}']
        return m+c-p,(p-2*x*V['T_'+tag]+x*x*m)/(T-x)**2
    l,s = terms(i,x,T)
    r,t = terms(j,y,U)
    q = V[f'time_product_{d}_{i}_{j}']-h*m-V[f'normal_product_{d}_{i}_{j}']
    q -= V[f'transverse_{d}_{i}_{j}']+V[f'transverse_{d}_{j}_{i}']
    return (1-k)*(s+t)+a*(w*l+r/w)/2-q


def propagation(V,n):
    from research.global_formulation.compact_distances import correlations
    d = f'D{n}'
    L,H = correlations(('D',n))
    m = V['N_'+d]
    price = -m/100
    for i in range(5):
        price += V[f'normal_product_{d}_{i}_{i}']
        if i<4:
            tag = f'{d}_{i}_{i+1}'
            assert L[i][i+1]**2<=Q(i+1,i+2)<=H[i][i+1]**2
            price += V['time_product_'+tag]-L[i][i+1]*m+2*(m-V['distinct_'+tag])
    return price


def arithmetic():
    from research.global_formulation.compact_distances import root
    from research.global_formulation.compact_label_moments import endpoints
    e = Q(1,100)
    h = list(map(Q,('.47','.29','.19','.24','.18')))
    t = list(map(Q,('.88','.956','.981')))
    for i in range(3):
        assert (root(Q(i+1,i+2),True)+e)/root(Q(i+2,i+3))<t[i]
        assert t[i]**2<min(1-h[i]**2,Q('.97'))
    for x,y in zip(h,h[1:]):
        assert 2*e<x*y
    l,u = Q('.7564'),Q('.814')
    assert Q('.813')<(9-root(33,True))/4<(9-root(33))/4<u
    assert l<(31+root(97))/54 and 0<(31-root(97,True))/54<(31-root(97))/54<Q(1,2)
    assert (root(Q(3,4),True)+e)**2*3*u/2<Q('.94')<1-h[3]**2
    assert (root(Q(4,5),True)+e)**2*8/(9*l)<Q('.964')<1-h[4]**2
    def one(r):
        return 2*(1-r)**2/((2*r-1)*(3*r-2))
    def two(r):
        return (3*r-2)**2/((1-r)*(8-9*r))
    def three(r):
        return (8-9*r)**2/((3*r-2)*(45*r-32))
    assert two(Q(7,9))==Q(1,2) and three(Q(7,9))==1
    assert two(Q('.784'))<Q('.8')**2<endpoints(5)[0]**2
    assert one(Q('.784'))<Q(1,2) and three(Q('.813'))<Q(1,4)
    # Numerical inequalities in the dihedral pair argument.
    T = lambda b:4*b/(1+b)**2
    H = lambda b:4*b/(1-b)**2
    assert T(Q('.207'))<Q('.569') and T(Q('.414'))<Q('.829')
    assert 2*T(Q('.207'))*T(Q('.414'))<1
    assert T(Q('.147'))<Q('.45') and T(Q('.09'))<Q('.304')
    assert T(Q('.324'))<Q('.74') and H(Q('.324'))<Q('2.84')
    assert endpoints(9)[0]**2>Q('.88')
    def bounds(m):
        return tuple(u*u for u in endpoints(m))
    for a in bounds(7):
        assert Q('.81174')<a<Q('.81175')
        f = 4-3/a
        assert Q('.304')<f<Q('.305')
        h = 1/(4*(1-a))-1
        assert Q('.327')<h<Q('.329') and 4*a/3-1<Q('.083')
        assert Q('1.75')<1+1/(4*h)==1+1/(3*f)-Q(1,3)<Q('1.78')
        assert Q('.60')<(h+Q(1,3))/(h+1-Q(1,4))
    for k,l in ((3,7),(3,8),(4,5),(3,9),(4,6),(5,5)):
        for a in bounds(k):
            for b in bounds(l):
                f = (a+b-1)/(a*b)
                if (k,l) in ((3,8),(4,5)):
                    assert Q('.47')<f<Q('.486')
                elif (k,l)!=(3,7):
                    assert f>Q('.569')
    for k,a,b in ((3,3,4),(4,3,3),(3,3,5),(3,4,4),(4,3,4),(5,3,3)):
        for i in (0,1):
            c,x,y = (endpoints(l)[i] for l in (k,a,b))
            # Compare with the true tangents via monotonicity.
            m = (x*x+2*c*x*y+y*y)/(1-c*c)
            f = (m-1)/(m-y*y)
            if (k,a,b) in ((3,3,4),(4,3,3)):
                assert Q('.485')<f<Q('.486') and m-1<Q('.708')
            elif i==0:
                assert f>Q('.66')
    print('exact propagation and dihedral estimates checked',flush=True)


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the research watchdog with assertions')
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(root))
    from research.global_formulation.compact_distances import types,code,correlations,Row
    from research.global_formulation import conic
    from collections import defaultdict
    def digest(path):
        return sha256(path.read_bytes()).hexdigest()
    loc = root/'research/global_formulation'
    inputs = [Path(__file__),*(loc/f for f in ('compact_distances.py','compact_label_moments.py',
              'data.py','conic.py','compact_terminal_model.py'))]
    refs = root/'results/compact_distance_20261223'
    models = [refs/f'n{n}'/('terminal'+role) for n in (9,10) for role in ('lp','sdp')]
    inputs.extend(p/f for p in models for f in ('result.json','reference.json','model.json'))
    before = {str(p.relative_to(root)):digest(p) for p in inputs}
    print('bindings',before,flush=True)
    arithmetic()
    args = [3,*map(Q,('.7972','.9205','.8','.922','.65'))]
    for p in models:
        receipt = json.loads((p/'result.json').read_text())
        n = receipt['dimension']
        assert receipt['source_matrix_sha256']==digest(p/'model.json')
        v = {k:Q(t) for k,t in json.loads((p/'reference.json').read_text()).items()}
        model = conic.read_model(p/'model.json')
        assert conic.check_point(model,v)['candidate_sha256']==receipt['attaining_point_for_upper']
        assert Q(receipt['upper_bound'])==Q(9,10)
        V = {k:Row({k:Q(1)}) for k in v}
        D = ('D',n)
        row = comparison(V,D,0,2,*args)
        value = conic.value(row,v)
        assert value==comparison(v,D,0,2,*args)<-Q(3,100)
        print('scalar separation',n,p.name,str(value),float(value),flush=True)
        force = conic.value(propagation(V,n),v)
        assert force==propagation(v,n)<-Q('.009')
        print('propagation separation',n,p.name,str(force),float(force),flush=True)
        # Local algebraic regression over the whole family of pairs.
        count = 0
        for D in types(n):
            d = code(D)
            L,H = correlations(D)
            for i,j in combinations(range(D[1]),2):
                for m in (2,3,4,7,10,10**6):
                    parameters = [m,Q(1,8),Q(1,9),Q(1,4),Q(1,3),Q(3,5)]
                    row = comparison(V,D,i,j,*parameters)
                    # Q<=0 inside, and Q<=1-k on both exterior strips.
                    for x,y in ((Q(1,8),Q(1,9)),(Q(1,4),Q(1,3)),(Q(1),Q(1,9)),(Q(1,8),Q(1)),(Q(1),Q(1))):
                        data = defaultdict(Q,{'N_'+d:Q(1),f'T_{d}_{i}':x,f'T_{d}_{j}':y,
                            f'time_product_{d}_{i}_{i}':x*x,f'time_product_{d}_{j}_{j}':y*y,
                            f'time_product_{d}_{i}_{j}':x*y,
                            f'transverse_{d}_{i}_{j}':max(Q(0),x*y-L[i][j]) if max(x,y)<1 else Q(0)})
                        assert comparison(data,D,i,j,*parameters)==sum(a*data[k] for k,a in row.items())>=0
                        count += 1
        print('local scalar checks',n,p.name,count,flush=True)
    assert before=={str(p.relative_to(root)):digest(p) for p in inputs}


if __name__=='__main__':
    main()
