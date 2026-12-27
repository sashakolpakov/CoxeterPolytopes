"""Check the Gram extension on local data and one trial vector.

This tests marked-face heights on local moments. No optimized bound is used.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys
import os

root = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))


def hashes():
    paths = [Path(__file__)]+[root/'research/global_formulation'/k for k in
             ('compact_angle_support.py','compact_wall_scales.py','compact_marked_wall.md','compact_angle_gap.py','compact_distances.py','compact_transverse.py','conic.py','data.py')]
    return {str(p.relative_to(root)):sha256(p.read_bytes()).hexdigest() for p in paths}


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Enable assertions and use the watchdog')
    from research.global_formulation import compact_transverse as module,conic,compact_angle_gap as gap,compact_wall_scales as scale
    from research.global_formulation import compact_angle_support as planes
    first = hashes()
    print('bindings',first,flush=True)
    for n in (9,10):
        print('scale and angle tests',n,scale.local_pairs(n),flush=True)
        for role in (1,2):
            p = module.Model(n)
            P,obj = module.faces.build(n,role)
            for t in P['variables']:
                p.var(t)
            p.eq,p.B,p.labels = P['equations'],P['blocks'],P['metadata']['equality_labels']
            for D in module.types(n):
                k = module.code(D)
                module.products(p,D,p.V['N_'+k],p.V['E_'+k],role==2)
            for D in module.types(n):
                gap.rows(p,D)
            firstrow = len(p.B)
            for D in module.types(n):
                scale.rows(p,D,role==2)
            count = sum(planes.rows(p,D) for D in module.types(n))
            m = sum(D[1]*(D[1]-1)//2 for D in module.types(n))
            print('angular projections',n,count,m,flush=True)
            assert count>m//2
            W = p.export(10+role)
            trial = scale.point(W,n,Q(9,10))
            failures = [b['name'] for b in p.B[firstrow:]
                        if len(b['entries'])==1 and conic.value(b['entries'][0][0],trial)<0]
            print('excluded trial',n,role,len(failures),failures[:5],flush=True)
            assert failures and any(k.startswith(f'scale_upper_D{n}') for k in failures)
            print('excluded angular',list(k for k in failures if k.startswith('angle_support')),flush=True)
            trial = scale.modified(W,n,Q(9,10))
            fails = [(b['name'],float(v)) for b in p.B if len(b['entries'])==1
                     and (v:=conic.value(b['entries'][0][0],trial))<0]
            print('violations',len(fails),fails[:15],flush=True)
            assert 1-conic.value(obj,trial)==Q(9,10)
            test = conic.check_point(W,trial)
            print('trial',n,role,test['equalities_checked'],len(test['blocks']),
                  test['candidate_sha256'],flush=True)
    assert hashes()==first


if __name__=='__main__':
    main()
