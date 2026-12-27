"""Exact square certificates on ordinary pairs at the Part III maximum."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import os
import sys

from check_extremal_vertex_transfer import root, cosine_squared
from check_rank_flow_tail import TEX

S = 10**6


def certificate(series, pairs):
    def square(i,j):
        if series=='A':
            return cosine_squared(23,i,j)
        return Q(min(i,j),max(i,j))

    def floor(i):
        k = root(square(i,i+1))
        return (1+k)*(1+k-root(2-2*k,True))/(4*root(square(i,i+1),True))

    q = [floor(i) for i in pairs]
    mat = [[sum(root(square(i+x,j+y),True) for x in (0,1) for y in (0,1))/4
             for j in pairs] for i in pairs]
    assert min(q)>0 and mat==[list(c) for c in zip(*mat)]
    w = [Q(0)]*len(q)
    for sweep in range(25):
        for i,row in enumerate(mat):
            r = q[i]-sum(t*v for j,(t,v) in enumerate(zip(row,w,strict=True)) if i!=j)
            w[i] = Q(max(0,(S*r)//row[i]), S)
    if series=='A':
        assert pairs==[22-i for i in reversed(pairs)]
        w = [Q(((a+b)*S)//2,S) for a,b in zip(w,reversed(w),strict=True)]
    support = [(i,int(v*S)) for i,v in zip(pairs,w,strict=True) if v]
    value = sum(a*(2*t-sum(b*k for b,k in zip(w,row,strict=True)))
                for a,t,row in zip(w,q,mat,strict=True))
    return dict(series=series,indices_and_multipliers=support,energy_floor=int(value*S))


def main(tail, dest):
    inputs = json.loads(tail.read_bytes())
    assert inputs['manuscript_sha256']==TEX
    records = []
    for series in ('A','BD'):
        # For longer A chains keep left indices fixed here, with right
        # indices reflected in the current rank.
        def positions(side):
            return sorted(side+[22-i for i in side]) if series=='A' else side
        limit = 10 if series=='A' else 18
        for jump in range(1,6):
            rows = [certificate(series,positions(list(range(i,limit+1,jump)))) for i in range(1,jump+1)]
            if min(r['energy_floor'] for r in rows)>S:
                assert len(set(k for r in rows for k,v in r['indices_and_multipliers']))==sum(
                    len(r['indices_and_multipliers']) for r in rows)
                records.append(dict(number=jump,series=series,rows=rows))
            print(series,jump,[r['energy_floor'] for r in rows],flush=True)
    source = [Path(__file__),Path('scripts/check_rank_flow_tail.py'),
              Path('scripts/check_extremal_vertex_transfer.py'),tail]
    report = dict(status='PAIR_SQUARE_ARITHMETIC_CHECKED',scale=S,valid_rows=records,
                  uses_manuscript_local_polygon_lemma=True,original_model_changed=False,
                  inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in source})
    with dest.open('x') as f:
        json.dump(report, f, indent=2)
        f.write('\n')


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared research watchdog with assertions')
    main(*map(Path,sys.argv[1:]))
