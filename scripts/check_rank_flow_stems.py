"""Square certificates along the full ordinary stems, including D forks."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import os
import sys
from check_extremal_vertex_transfer import root
from check_rank_flow_pairs import S,TEX


def certificate(kind,r,stride,start):
    last = r-1 if kind=='B' else r-2
    pairs = [(k,k+1) for k in range(start,last,stride)]
    if kind=='D' and (last-start)%stride==0:
        pairs.extend([(last,r-1),(last,r)])
    def square(i,j):
        a,b = sorted((i,j))
        if a==b:
            return Q(1)
        if b<=last:
            return Q(a,b)
        if a<=last:
            return Q(a,r)
        return Q((r-2)**2,r**2)

    def floor(i,j):
        k = root(square(i,j))
        return (1+k)*(1+k-root(2-2*k,True))/(4*root(square(i,j),True))

    def matrix(s,t):
        return sum(root(square(i,j),True) for i in s for j in t)/4
    q = [floor(*s) for s in pairs]
    G = [[matrix(s,t) for t in pairs] for s in pairs]
    w = [Q(0)]*len(pairs)
    for step in range(26):
        for i,row in enumerate(G):
            y = q[i]-sum(v*b for j,(v,b) in enumerate(zip(w,row,strict=True)) if j!=i)
            w[i] = Q(max(0, S*y//row[i]),S)
    support = [(s,int(a*S)) for s,a in zip(pairs,w,strict=True) if a]
    form = sum(a*(2*t-sum(b*k for b,k in zip(w,row,strict=True)))
               for a,t,row in zip(w,q,G,strict=True))
    return dict(ordinary_pairs_and_multiplier=support,energy_floor=int(form*S))


def main(tail, dest):
    assert json.loads(tail.read_bytes())['manuscript_sha256']==TEX
    records = []
    for kind in ('B','D'):
        for r in range(21,26):
            for stride in (1,2,3):
                rows = [certificate(kind,r,stride,i) for i in range(1,stride+1)]
                keys = [tuple(s) for row in rows for s,v in row['ordinary_pairs_and_multiplier']]
                assert len(keys)==len(set(keys))
                low = min(row['energy_floor'] for row in rows)
                records.append(dict(series=kind,rank=r,number=stride,all_above_one=low>S,rows=rows))
                print(kind,r,stride,low,flush=True)
    sources = [Path(__file__),Path('scripts/check_rank_flow_pairs.py'),
               Path('scripts/check_rank_flow_tail.py'),Path('scripts/check_extremal_vertex_transfer.py'),tail]
    with dest.open('x') as f:
        json.dump(dict(status='ORDINARY_STEM_ARITHMETIC_CHECKED',scale=S,records=records,
                  uses_manuscript_local_polygon_lemma=True,original_model_changed=False,
                  inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in sources}),f,indent=2)
        f.write('\n')


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared research watchdog with assertions')
    main(*map(Path,sys.argv[1:]))
