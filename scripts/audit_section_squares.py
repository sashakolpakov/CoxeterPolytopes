"""Independent rational evaluation of each supporting square and extracted cap."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import gzip
import json
import sys
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation import conic,solver_gate
digest=solver_gate.file_digest


def compare_ideal(work):
    for tag in ('fork','supports','four','moves','single_end','corner'):
        with (work/'second'/'ideal'/(tag+'.jsonl')).open() as f:
            for i,line in enumerate(f,1):
                item=json.loads(line)
                if tag=='fork' and 'terms' in item:
                    weights=[r[0] for r in item['terms']]
                    gap=item['margin']
                elif item.get('proof'):
                    weights=[r[2] for r in sorted(item['proof']['w'])]
                    gap=item['proof']['margin']
                else:
                    continue
                yield f'ideal/{tag}/{i}',[Q(v,sum(weights)) for v in weights],Q(gap)


def expansion(G,b,w):
    # Expand one diagonal and one cross term for each unordered pair.
    a=sum(v*Q(b[i]) for i,v in w)
    q=sum(v*v*Q(G[i][i]) for i,v in w)+2*sum(
        u*v*Q(G[i][j]) for i,u in w for j,v in w if i<j)
    return a,q


def audit(work,directory,sector):
    path=directory/(sector+'.json')
    raw=directory/(sector+'.jsonl.gz')
    rec=json.loads(path.read_text())
    assert rec['sector']==sector and rec['archive_sha256']==digest(raw)
    for name,h in rec['source_bindings'].items():
        assert digest(ROOT/name)==h
    counts=Counter()
    widths=Counter()
    comparisons=Counter()
    old=compare_ideal(work) if sector=='ideal' else None
    with gzip.open(raw,'rb') as f:
        for line,out in zip(f,rec['rows'],strict=True):
            assert sha256(line.rstrip(b'\n')).hexdigest()==out['chart_sha256']
            case=json.loads(line)
            kind=case['kind']
            n=case['n']
            label=case['name']
            assert (n,label,kind)==(out['n'],out['label'],out['kind'])
            G=case['G']
            b=case['b']
            assert len(b)==out['rows']==len(G) and all(len(r)==len(b) for r in G)
            weights=[(i,Q(v)) for i,v in out['weights']]
            assert weights and len(set(i for i,v in weights))==len(weights)
            assert all(v>0 and 0<=i<len(b) for i,v in weights)
            if kind=='ideal':
                assert sum(v for i,v in weights)==1
            a,q=expansion(G,b,weights)
            B=Q(case['budget'])
            assert (a,q,B)==tuple(Q(out[s]) for s in ('a','q','B'))
            assert 2*a-q>=B and q>=0
            if old is not None:
                key,w,gap=next(old)
                assert label==key and len(w)==len(b)
                l,t=expansion(G,b,list(enumerate(w)))
                assert 2*l-t==gap,(key,2*l-t,gap)
                comparisons['source_margins_recovered']+=1
                comparisons['different_weights']+=dict(weights)!={i:v for i,v in enumerate(w)}
            counts[str(n)]+=1
            widths['tested']+=len(b)
            widths['used']+=len(weights)
            widths['equal']+=int(2*a-q==B)
    if old is not None:
        assert next(old,None) is None and comparisons['source_margins_recovered']==5134
    assert dict(counts)==rec['counts'] and dict(widths)==rec['widths']
    print(sector,dict(counts),dict(widths),dict(comparisons),flush=True)
    return dict(counts=dict(counts),widths=dict(widths),ideal_cross_check=dict(comparisons),
        charts_sha256=digest(raw),squares_sha256=digest(path))


if __name__=='__main__':
    if not os.getenv('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the shared watchdog with assertions')
    work=Path(sys.argv[1]).resolve()
    dest=Path(sys.argv[2]).resolve()
    assert dest.is_relative_to(ROOT/'results')
    results={s:audit(work,Path(p).resolve(),s) for s,p in zip(
          ('connected','finite','ideal'),sys.argv[3:],strict=True)}
    conic.write_json(dest,dict(status='ORIGINAL_CHART_SQUARES_VERIFIED',
        results=results,checker_sha256=digest(Path(__file__)),geometry_reviewed=False))
