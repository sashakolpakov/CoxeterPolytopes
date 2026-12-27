"""Generate and check supporting squares on pinned rational chart inequalities."""
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation import conic, section_squares as sq
from replay_extremal_inputs import verify_sources, digest, REVISION
from check_extremal_projection import check_replay

REFERENCE=ROOT/'results/extremal_projection_20261221.json'


def check_work(work):
    verify_sources(work)
    report=json.loads(REFERENCE.read_text())
    assert report['revision']==REVISION and report['status']=='CONDITIONAL_ARITHMETIC_CHECKS_PASSED'
    bound=report['source_bindings']
    for name,h in bound.items():
        assert digest(ROOT/name)==h
    receipts=[ROOT/f'results/extremal_{t}_20261221.json' for t in ('base1','base2','base3','extra','closure')]
    assert all(str(path.relative_to(ROOT)) in bound for path in receipts)
    assert check_replay(work/'second',receipts)==report['replay']


def generate(work,folder,sector):
    from importlib import import_module
    generator=import_module('research.global_formulation.section_'+sector)
    sources=[REFERENCE, Path(__file__),Path(generator.__file__),Path(sq.__file__),
             ROOT/'scripts/check_extremal_projection.py',ROOT/'scripts/replay_extremal_inputs.py']
    def bindings():
        return {str(p.relative_to(ROOT)):digest(p) for p in sources}
    src=bindings()
    names=set()
    counts=Counter()
    minima={}
    widths=Counter()
    rows=[]
    folder.mkdir(exist_ok=True)
    dest=folder/(sector+'.jsonl.gz')
    with gzip.open(dest,'xt',compresslevel=4) as out:
        for case in generator.charts(work):
            key=case['name']
            n=case['n']
            assert key not in names and n in (0,22,23,24,25)
            assert case['kind']==('ideal' if sector=='ideal' else 'finite')
            names.add(key)
            proof=sq.make_square(case)
            slack=2*proof['a']-proof['q']-proof['B']
            assert slack>=0
            counts[n]+=1
            minima[n]=min(minima.get(n,slack),slack)
            widths['tested']+=len(case['b'])
            widths['used']+=len(proof['weights'])
            widths['equal']+=int(slack==0)
            chart=conic.canonical(case)
            out.write(chart.decode()+'\n')
            rows.append(dict(label=key,n=n,kind=case['kind'],chart_sha256=conic.digest_bytes(chart),**proof))
            if len(rows)%250==0:
                print(sector,len(rows),key,flush=True)
    assert bindings()==src
    conic.write_json(folder/(sector+'.json'),dict(status='CHART_SQUARES_BUILT',sector=sector,
          source_bindings=src,archive_sha256=digest(dest),counts=dict(counts),widths=dict(widths),
          minima=minima,rows=rows))
    print(sector,'successful',dict(counts),dict(widths),{n:float(m) for n,m in minima.items()},flush=True)


if __name__=='__main__':
    if not os.getenv('COXETER_CHECK_OWNER') or not __debug__ or sys.version_info[:2]!=(3,12):
        raise RuntimeError('Run serially with assertions, CPython 3.12 and the shared watchdog')
    work,folder=map(lambda p:Path(p).resolve(),sys.argv[1:3])
    assert folder.is_relative_to(ROOT/'results')
    check_work(work)
    for sector in sys.argv[3:]:
        assert sector in ('finite','connected','ideal')
        generate(work,folder,sector)
