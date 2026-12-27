"""Rebuild the short proof with no stored multiplier input for any system."""
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation import conic, section_centers as centers
from research.global_formulation.section_projection import projection
from section_local_squares import check_work

PARENT = ROOT/'results/section_lp_20261221'
DATA = ROOT/'results/section_charts_20261221'
SUPPORT = 'ad19e1dee21f3516b08e38e1cfb3600e3051976fdda45a5c85317f48e5537173'


def digest(p):
    h = sha256()
    with p.open('rb') as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def original():
    path = PARENT/'support.jsonl.gz'
    assert digest(path) == SUPPORT
    with gzip.open(path, 'rt') as f:
        for line in f:
            k,n,label,ids,B,_,b,G = json.loads(line)
            yield k,n,label,ids,Q(B),list(map(Q,b)),[list(map(Q,r)) for r in G]


def independent_cost(B,b,G,p,ideal):
    """Expand the original energy or the cap variance, without translations."""
    assert min(p)>=0 and len(p)==len(b)==len(G)
    if ideal:
        assert sum(p)==1 and B==0
        cap = sum(x*(G[i][i]-2*b[i]) for i,x in enumerate(p))
        variance = sum(x*y*(G[i][i]+G[j][j]-2*G[i][j])
                       for i,x in enumerate(p) for j,y in enumerate(p) if i<j)
        return cap-variance
    return B+sum(x*(sum(y*t for y,t in zip(p,r,strict=True))-2*v)
                 for x,v,r in zip(p,b,G,strict=True))


def build(work,out):
    check_work(work)
    assert out.is_relative_to(ROOT/'results')
    sources = [Path(__file__),ROOT/'research/global_formulation/section_centers.py',
               ROOT/'research/global_formulation/section_projection.py',PARENT/'sources.json',
               PARENT/'support.json',PARENT/'support.jsonl.gz',PARENT/'replay.json',
               PARENT/'optima.json']
    hashes = {str(p.relative_to(ROOT)):digest(p) for p in sources}
    binding = json.loads((PARENT/'sources.json').read_bytes())
    for name in ('scripts/section_local_squares.py','research/global_formulation/section_ideal.py',
                 'results/section_charts_20261221/ideal.json','research/global_formulation/conic.py'):
        assert digest(ROOT/name)==binding[name]
    replay = json.loads((PARENT/'replay.json').read_bytes())
    assert digest(PARENT/'optima.json')==replay['optima_sha256']
    assert replay['status']=='ALL_TERMINAL_SECTION_LPS_VERIFIED'
    scores = {(r['dimension'],r['sector']):Q(r['value'])
              for r in json.loads((PARENT/'optima.json').read_bytes())}
    assert len(scores)==16 and max(scores.values())==0
    old = iter(json.loads((DATA/'ideal.json').read_bytes())['rows'])
    fresh = centers.full_boxes(work)
    sizes, stats, tight, orig_tight, counts = Counter(),Counter(),[],[],Counter()
    archive = out/'geometry.jsonl.gz'
    out.mkdir()
    with archive.open('xb') as stream, gzip.GzipFile(fileobj=stream,mode='wb',filename='',mtime=0) as f:
        for k,n,label,ids,B,b,G in original():
            ideal = k=='ideal'
            old_bound,p = projection(B,b,G,ideal)
            assert old_bound==independent_cost(B,b,G,p,ideal)<=0
            assert all(old_bound<=scores[d,k] for d in ([n] if n else range(22,26)))
            if old_bound==0:
                orig_tight.append(label)
            if ideal:
                lab,dim,cap,distance = next(fresh)
                prev = next(old)
                assert label==lab==prev['label'] and n==dim==prev['n']
                stats['eligible_positions']+=len(cap)
                try:
                    ids = centers.discover(cap,distance)
                except Exception:
                    print('failure',label, flush=True)
                    raise
                B,b,G = centers.cap_matrix(ids,cap,distance)
                stats['selected_positions']+=len(ids)
                stats['previous_selected']+=prev['rows']
                if len(ids)<prev['rows']:
                    stats['shorter']+=1
                if len(ids)>prev['rows']:
                    stats['longer']+=1
                if label.startswith('ideal/corner/'):
                    stats['corner']+=1
            value,w = projection(B,b,G,ideal)
            assert value==independent_cost(B,b,G,w,ideal)<=0
            if value==0:
                tight.append(label)
            counts[k,n]+=1
            sizes[len(b)-int(ideal)]+=1
            f.write(conic.canonical([k,n,label,ids,B,b,G])+b'\n')
            if sum(counts.values())%1000==0:
                print(sum(counts.values()),label,flush=True)
    assert next(fresh,None) is None and next(old,None) is None
    assert sum(counts.values())==5706 and stats['corner']==2768
    assert all(digest(ROOT/name)==h for name,h in hashes.items())
    report=dict(status='EXACT_PROJECTIONS_VERIFIED', frozen_sources=hashes,
        all_previous_supports_meet_original_sector_ceilings=True,
        original_support_equalities=orig_tight, geometry_sha256=digest(archive),
        fresh_ideal_sites=True,counts={f'{k}/{n}':v for (k,n),v in sorted(counts.items())},
        orders=dict(sizes),stats=dict(stats), new_equalities=tight,
        geometric_routing_remains_conditional=True, lp_modified=False)
    conic.write_json(out/'reconstruction.json',report)
    print(report['status'],sizes,stats,len(tight),tight[:10],flush=True)


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared scientific watchdog with assertions')
    build(*(Path(p).resolve() for p in sys.argv[1:]))
