"""Match the Weyl formula to all data of the dimension-25 equality."""
from fractions import Fraction as Q
from hashlib import sha256
import gzip
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.global_formulation import section_weyl
from section_local_squares import check_work


def main(work, out):
    check_work(work)
    assert out.is_relative_to(ROOT/'results')
    record = section_weyl.check(work)
    name = 'D25.cone'
    parent = ROOT/'results/section_lp_20261221'
    archive = parent/'support.jsonl.gz'
    assert sha256(archive.read_bytes()).hexdigest() == 'ad19e1dee21f3516b08e38e1cfb3600e3051976fdda45a5c85317f48e5537173'
    with gzip.open(archive,'rt') as stream:
        data, = [r for r in map(json.loads,stream) if r[2]==name]
    k,n,_,I,B,w,b,G = data
    assert k=='connected' and n==25 and I==list(range(n)) and Q(B)==1
    assert record['G']==[list(map(Q,r)) for r in G]
    assert record['b']==list(map(Q,b)) and record['weights']==list(map(Q,w))
    paths = [Path(__file__),ROOT/section_weyl.__file__,ROOT/'research/global_formulation/section_connected.py',
             ROOT/'research/global_formulation/section_weyl.md', archive]
    sources = {str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in paths}
    assert sources['research/global_formulation/section_connected.py']==json.loads(
        (parent/'sources.json').read_bytes())['research/global_formulation/section_connected.py']
    report = dict(status='WEYL_FORMULA_VERIFIED', summary=record['summary'], original_comparison_match=True,
                  wall_forcing_assumed=True, sources=sources,
                  cone25_sha256=sha256((work/'partIII/cone25.json').read_bytes()).hexdigest())
    with out.open('x') as f:
        json.dump(report,f,indent=2)
        f.write('\n')
    print(report['status'],record['summary'])


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial scientific watchdog with assertions')
    main(*(Path(p).resolve() for p in sys.argv[1:]))
