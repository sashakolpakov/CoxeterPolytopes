"""Audit linear projection on the saved comparison supports, ignoring weights."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import gzip
import os
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research.global_formulation.section_projection import projection

src = ROOT / 'results/section_lp_20261221/support.jsonl.gz'
assert __debug__ and os.getenv('COXETER_CHECK_OWNER')
assert sha256(src.read_bytes()).hexdigest() == 'ad19e1dee21f3516b08e38e1cfb3600e3051976fdda45a5c85317f48e5537173'
checks, sizes, cases = Counter(), Counter(), {}
with gzip.open(src, 'rt') as f:
    for line in f:
        k, n, name, _, B, _, b, G = json.loads(line)
        ans = projection(Q(B),list(map(Q,b)),[list(map(Q,r)) for r in G],k=='ideal')
        status = 'no_solution' if ans is None else ('positive' if ans[0]>0 else 'tight' if ans[0]==0 else 'strict')
        if status != 'strict':
            cases.setdefault(status, []).append(name)
        checks[k, status] += 1
        sizes[len(b) - (k=='ideal')] += 1
print('tests', checks, sizes)
for status, names in cases.items():
    print(status,len(names),names[:15])
