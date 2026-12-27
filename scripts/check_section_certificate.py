"""Check the reduced upper certificate with Python's standard library."""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import gzip
import hashlib
import json
import os
import sys


def check_gram(G):
    """Rational Schur complements, including singular supports."""
    assert all(len(row) == len(G) for row in G)
    assert G == [list(row) for row in zip(*G)]
    while G:
        d, *c = G[0]
        assert d >= 0
        if d == 0:
            assert not any(c)
            G = [row[1:] for row in G[1:]]
        else:
            G = [[x - u*v/d for x, v in zip(row[1:], c)]
                 for u, row in zip(c, G[1:])]


def check(path):
    counts, support, equal, best, names = Counter(), Counter(), [], {}, set()
    with gzip.open(path, 'rt') as stream:
        for line in stream:
            k, n, label, indices, budget, weights, floors, matrix = json.loads(line)
            assert k in ('connected', 'disconnected', 'ideal')
            assert n in (22, 23, 24, 25) or (k == 'ideal' and n == 0)
            assert (k, label) not in names
            names.add((k, label))
            B, w, b = Q(budget), list(map(Q, weights)), list(map(Q, floors))
            G = [list(map(Q, row)) for row in matrix]
            assert len(w) == len(G) == len(b) == len(indices) == len(set(indices)) > 0
            assert min(indices) >= 0 and min(w) > 0
            if k == 'ideal':
                assert B == 0 and sum(w) == 1
            check_gram(G)
            a = sum(t*x for t, x in zip(w, b))
            q = sum(t*u*g for t, row in zip(w, G) for u, g in zip(w, row))
            h = B - 2*a + q
            assert h <= 0, (label, h)
            counts[k, n] += 1
            support[len(w)] += 1
            if h == 0:
                equal.append([k, n, label])
            for dim in ([n] if n else range(22, 26)):
                for sector in (k, 'all'):
                    key = f'{dim}/{sector}'
                    best[key] = max(h, best.get(key, h))
    for k, sizes in [('connected', [75, 56, 59, 69]),
                     ('disconnected', [54, 173, 46, 40]),
                     ('ideal', [3821, 819, 316, 80])]:
        assert [counts[k, n] for n in range(22, 26)] == sizes
    assert counts['ideal', 0] == 98 and len(names) == 5706
    return dict(status='REDUCED_UPPER_CERTIFICATE_CHECKED', charts=len(names),
                masses=sum(v * (4 if n == 0 else 1) for (k, n), v in counts.items()),
                support_histogram={str(k):v for k,v in sorted(support.items())},
                equal=equal, bounds={k:str(v) for k,v in sorted(best.items())},
                certificate_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                conditional_on_geometric_inputs=True)


if __name__ == '__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared scientific watchdog with assertions')
    print(json.dumps(check(Path(sys.argv[1])), indent=2))
