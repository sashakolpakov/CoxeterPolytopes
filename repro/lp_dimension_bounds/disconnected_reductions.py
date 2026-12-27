"""Finite disconnected diagrams, from the initial prices to the 313 systems.

Each entry in ARITHMETIC is a stand-alone replay of a pinned arithmetic
check. The additional routing stage reads the exact table rows. It checks
the budgets handed to the terminal systems and the monotone transitions
on retained rows. A routing run alone cannot verify eliminated rows.
"""
import ast
from hashlib import sha256
import os
import sys

from .connected_reductions import PIN, replay, verify_manifest


ARITHMETIC = tuple("""
forestbase forestextra firstaudit forestfeed forestjoint crosscheck
startaudit firstlow refine22 refine23 togetherlow twinslow forcelow pairlow
tinylow weavelow collar16 arc16 turn17 arcverify truss trusscheck
cuff cuffcheck knot knotcheck hinge pivot anchor anchorcheck pivotcheck
span brace spancheck basil sprig sprigcheck gold goldcheck lilac iris
grove grovecheck elm elmcheck ash
start24 reduce24 together24 special24 nine24 pair24 axis24 joint24 link24
side24 rays24 mix24 finite24 rim24
start25 reduce25 together25 special25 nine25 ordinary25 pair25 joint25
last16 tri25 rank25 rays25 small25 finite25 rim25
branch25 late25 branch24 mid24review tail24review refineshort
refinecheck23 refinecheck22 lowcheck swapcheck spincheck trussreview cuffreview
hingereview pivotreview anchorreview spanreview basilreview sprigreview
goldreview grovereview elmreview ashreview
""".split())
STAGES = ('routing', *ARITHMETIC)
M = 10**9
FIRST = 'first refine together twins force pair tiny weave collar arc turn truss cuff knot hinge pivot '
LAST = 'span brace sprig gold lilac iris'
ROUTES = {
    22: (FIRST + LAST + ' grove elm',
         (5757, 2410, 1882, 1597, 1078, 970, 590, 426, 403, 381, 354,
          305, 295, 282, 226, 224, 171, 161, 112, 107, 98, 79, 56, 2)),
    23: (FIRST + 'anchor ' + LAST,
         (2797, 1126, 815, 490, 277, 235, 165, 108, 94, 87, 84,
          60, 52, 43, 39, 37, 35, 29, 26, 15, 11, 7, 4)),
    24: ('start reduce together special nine pair axis joint link side rays mix rim',
         (2896, 871, 730, 723, 503, 387, 154, 62, 33, 18, 8, 4, 2)),
    25: ('start reduce together special nine ordinary pair joint last16 tri rank rays small rim',
         (829, 220, 159, 156, 125, 99, 82, 52, 43, 32, 24, 12, 4, 2)),
}


def _table(text, n, expected):
    header, *lines = text.splitlines()
    assert header and len(lines) == expected
    rows = {}
    for line in lines:
        branch, forest, raw = line.split()
        key = branch, forest
        assert key not in rows
        parts = forest.split('+')
        costs = tuple(map(int, raw.split(',')))
        assert 1 < len(parts) == len(costs)
        assert sum(int(block[1:]) for block in parts) == n
        assert min(costs) >= 0 and sum(costs) < M
        rows[key] = costs
    return rows


def _routing(work, manifest):
    def source(key):
        raw = (work / 'partIII' / key).read_bytes()
        assert sha256(raw).hexdigest() == manifest[key]
        return raw.decode('utf-8-sig')

    assert len(set(ARITHMETIC)) == len(ARITHMETIC)
    for stage in ARITHMETIC:
        assert stage + '.py' in manifest and stage + '.log' in manifest

    # The initial tally is a cross-reference to the pinned input check.
    # Replaying forestfeed independently recomputes the four counts.
    initial = {}
    for line in source('forestfeed.log').splitlines():
        if line.startswith('rank ') and 'initial' in line:
            _, rank, stats = line.split(' ', 2)
            assert int(rank) not in initial
            initial[int(rank)] = dict(ast.literal_eval(stats))['initial']
    assert initial == {22: 169454, 23: 101338, 24: 48899, 25: 23202}

    for n, (route, counts) in ROUTES.items():
        prev = None
        for step, size in zip(route.split(), counts, strict=True):
            stem = step if step == 'last16' else f'{step}{n}'
            cur = _table(source(stem + '.tsv'), n, size)
            if prev is not None:
                for (branch, forest), prices in cur.items():
                    prior = 'all' if step == 'rim' else branch
                    old = prev[prior, forest]
                    assert all(a <= b for a, b in zip(old, prices, strict=True))
            prev = cur
        print('dimension', n, 'initial', initial[n], 'retained', *counts)
        if n == 23:
            support = {
                ('all', 'A10+D8+D4+A1'): (0, 442627420),
                ('all', 'D12+D9+A1+A1'): (1, 401351136),
                ('all', 'D9+D9+B5'): (0, 399663295),
                ('ordinary', 'd9+X8+B6'): (0, 373408973),
            }
            assert set(prev) == set(support)
            for key, (i, budget) in support.items():
                prices = prev[key]
                assert M - sum(prices) + prices[i] == budget
            a, b, _ = prev['all', 'D9+D9+B5']
            assert a == b
        else:
            branch = 'all' if n == 22 else 'short'
            assert set(prev) == {(branch, f'{t}{n-1}+a1') for t in 'BD'}
    print('routing only, before the 54 + 173 + 46 + 40 terminal systems')


def main(work, stage):
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER') or sys.version_info[:2] != (3, 12):
        raise RuntimeError('Use Python 3.12 with assertions through the serial watchdog')
    manifest = verify_manifest(work)
    print('arithmetic input', PIN, len(manifest), 'entries')
    assert stage in STAGES
    if stage == 'routing':
        _routing(work, manifest)
    else:
        replay(work, stage, manifest)
