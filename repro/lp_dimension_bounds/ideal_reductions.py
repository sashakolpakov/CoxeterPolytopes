"""Link multisets and one-at-a-time replays of the ideal arithmetic.

The routing stage derives the multisets from the two product inequalities
and compares them with the arithmetic inputs.  It does not verify the local
exclusions.  Each other stage replays one pinned worker.  The LP comparison
systems themselves come from second/ideal, not the weights used in partIII.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm
import os
import sys

from .connected_reductions import PIN, replay, verify_manifest


# The left column follows the order of the paragraphs in the proof.
ARITHMETIC = {
    'links': ('cuspcover', 'idealseed'),
    'supports': ('sphereaudit', 'central', 'cuspcentre'),
    'pairs': ('pairaudit', 'cuspmixed'),
    'one E8': ('cuspeight',),
    'fork': ('connected', 'forkaudit'),
    'other products': ('cuspcorner',),
}
STAGES = ('routing', *(s for group in ARITHMETIC.values() for s in group))

# Columns in the link table. The first three entries in each row implement
# successive exclusions, in the order used for dimensions 24 and 25.
PARTITION = {
    22: (0, 0, 0, 31, 301, 971, 24, 47, 2, 48),
    23: (0, 0, 0, 67, 222, 719, 14, 9, 2, 23),
    24: (116, 194, 307, 1, 11, 100, 5, 0, 2, 11),
    25: (204, 144, 150, 1, 3, 33, 3, 0, 2, 8),
}


def _factors():
    """(rank, label, variance, truncated cover mass) from the link table."""
    for r in range(1, 25):
        yield r, f'A{r}', Q(r*(r+2), 6*(r+1)), Q((r+2)//2, r+1)
        if r >= 2:
            yield r, f'C{r}', Q(r, 4), Q(int(r == 2), 2)
        if r >= 3:
            cover = {3: Q(9, 16), 4: Q(2, 3)}.get(r, Q(r, 4*(r-1)))
            yield r, f'B{r}', Q(r*r, 8*(r-1)), cover
        if r >= 4:
            yield r, f'D{r}', Q(r+2, 8), Q(3, 4) if r == 4 else Q(1, 2)
    yield 2, 'G2', Q(1, 3), Q(1, 2)
    yield 4, 'F4', Q(1, 2), Q(1, 2)
    yield 6, 'E6', Q(8, 9), Q(0)
    yield 7, 'E7', Q(3, 4), Q(0)
    yield 8, 'E8', Q(1, 2), Q(1, 2)


def _links(n):
    """Choose the multiplicity of each type, from high to low rank."""
    types = sorted(_factors(), reverse=True)
    scale = lcm(1000, *(x.denominator for _, _, v, p in types for x in (v, p)))
    costs = [(r, t, int(v*scale), int(p*scale)) for r, t, v, p in types]
    # Minimum variance at a remaining rank using only the remaining types.
    # An infeasible rank and a cost >= 4 are equally useless for our test.
    minimum = [[0]+[4*scale]*(n-1)]
    for r, _, v, _ in reversed(costs):
        row = minimum[-1].copy()
        for j in range(r, n):
            row[j] = min(row[j], row[j-r] + v)
        minimum.append(row)
    minimum.reverse()

    def visit(i, rank, v, p, stack):
        lower = v + minimum[i][rank]
        if 1000*(lower - 3*scale) >= 657*max(0, scale-p):
            return
        if rank == 0:
            yield tuple(sorted(stack)), Q(v, scale), Q(p, scale)
            return
        r, t, a, b = costs[i]
        for k in range(rank//r + 1):
            yield from visit(i+1, rank-k*r, v+k*a, p+k*b, stack+(t,)*k)

    yield from visit(0, n-1, 0, 0, ())


def _column(n, factors, v):
    if n >= 24:
        if factors.count('E8') >= 2 and v >= 2:
            return 0
        if ('E7' in factors and v >= Q(5, 2) and
                ('A1' not in factors or factors.count('E7') >= 2 or v >= Q('2.621'))):
            return 1
        if 'E8' in factors and v >= Q('2.815'):
            return 2
    if factors.count('E8') >= 2:
        assert v >= Q(7, 4) or factors == ('E8',)*3
        return 3
    if 'E7' in factors:
        return 4
    if 'E8' in factors:
        assert v >= Q(9, 4) and (v >= Q('2.256') or 'A1' in factors)
        return 5
    if 'E6' in factors:
        assert v >= Q(26, 9)
        return 6
    if 'F4' in factors and n < 24:
        assert v >= Q(11, 4)
        return 7
    if len(factors) == 1:
        assert factors[0] in (f'B{n-1}', f'D{n-1}')
        return 8
    assert v >= Q('2.84') and (n < 24 or v > 3)
    return 9


def _routing(work, manifest):
    def saved(key, values=False):
        raw = (work / 'partIII' / key).read_bytes()
        assert sha256(raw).hexdigest() == manifest[key]
        rows = {}
        for line in raw.decode('utf-8-sig').splitlines()[1:]:
            factors, *suffix = line.split()
            row = tuple(sorted(factors.split('+')))
            assert row not in rows
            rows[row] = tuple(map(Q, suffix)) if values else ()
        return rows

    assert len(STAGES) == len(set(STAGES))
    for stage in STAGES[1:]:
        assert stage + '.py' in manifest and stage + '.log' in manifest
    for n, expected in PARTITION.items():
        seen, main, grid, short = set(), {}, {}, {}
        counts = Counter()
        for factors, v, p in _links(n):
            assert sum(int(t[1:]) for t in factors) == n-1
            assert factors not in seen
            seen.add(factors)
            c = _column(n, factors, v)
            counts[c] += 1
            if n >= 24:
                if c >= 3:
                    main[factors] = (v,)
            elif c != 8:
                main[factors] = (v, p)
                if c >= 6:
                    grid[factors] = ()
                if c == 9:
                    short[factors] = ()
        assert tuple(counts[i] for i in range(10)) == expected
        if n < 24:
            assert main == saved(f'product{n}.tsv', True)
            assert grid == saved(f'grid{n}.tsv')
            assert short == saved(f'short{n}.tsv')
        else:
            assert main == saved(f'open{n}.tsv', True)
        print('dimension', n, 'links', len(seen), 'partition', *expected)
    print('link multisets and table routing only')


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
