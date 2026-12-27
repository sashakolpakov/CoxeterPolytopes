"""Replay a single pinned calculation or rebuild the D25 cusp comparisons.

The extracted inputs are read-only.  The manifest pins the arithmetic
programs as well as the tables.  A matching transcript records a replay.
The 'cone' stage implements the argument in the LP paper directly and
reads only the two input lists and rational certificates for that step.
"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


PIN = 'f31a812bcd018653a29594583a611d203bbf4b5dcf9bef6fa3a77d555c06df83'
# The higher ranks that share an upstream check have no role in descent.
STAGES = (
    'fantree', 'fanremote', 'fanmiddle', 'faninside', 'fanearly',
    'fanpair', 'fancycle', 'fanlast', 'fanshale', 'fanreed', 'fancrag',
    'cone',
)


def verify_manifest(work):
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    base = work / 'partIII'
    manifest = (base / 'SHA256SUMS').read_bytes()
    assert sha256(manifest).hexdigest() == PIN
    entries = {}
    for row in manifest.decode().splitlines():
        digest, path = row.split('  ', 1)
        source = base / path
        assert not Path(path).is_absolute() and '..' not in Path(path).parts
        assert source.resolve() == source and path not in entries
        assert sha256(source.read_bytes()).hexdigest() == digest, path
        entries[path] = digest
    return entries


def replay(work, stage, manifest):
    """Replay one serial entry from the manifest, checking its full stdout."""
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run under the serial watchdog with assertions')
    assert stage.isidentifier()
    script, log = stage + '.py', stage + '.log'
    assert script in manifest and log in manifest
    with TemporaryDirectory() as name:
        target = Path(name)
        for key, digest in manifest.items():
            contents = (work / 'partIII' / key).read_bytes()
            assert sha256(contents).hexdigest() == digest
            dest = target / key
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(contents)
        expected = (target / log).read_text(encoding='utf-8-sig').splitlines()
        child = subprocess.run([sys.executable, '-E', '-B', '-S', '-X', 'utf8', script],
                               cwd=target, stdout=subprocess.PIPE, check=True)
        output = child.stdout.decode().splitlines()
        assert expected and output == expected, stage
        print('pinned replay', stage, manifest[script], manifest[log], len(output),
              'matching lines', output[-1])


def _solve(matrix, rhs):
    """Solve a square system by elimination with exact back substitution."""
    a = [[*map(Q, row), Q(b)] for row, b in zip(matrix, rhs, strict=True)]
    n = len(a)
    for i in range(n):
        j = next(k for k in range(i, n) if a[k][i])
        a[i], a[j] = a[j], a[i]
        for row in a[i+1:]:
            if row[i]:
                coef = row[i] / a[i][i]
                for k in range(i, n+1):
                    row[k] -= coef * a[i][k]
    result = [Q(0)] * n
    for i in reversed(range(n)):
        result[i] = (a[i][-1] - _dot(a[i][:n], result)) / a[i][i]
    assert all(_dot(row, result) == b for row, b in zip(matrix, rhs, strict=True))
    return result


def _dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def _form(u, v):
    return _dot(u[1:], v[1:]) - u[0]*v[0]


def _add(u, scalar, v):
    return tuple(x + scalar*y for x, y in zip(u, v, strict=True))


def _upper_root(x):
    scale = 10**24
    return Q(1 + isqrt(x.numerator * scale**2 // x.denominator), scale)


def _cusps():
    """Pairs (time, spatial coefficients) in the signed prefix convention."""
    for t, terms in (
        (10, {4: 1, 20: 2}), (Q(9, 2), {7: 1, 25: Q(1, 2)}),
        (12, {15: 2, 24: Q(1, 2), 25: Q(1, 2)}), (14, {9: 1, 13: 1, 17: 2}),
        (18, {3: 2, 16: 3, 24: Q(1, 2), 25: Q(1, 2)}),
        (18, {2: 3, 14: 1, 16: 1, 20: 2}), (12, {12: 1, 21: 2}),
        (8, {1: 2, 11: 1, 19: 1}),
    ):
        yield (Q(t), *(sum(c * (int(j <= i) - int(i == 24 and j == 25))
                           for i, c in terms.items()) for j in range(1, 26)))


def _blocks(roots, cusp):
    """Detect singular components by solving (G + 11^t)y = 1."""
    assert _form(cusp, cusp) == 0 and cusp[0] > 0
    gaps = {i: -_form(cusp, roots[i]) for i in range(1, 31)}
    assert min(gaps.values()) == 0 and min(h for h in gaps.values() if h) == 1
    unassigned = {i for i, h in gaps.items() if h == 0}
    affine, spherical = [], []
    while unassigned:
        block = {min(unassigned)}
        while more := {i for i in unassigned - block
                       if any(_form(roots[i], roots[j]) for j in block)}:
            block.update(more)
        unassigned -= block
        ids = sorted(block)
        gram = [[_form(roots[i], roots[j])/2 for j in ids] for i in ids]
        y = _solve([[g+1 for g in row] for row in gram], [1]*len(ids))
        assert min(y) > 0 and sum(y) <= 1
        # Positive diagonal scaling makes each row diagonally dominant.
        if sum(y) == 1:
            marks = [a/min(y) for a in y]
            assert all(_dot(marks, [roots[i][j] for i in ids]) == cusp[j]
                       for j in range(26))
            affine.append(block)
        else:
            spherical.append((ids, gram))
    (ids, gram), = spherical
    assert sum(len(g)-1 for g in affine) + len(ids) == 24
    inv = {i: dict(zip(ids, _solve(gram, [int(i == j) for j in ids]), strict=True))
           for i in ids}
    return affine, inv, {k: v for k, v in gaps.items() if v}


def _completion(roots, cusp, index):
    affine, inv, outside = _blocks(roots, cusp)
    assert all(inv[i][i] > Q(3, 2) and min(inv[i].values()) > 0 for i in inv)
    # Enumerate equality in the residual Gram test at two half contacts.
    pairs = []
    for i, j in combinations(inv, 2):
        cost = inv[i][i] + 2*inv[i][j] + inv[j][j]
        assert cost >= 4
        if cost == 4:
            pairs.append((i, j))
    support, = pairs + [(i,) for i in inv if inv[i][i] == 4]
    c = {i: sum(inv[i][j] for j in support)/2 for i in inv}
    projected = cusp
    for i, v in c.items():
        projected = _add(projected, -v, roots[i])
    assert projected == roots[index]

    def offsets(coefficients):
        return {(h, -sum(w*_form(roots[j], roots[i])/2 for j, w in coefficients.items()))
                for i, h in outside.items()}

    half = (1, Q(1, 2))
    assert half in offsets(c)
    alternatives = [i for i in inv if inv[i][i] == 2]
    if index == 32:
        assert not alternatives
        alt = None
    else:
        tip, = alternatives
        alt = {i: inv[i][tip]/2 for i in inv}
        positions = offsets(alt)
        assert half in positions or {(2, Q(3, 4)), (1, Q(1, 4))} <= positions
        if index == 38:
            assert {half, (1, Q(1, 4))} <= positions
    return affine, inv, c, alt


def _section_row(cusp, step, roots, blocks, omitted, j):
    affine, inv, c, alt = blocks
    assert len(omitted) == len(set(omitted)) == len(affine)
    assert all(len(set(omitted) & block) == 1 for block in affine)
    assert j in inv and (alt is None or c[j] == 2*alt[j])
    retained = set(inv).union(*affine) - set(omitted)
    assert len(retained) == 24
    # Use a representative of time zero, then shift along the cusp.
    equations = [roots[i][1:] for i in sorted(retained)] + [cusp[1:]]
    origin = (0, *_solve(equations, [0]*24 + [-2]))
    origin = _add(origin, _form(origin, origin)/4, cusp)
    assert _form(origin, origin) == 0 and _form(origin, cusp) == -2
    assert all(_form(origin, roots[i]) == 0 for i in retained)
    assert all(_form(origin, roots[i]) < 0 for i in omitted)
    length = (Q(12, 5) if step == 38 else Q(2)) / c[j]
    point = _add(origin, length**2*inv[j][j]/2, cusp)
    for k, v in inv[j].items():
        point = _add(point, -length*v, roots[k])
    assert _form(point, point) == 0 and _form(point, cusp) == -2
    assert all(_form(point, roots[i]) == 0 for i in retained - {j})
    assert _form(point, roots[j]) == -2*length
    y = _add(point, 2, cusp)
    return y[1:], y[0] - 2*_upper_root(Q(2))


def _vertex_row(roots, drop, add):
    assert len(drop) == len(set(drop)) == len(add) == len(set(add)) > 0
    assert set(drop) <= set(range(1, 26)) and min(add) > 25
    active = (set(range(1, 26)) - set(drop)) | set(add)
    equations = [roots[i] for i in sorted(active)]
    point = _solve([r[1:] for r in equations], [r[0] for r in equations])
    residual = 1 - _dot(point, point)
    assert residual > 0
    assert all(_dot(point, r[1:]) < r[0] for k, r in roots.items() if k not in active)
    return point, 1 - _upper_root(residual)


def _cone(work):
    from research.global_formulation.section_connected import _fork_walls
    from research.global_formulation.section_weyl import check

    folder = work / 'partIII'
    assert (folder / 'opposite25.tsv').read_text().splitlines()[1:] == [
        'D\tc3\t3+11+1.' + str(j) + '+18+1.15' for j in (24, 25)]
    roots = {i: (time, *v) for i, (time, v) in _fork_walls().items()}
    certificates = json.loads((folder / 'cone25.json').read_bytes())
    assert len(certificates) == 10
    for k, rows in enumerate(certificates[:-1]):
        step = min(31 + k, 38)
        known = {i: r for i, r in roots.items() if i < step}
        if k < 8:
            cusp = list(_cusps())[k]
            blocks = _completion(roots, cusp, step)
            description = 'long'
        else:
            known[38] = _add(roots[38], 1, cusp)
            assert _form(known[38], known[38]) == 2
            assert all(_form(known[38], known[j]) <= 0 for j in range(1, 38))
            description = 'double'
        vector, bound = (Q(0),)*25, Q(0)
        for multiplier, tag in rows:
            assert type(multiplier) is int and multiplier > 0
            if tag[0] == 'pos':
                assert k < 8
                v, b = _section_row(cusp, step, known, blocks, *tag[1:])
            else:
                v, b = _vertex_row(known, *tag)
            vector = _add(vector, multiplier, v)
            bound += multiplier*b
        assert bound > 0 and bound**2 > _dot(vector, vector)
        print('local comparison', step, description, len(rows),
              'floor at 1e-10', (10**10 * bound**2) // _dot(vector, vector))
    print('local equality', check(work)['summary'])


def main(work, stage):
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER') or sys.version_info[:2] != (3, 12):
        raise RuntimeError('Use Python 3.12 with assertions through the serial watchdog')
    manifest = verify_manifest(work)
    print('arithmetic input', PIN, len(manifest), 'entries')
    assert stage in STAGES
    if stage == 'cone':
        _cone(work)
    else:
        replay(work, stage, manifest)
