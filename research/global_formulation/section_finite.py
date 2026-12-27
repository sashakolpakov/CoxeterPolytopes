"""Rational comparison rows for the last ten disconnected Part III cases.

Call charts(work) after checking the pinned source hashes.  No worker entry
point or stored multiplier check is used.  See section_finite.md for scope.
"""
from fractions import Fraction as Q
from functools import lru_cache
from importlib import import_module
from math import lcm
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch


def _sources(work):
    """Isolate the short unqualified module names used by the source files."""
    second = Path(work).resolve() / 'second'
    groups = {
        'forest': ('kernel',),
        'late': ('basis', 'dual', 'moves', 'forest_end', 'oak'),
        'connected': ('domain', 'frame', 'sections', 'special'),
        'tail': ('base', 'tangent', 'spin'),
    }
    paths = {name: second / group / (name + '.py')
             for group, names in groups.items() for name in names}
    old_path = sys.path[:]
    old_modules = {k: sys.modules.pop(k) for k in paths if k in sys.modules}
    try:
        sys.path[:0] = [str(second / group) for group in groups]
        with patch.object(sys, 'dont_write_bytecode', True):
            modules = {name: import_module(name) for name in paths}
        for name, module in modules.items():
            assert Path(module.__file__).resolve() == paths[name]
        return SimpleNamespace(**modules)
    finally:
        sys.path[:] = old_path
        for name in paths:
            sys.modules.pop(name, None)
        sys.modules.update(old_modules)


@lru_cache(maxsize=131072)
def _fraction(a, b):
    return Q(a, b)


def _chart(n, label, rows, metric, budget=Q(1)):
    """Build A C A^T using integer sparse rows and a shared denominator."""
    # Zero rows occur in the averaged D fork. Discard only tautologies.
    rows = [(a, Q(b)) for a, b in rows if any(a.values()) or b > 0]
    size = len(metric)
    assert rows and budget > 0 and all(len(row) == size for row in metric)
    assert all(0 <= j < size for a, _ in rows for j in a)
    d = lcm(*(x.denominator for a, _ in rows for x in a.values()))
    h = lcm(*(x.denominator for row in metric for x in row))
    D = d*d*h
    C = [[x.numerator * (h // x.denominator) for x in row] for row in metric]
    A = [[(j, x.numerator * (d // x.denominator)) for j, x in a.items() if x]
         for a, _ in rows]
    AC = [[sum(z*C[k][j] for k, z in a) for j in range(size)] for a in A]
    G = [[None]*len(A) for _ in A]
    for i, a in enumerate(A):
        for j in range(i+1):
            col = AC[j]
            G[i][j] = G[j][i] = _fraction(sum(z*col[k] for k, z in a), D)
    return dict(n=n, name=f'{n}:{label}', kind='finite', G=G,
                b=[b for _, b in rows], budget=Q(budget))


def _prefix(r):
    # X_i = sqrt(2) times the first i-coordinate sum. Last slot is v.
    C = [[2*min(i, j) for j in range(1, r+1)] + [0] for i in range(1, r+1)]
    return C + [[0]*r + [1]]


def _oak(src):
    C = _prefix(21)
    parents = list(src.basis.records('elm22'))
    assert [(z, key) for z, key, _, _ in parents] == [
        ('all', t+'21+a1') for t in 'BD']
    for _, key, _, _ in parents:
        frame = src.oak.Frame(key[0], 22, lambda *args: None)
        labels = set()
        for label, forms in src.oak.Chart(frame).alternatives():
            assert label not in labels
            labels.add(label)
            rows = []
            for form in forms:
                # Maximise the form coefficientwise in the original X,v
                # coordinates, which are all nonnegative on this chamber.
                a = {j-1: src.oak.iv(x).high() for j, x in form.items() if j}
                b = -src.oak.iv(form.get(0, 0)).high()
                rows.append((a, b))
            yield _chart(22, f'{key}:oak:{label}', rows, C)
        assert len(labels) == 27


def _blocks(basis, diagrams):
    matrices = [basis.shape(t)[1] for t in diagrams]
    size = sum(map(len, matrices))
    C = []
    for block in matrices:
        off = len(C)
        C.extend([[0]*off + list(row) + [0]*(size-off-len(block)) for row in block])
    return C


def _capture23(src, record, data):
    """Keep the tree topology and the complete joint loop, ignoring weights."""
    z, key, F, P = record
    M = src.basis.M
    index = 0 if 'A10' in F else 1
    snapshots = []
    labels = []

    def capture(diagrams, rows, unused_weights, goal=M):
        snapshots.append((diagrams, rows, goal))
        return len(snapshots)-1

    def log(kind, *fields):
        if kind == 'node':
            return
        assert fields[-1] == len(labels) == len(snapshots)-1
        diagrams, _, goal = snapshots[-1]
        if kind == 'weight':
            assert fields[0] == (key, index) and diagrams == [F[index]]
            assert goal == M-sum(P)+P[index]
            labels.append('tree:' + (fields[1] or 'root'))
        else:
            assert kind == 'joint' and goal == M
            assert diagrams == [F[index], *F[:index], *F[index+1:]]
            labels.append('joint:' + str(len(labels)))

    with patch.object(src.dual, 'validate', capture), \
            patch.object(src.forest_end, 'validate', capture):
        covered = src.forest_end.core(z, key, F, P, data, log)
        assert covered
    expected = {'A10+D8+D4+A1': 0, 'D12+D9+A1+A1': 129, 'D9+D9+B5': 27}
    assert sum(label.startswith('joint:') for label in labels) == expected[key]
    assert any(label.startswith('tree:') for label in labels)
    assert len(set(labels)) == len(labels)
    for label, (diagrams, rows, goal) in zip(labels, snapshots, strict=True):
        yield _chart(23, f'{key}:{label}', rows, _blocks(src.basis, diagrams), Q(goal, M))


def _top(src):
    data = src.basis.load('top23')
    parents = list(src.basis.records('iris23'))
    assert len(parents) == 4
    for record in parents:
        z, key, F, P = record
        if z == 'ordinary':
            assert key == 'd9+X8+B6' and data.pop(key) == []
            # Fourth unit direction of D9 in the ordinary exceptional branch.
            M = src.basis.M
            b = Q(src.basis.price(Q(47, 50)), M)
            yield _chart(23, key+':fourth', [({0: 1}, b)], [[1]], 1-Q(sum(P[1:]), M))
        else:
            assert z == 'all'
            yield from _capture23(src, record, data)
    assert not data


def _short(src, n):
    r = n-1
    parents = list(src.basis.records(f'rim{n}'))
    assert [(z, key) for z, key, _, _ in parents] == [
        ('short', f'{t}{r}+a1') for t in 'BD']
    C = _prefix(r)
    labels = set()
    for label, forms in src.tangent.linear(r):
        assert label not in labels
        labels.add(label)
        rows = [({j: a for j, a in enumerate(f[1:]) if a}, -f[0]) for f in forms]
        # The comparison covers both types. For D, use zero for the final
        # spatial coordinate after averaging the two signed end rays.
        for _, key, _, _ in parents:
            yield _chart(n, f'{key}:short:{label}', rows, C)
    assert len(labels) == (23 if n == 24 else 19)


def _spin(src):
    s = src.spin
    s.verify()  # Reconstruct R[32] and check the auxiliary frame.
    tags = src.basis.load('spinend25')
    assert len(tags) == 2
    for unit, items in enumerate(tags):
        terms = [s.term(tag, unit) for _, tag in items]
        vectors = [z for z, _ in terms]
        heights = [s.lor(s.p, z) for z in vectors]
        G = [[2*s.lor(z, w) + a*b for w, b in zip(vectors, heights)]
             for z, a in zip(vectors, heights)]
        b = [-a-t for a, (_, t) in zip(heights, terms)]
        yield dict(n=25, name=f'25:D24+a1:spin:{unit}', kind='finite',
                   G=G, b=b, budget=Q(1))


def charts(work):
    """Yield rational Gram systems one at a time from the verified checkout."""
    src = _sources(work)
    yield from _oak(src)
    yield from _top(src)
    yield from _short(src, 24)
    yield from _short(src, 25)
    yield from _spin(src)
