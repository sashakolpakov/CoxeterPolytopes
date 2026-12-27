"""Check the D25 tangent comparison using one Weyl vector and an integer matrix.

The caller verifies the pinned checkout. Only the final active sets are read
from cone25.json. No archived weights or floating-point solves are used.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

from .section_connected import _fork_walls


def _dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def _lor(u, v):
    return _dot(u, v)-2*u[0]*v[0]


def _coefficients(active, adjacent):
    """Recognize the induced D25 and solve its Cartan equations by inspection."""
    assert len(active) == 25
    graph = {i: adjacent[i] & active for i in active}
    center, = (i for i in active if len(graph[i]) == 3)
    tips = {i for i in graph[center] if len(graph[i]) == 1}
    assert len(tips) == 2
    stem = [center]
    seen = tips | {center}
    while more := graph[stem[-1]] - seen:
        j, = more
        stem.append(j)
        seen.add(j)
    assert seen == active and len(stem) == 23
    assert sum(map(len, graph.values())) == 2*24
    c = {i: r*(49-r)//2 for r, i in enumerate(reversed(stem), 1)}
    c.update(dict.fromkeys(tips, 150))
    assert all(2*c[i]-sum(c[j] for j in graph[i]) == 1 for i in active)
    assert sum(c.values()) == 70**2
    return c


def _positive_solution(M):
    """Exact elimination followed by substitution in the original integer rows."""
    n = len(M)
    A = [[*map(Q, row), Q(1)] for row in M]
    for j in range(n):
        k = next(k for k in range(j, n) if A[k][j])
        A[j], A[k] = A[k], A[j]
        A[j] = [x/A[j][j] for x in A[j]]
        for i in range(j+1, n):
            if t := A[i][j]:
                A[i] = [x-t*y for x, y in zip(A[i], A[j], strict=True)]
    a = [Q(0)]*n
    for j in reversed(range(n)):
        a[j] = A[j][-1]-_dot(A[j][j+1:n], a[j+1:])
    assert min(a) > 0 and all(_dot(row, a) == 1 for row in M)
    return a


def check(work: Path) -> dict:
    """Return the original time-one chart and its uniquely determined weights."""
    if not __debug__:
        raise RuntimeError('The Weyl check requires assertions')
    tags = json.loads((work/'partIII'/'cone25.json').read_bytes())[9]
    old = set(range(1, 26))
    R = {i: (t, *v) for i, (t, v) in _fork_walls().items()}
    assert set(R) == set(range(1, 39)) and len(tags) == 25
    H = (Q(70), *map(Q, range(24, -1, -1)))
    rho = [x/70 for x in H[1:]]
    assert _lor(H, H) == 0 and _dot(rho, rho) == 1
    assert all(_lor(H, r) == -1 for r in R.values())
    adjacent = {i: {j for j in R if _lor(R[i], R[j]) == -1} for i in R}
    _coefficients(old, adjacent)

    M = [[] for _ in range(25)]
    vertices = []
    for drop, add in tags:
        assert len(drop) == len(set(drop)) == len(add) == len(set(add)) > 0
        assert set(drop) <= old and set(add) <= R.keys()-old
        active = (old-set(drop)) | set(add)
        c = _coefficients(active, adjacent)
        v = tuple((h+sum(t*R[i][j] for i, t in c.items()))/70
                  for j, h in enumerate(H))
        assert v[0] > 1 and _lor(v, v) == -1 and _lor(H, v) == -70
        vertices.append(v)
        for k, root in R.items():
            # -2 <R_k, v> is zero exactly on the active diagram.
            cost = 0 if k in active else 1+sum(c[i] for i in adjacent[k] & active)
            assert -70*_lor(root, v) == cost
            if k in old:
                assert cost % 35 == 0
                M[k-1].append(cost//35)

    a = _positive_solution(M)
    assert [_dot(a, column) for column in zip(*(v[1:] for v in vertices), strict=True)] == [
        35*x for x in rho]
    W = [[x/v[0] for x in v[1:]] for v in vertices]
    b = [1-1/v[0] for v in vertices]
    weights = [t*v[0]/35 for t, v in zip(a, vertices, strict=True)]
    G = [[_dot(u, w) for w in W] for u in W]
    assert all(0 < b[i] == _dot(rho, w) < 1 and (1-b[i])**2 == 1-G[i][i]
               for i, w in enumerate(W))
    assert [_dot(weights, column) for column in zip(*W, strict=True)] == rho
    assert [_dot(row, weights) for row in G] == b
    assert _dot(weights, b) == 1
    summary = dict(known_walls=len(R), active_diagrams=len(vertices),
                   nonzero_entries=sum(bool(x) for row in M for x in row),
                   largest_entry=max(map(max, M)), positive_weights=len(weights),
                   linear_term=1, squared_norm=1, margin=0)
    return dict(G=G, b=b, weights=weights, summary=summary)
