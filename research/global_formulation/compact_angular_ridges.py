"""Count nonright ridges in every face of dimension at least five."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb

from .compact_angular_links import HALF, curv, deletion, join

DESCRIPTION = "research/global_formulation/compact_angular_ridges.md"


def base(n, r, mark=None):
    """Sum B(F) - dim(F) with weight 1 or the multiplicity of mark."""
    s = r+2
    unit = join("face_units", r) if mark is None else join("face_single", r, mark)
    row = Counter({unit: r-n})
    for D in curv.schema(n):
        k = D[1]
        if not 2 <= k <= s:
            continue
        count = comb(k, 2)
        key = join("face_single", s, D)
        if mark is None:
            row[key] += count
        else:
            row[key] += deletion(D)[0][k-2, mark]
            if k+mark[1] <= s:
                row[join("face_twice", s, *sorted((D, mark)))] += count
    return {key: v for key, v in row.items() if v}


def rows(n):
    assert n in (8, 9, 10)
    for r in range(n-4):
        total = base(n, r)
        yield "ge", join("ridges", r), total
        for mark in curv.schema(n):
            cap = r//mark[1]
            if not cap:
                continue
            part = base(n, r, mark)
            other = Counter({key: cap*v for key, v in total.items()})
            other.subtract(part)
            yield "ge", join("ridges_mark", r, mark), part
            yield "ge", join("ridges_rest", r, mark), {k: v for k, v in other.items() if v}


def control(fixture):
    """Recompute each incidence from the Gram matrix before grouping by mark."""
    F, _, _, _, gram, vertices, *_ = fixture.example()
    n = 8
    walls = set(range(len(gram)))
    faces = {frozenset(J) for I in vertices for r in range(n+1)
             for J in combinations(I, r)}
    assert len(faces) == 1411
    graph = {i: {} for i in walls}
    for i, j in combinations(sorted(walls), 2):
        if frozenset((i, j)) not in faces:
            continue
        x = -gram[i][j]
        if x == 0:
            continue
        if x == 1:
            m = 3
        elif x*x == 2:
            m = 4
        else:
            assert x == F(HALF, HALF)
            m = 5
        graph[i][j] = graph[j][i] = m

    point, measured = Counter(), Counter()
    minima, tested, acute = {}, 0, 0
    for R in faces:
        r = len(R)
        marks = Counter(curv.split(graph, R))
        point[join("face_units", r)] += 1
        for T, count in marks.items():
            point[join("face_single", r, T)] += count
        for T, U in combinations_with_replacement(sorted(marks), 2):
            point[join("face_twice", r, T, U)] += marks[T]*(marks[U]-(T == U))
        d = n-r
        if d < 5:
            continue
        L = sorted(R)
        C = fixture.inverse([[gram[i][j] for j in L] for i in L], F) if L else []
        B = 0
        for i, j in combinations(sorted(walls-R), 2):
            if R | {i, j} not in faces:
                continue
            projected = gram[i][j] - sum((gram[i][a]*C[u][v]*gram[b][j]
                for u, a in enumerate(L) for v, b in enumerate(L)), F(0))
            assert projected.sign() <= 0
            B += projected.sign() < 0
            tested += 1
        acute += B
        minima[d] = min(minima.get(d, B), B)
        assert B >= d
        measured[join("ridges", r)] += B-d
        for T in curv.schema(n):
            if T[1] <= r:
                measured[join("ridges_mark", r, T)] += marks[T]*(B-d)
                measured[join("ridges_rest", r, T)] += (r//T[1]-marks[T])*(B-d)
    active = 0
    for kind, label, row in rows(n):
        value = sum(q*point[key] for key, q in row.items())
        assert kind == "ge" and value == measured.pop(label) and value >= 0, label
        active += bool(value)
    assert not measured and acute and active
    return dict(faces=len(faces), incidences=tested, nonright=acute, minimum_by_dimension=minima,
                rows=sum(1 for _ in rows(n)), positive_rows=active)
