"""Exact incidence and Gale controls for the label-eight projection at a D9 vertex."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import os

import check_arithmetic_dn_opposed_fork_models_20261019 as quadratic

F = quadratic.field(2)
S = F(0, 1)
ROOT = Path(__file__).resolve().parents[1]


def gram():
    # Scales sqrt(2) on N5 and 1/cos(pi/8) on W1,W3.
    names = tuple("N"+str(i) for i in range(1, 10))+("W1", "W3", "W4", "W5")
    B = [[F(i == j) for j in range(13)] for i in range(13)]
    B[4][4] = F(2)
    B[9][9] = B[10][10] = 4-2*S
    def bond(i, j, w):
        assert B[i-1][j-1] == 0
        B[i-1][j-1] = B[j-1][i-1] = -w

    for j in range(1, 8):
        bond(j, j+1, S/2 if j in (4, 5) else F(1)/2)
    bond(7, 9, F(1)/2)
    bond(10, 1, F(1))
    bond(11, 3, F(1))
    bond(12, 1, F(1)/2)
    bond(12, 4, S/2)
    bond(12, 5, S/2)
    bond(13, 5, 1+S)
    bond(13, 10, S)
    bond(13, 11, S)
    return names, B


def eliminate(B, j):
    t = B[j][j]
    assert t != 0
    return [[B[a][b]-B[a][j]*B[j][b]/t for b in range(len(B)) if b != j]
            for a in range(len(B)) if a != j]


def kernel(B, d):
    # d old walls and W1 have inertia (d,1) by pivot signs.
    A, pivots = B, []
    for k in range(d+1):
        pivots.append(A[0][0].sign())
        A = eliminate(A, 0)
    assert pivots == [1]*d+[-1] and all(x == 0 for r in A for x in r)
    Q = quadratic.inverse([r[:d+1] for r in B[:d+1]], F)
    K = [[-sum(row[k]*B[k][j] for k in range(d+1))
          for j in range(d+1, d+4)] for row in Q]
    K += [[F(i == j) for j in range(3)] for i in range(3)]
    assert all(sum(r[i]*K[i][j] for i in range(d+4)) == 0 for r in B for j in range(3))
    return K


def det(x, y, z):
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-z[(i+1)%3]*y[(i+2)%3]) for i in range(3))


def incidence(names, B, d):
    n = d+4
    K = kernel(B, d)
    universe = frozenset(range(n))
    @lru_cache(None)
    def definite(key):
        if not key:
            return ()
        i = key[-1]
        old = key[:-1]
        C = definite(old)
        if C is None:
            return None
        z = [-sum((C[j][k]*B[v][i] for k, v in enumerate(old)), F()) for j in range(len(old))]
        pivot = B[i][i]+sum((B[i][v]*z[j] for j, v in enumerate(old)), F())
        if pivot.sign() <= 0:
            return None
        D = [list(r)+[F()] for r in C]+[[F()]*len(key)]
        z.append(F(1))
        return tuple(tuple(y+z[j]*z[k]/pivot for k, y in enumerate(r)) for j, r in enumerate(D))

    def code(ids):
        return " ".join(names[i] for i in sorted(ids))

    timelike, other, flat = [], [], []
    complements = []
    for t in combinations(range(n), d):
        rest = sorted(universe.difference(t))
        s = [(-1)**k * det(*(K[j] for j in rest if i != j)).sign() for k, i in enumerate(rest)]
        strict = all(x == 1 for x in s) or all(x == -1 for x in s)
        pd = definite(t) is not None
        assert not pd or strict, (code(t), s)
        if pd:
            timelike.append(t)
            complements.append(rest)
        elif strict:
            other.append(t)
        elif (1 in s) != (-1 in s):
            flat.append(t)
    edges = Counter(e for v in timelike for e in combinations(v, d-1))
    assert all(1 <= k <= 2 for k in edges.values())
    seen = Counter(b for v in timelike for b in v)
    boundary = [set(e) for e, count in edges.items() if count == 1]
    faces = {k: {s for v in timelike for s in combinations(v, k)} for k in range(d+1)}
    closed = [s for k in range(1, d) for s in faces[k]
              if not any(set(s) <= edge for edge in boundary)]
    mins = [s for s in closed if not any(set(u) < set(s) for u in closed)]
    return dict(dimension=d, order=names, vertices=len(timelike), other_strict=len(other),
                weak_non_strict=len(flat), one_ended=len(boundary),
                complete_edges=sum(v == 2 for v in edges.values()),
                vertex_counts={names[i]: seen[i] for i in range(n)},
                known_faces=[len(faces[k]) for k in range(d+1)],
                minimal_closed=sorted(map(code, mins)),
                kernel=[[[str(x.a), str(x.b)] for x in row] for row in K],
                vertex_complements=complements,
                exposed=sorted(map(code, boundary)))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared watchdog")
    names, B = gram()
    test = ROOT/"results/compact_id8q_20261225.json"
    source = json.loads(test.read_bytes())
    assert source["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    for literal in ("1[1=8,]/3", "3[3=8,]/4", "4[1=3,4=4,5=4,]/8", "5[5=d,]/16@0.414214"):
        assert literal in source["stdout"]
    big = incidence(names, B, 9)
    for j in range(8, 4, -1):
        B = eliminate(B, j)
    assert B[4][4] == 1
    small = incidence(names[:5]+names[9:], B, 5)
    assert big["kernel"][:5]+big["kernel"][9:] == small["kernel"]
    # The transverse D4 is retained at precisely these certified vertices.
    project = lambda c: [i-4 if i > 8 else i for i in c]
    assert sorted(project(c) for c in big["vertex_complements"] if not set(c) & {5,6,7,8}) == \
           sorted(small["vertex_complements"])
    sources = {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
               for path in [Path(__file__).resolve(), Path(quadratic.__file__), test]}
    print(json.dumps(dict(ambient=big, face=small, sources=sources,
                          conditional_on_displayed_gram=True, accepted_bounds_changed=False)))


if __name__ == "__main__":
    main()
