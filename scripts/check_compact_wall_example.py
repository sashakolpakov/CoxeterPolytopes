#!/usr/bin/env python3
"""Exact positive lift test for the wall comparisons in the stored compact H8."""
import hashlib
import json
import os
from fractions import Fraction
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from check_arithmetic_dn_opposed_fork_models_20261019 import field, inverse, bilinear


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def example():
    src = ROOT / "data/known_examples/bugaenko_compact_h8.json"
    alg = ROOT / "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"
    assert digest(src) == "c17ac49e443918e61e541c9de35c7f29da9120e22bd9883678cc8091a2f4fc5c"
    assert digest(alg) == "185d20648368696429b675c1b6c023d30bb1be262ff83d3622e4f48801e1bae9"
    print("inputs", digest(src), digest(alg), digest(Path(__file__)), flush=True)
    Q = field(5)

    def vec(row):
        return [Q(Fraction(x["a"]) + Fraction(x["b"]) / 2, Fraction(x["b"]) / 2) for x in row]

    fixture = json.loads(src.read_bytes())
    matrix = [vec(row) for row in fixture["lattice_gram"]]
    walls = [vec(row) for row in fixture["simple_roots"]]
    gram = [vec(row) for row in fixture["wall_gram"]]
    interior = vec(fixture["geometry"]["interior_point"])
    vertices = list(map(tuple, fixture["geometry"]["vertices"]))
    assert len(vertices) == 41 and len(walls) == 11
    def dot(x, y):
        return bilinear(x, matrix, y)
    assert [[dot(x, y) for x in walls] for y in walls] == gram
    assert all(gram[i][i] == 2 for i in range(11))
    assert dot(interior, interior).sign() < 0 and all(dot(interior, w).sign() < 0 for w in walls)
    heights = [dot(interior, w) for w in walls]
    rays, norms = [], []
    for vertex in vertices:
        B = inverse([[gram[i][j] for j in vertex] for i in vertex], Q)
        coeff = [sum(c * heights[j] for c, j in zip(row, vertex, strict=True)) for row in B]
        p = [a - sum(c * walls[i][j] for c, i in zip(coeff, vertex, strict=True))
             for j, a in enumerate(interior)]
        assert p[0].sign() > 0 and dot(p, p).sign() < 0
        assert all(dot(p, w).sign() == (0 if i in vertex else -1) for i, w in enumerate(walls))
        rays.append(p)
        norms.append(-dot(p, p))
    assert len(rays) == len(set(vertices)) == 41
    # In the affine slice -<interior,Y>=1 the eight active facets at
    # each vertex are independent. The eight tangent rays are already
    # realized by listed neighbours. Separation then proves completeness.
    for vertex in vertices:
        v = set(vertex)
        assert len(v) == 8
        for j in vertex:
            assert sum(v-{j} <= set(u) for u in vertices) == 2
    assert all(dot(interior, p).sign() < 0 for p in rays)
    print("all 41 vertices have eight covered tangent rays", flush=True)
    actual = {}
    for key, z in enumerate([interior] + [[1000*a/p[0]+b/interior[0] for a, b in zip(p, interior, strict=True)]
                                         for p in rays]):
        weights = [dot(z, p) for p in rays]
        assert all(a.sign() < 0 for a in weights)
        scores = [w*w/h for w, h in zip(weights, norms, strict=True)]
        m = scores[0]
        for s in scores:
            if (s-m).sign() > 0:
                m = s
        for i, s in enumerate(scores):
            if s == m and i not in actual:
                E = 1 + dot(z, z)/s
                assert E.sign() > 0 and (E-1).sign() < 0
                actual[i] = (key, z, E, weights[i])
                print("farthest", i, vertices[i], "from", key, "energy in Q(sqrt5)", E.encoded(), flush=True)
    return Q, fixture, dot, walls, gram, vertices, rays, norms, actual


def radius(case):
    """Sharp calibration for this chamber, with no assumption on other chambers."""
    Q, data, dot, walls, gram, vertices, rays, norms, actual = case
    a, b = 32, 33
    assert len(set(vertices[a]) & set(vertices[b])) == 7
    assert norms[a] == norms[b]
    phi = Q(Fraction(1, 2), Fraction(1, 2))
    g = -dot(rays[a], rays[b])/norms[a]
    assert g == 16*phi + 9
    centre = [u+v for u, v in zip(rays[a], rays[b], strict=True)]
    M = (g+1)/2
    assert M == 8*phi+5 and Q(1)-Q(1)/M == 8*phi-12
    for i, p in enumerate(rays):
        v = dot(centre, p)
        diff = v*v + dot(centre, centre)*norms[i]*M
        assert diff.sign() == (0 if i in (0, a, b) else -1)
    print("H8 midpoint optimal, three boundary vertices 0, 32, 33, cosh squared", M.encoded(),
          "tanh squared", (8*phi-12).encoded(), flush=True)
    # Ray 0 gives equality on the boundary. It projects to the midpoint
    # of the edge, and misses one of the seven shared old walls.
    shared = set(vertices[a]) & set(vertices[b])
    assert shared == set(range(1, 8)) and shared-set(vertices[0]) == {4}
    for i in (a, b):
        w = dot(rays[0], rays[i])
        assert w*w == M*M*norms[0]*norms[i]
    products = [[-dot(p, z) for z in rays] for p in rays]
    # Each of the remaining 38 vertices admits a single convex combination
    # of the two endpoints whose distance functional dominates q at every
    # ray of the chamber. Squaring positive numbers stays in Q(sqrt(5)).
    saved = {}
    for i, p in enumerate(rays):
        if i in (0, a, b):
            continue
        lines = []
        lo, hi = 0, 1 << 20
        for s, t, u in zip(products[a], products[b], products[i], strict=True):
            assert min(s.sign(), t.sign(), u.sign()) > 0
            lines.append((s, t, u))

        def dominates(row, code):
            s, t, u = row
            v = t+(s-t)*Fraction(code, 1 << 20)
            return (v*v*norms[i]-u*u*norms[a]).sign() > 0

        for row in lines:
            if dominates(row, lo) and dominates(row, hi):
                continue
            if not dominates(row, lo) and not dominates(row, hi):
                break
            lower, upper = lo, hi
            inc = (row[0]-row[1]).sign() > 0
            while upper-lower > 1:
                mid = (lower+upper)//2
                if dominates(row, mid) == inc:
                    upper = mid
                else:
                    lower = mid
            if inc:
                lo = upper
            else:
                hi = lower
        else:
            code = (lo+hi)//2
            assert all(dominates(row, code) for row in lines)
            saved[i] = str(Fraction(code, 1 << 20))
    assert len(saved) == 38
    print("strictly dominated vertices", len(saved), json.dumps(saved, sort_keys=True), flush=True)
    # Approach the optimal centre from the strict interior. Verify the
    # identity of both maximizing rays directly at this centre too.
    # The earlier interior point supplied a tied maximum at these two
    # vertices. Use it to perturb symmetrically.
    assert actual[a][0] == actual[b][0] == 0
    z = [10**7*t+u for t, u in zip(centre, actual[a][1], strict=True)]
    assert all(dot(z, w).sign() < 0 for w in walls)
    scores = []
    for p, h in zip(rays, norms, strict=True):
        v = dot(z, p)
        scores.append(v*v/h)
    assert all((v-scores[a]).sign() == (0 if i in (a, b) else -1)
               for i, v in enumerate(scores))
    E = 1+dot(z, z)/scores[a]
    assert (E-(8*phi-12)).sign() > 0 and (E-Fraction(94428, 100000)).sign() < 0
    print("strict H8 centre energy", E.encoded(), flush=True)
    return (*case[:-1], {i: ("near midpoint", z, E, dot(z, rays[i])) for i in (a, b)})


def encode(case, index):
    Q, data, dot, walls, G, vertices, rays, norms, actual = case
    V = vertices[index]
    old = set(V)
    labels = data["coxeter_relations"]
    key, z, energy, weight = actual[index]
    unit = 1 << 36
    def floor_root(square):
        assert square.sign() >= 0 and (square-1).sign() <= 0
        lo, hi = 0, unit+1
        while hi - lo > 1:
            mid = (hi+lo)//2
            if (unit*unit*square-mid*mid).sign() >= 0:
                lo = mid
            else:
                hi = mid
        return lo
    output = [str(labels[i][j]) for k, i in enumerate(V) for j in V[:k]]
    assert all(dot(z, wall).sign() < 0 for wall in walls)
    output.extend(str(floor_root(dot(z, walls[i])*dot(z, walls[i])*norms[index] / (2*weight*weight))) for i in V)
    new = {}
    for k, i in enumerate(V):
        adjacent = [set(t) for t in vertices if old-{i} < set(t) and set(t)!=old]
        assert len(adjacent)==1
        opposite, = adjacent[0] - old
        new[opposite] = new.get(opposite, 0) | (1<<k)
    C = inverse([[G[i][j]/2 for j in V] for i in V], Q)
    output.append(str(len(new)))
    for wall, mask in new.items():
        axis = (mask & -mask).bit_length()-1
        y = -1
        marks = []
        for k, i in enumerate(V):
            m = labels[i][wall]
            if m == "ultraparallel":
                assert k == axis and mask == 1<<k
                a = -sum(c*G[j][wall] for c,j in zip(C[k],V,strict=True)) / (2*C[k][k])
                assert (a-1).sign() > 0
                y = floor_root(Q(1)/(a*a))
                marks.append(0)
            else:
                marks.append(m if k==axis or m>2 else 0)
        output.extend(map(str, (mask, y, *marks)))
    return " ".join(output)+"\n"


def exercise(case):
    from check_compact_wall_cover import hashes, compiled
    frozen = hashes()
    options = ["X8", "labels=10", "pair=3", "single=2", "level=3", "move=2",
               "parts=2", "trans=2", "rigid=1", "feet=3", "polygon=3", "trees=3", "chart=2", "look=1", "thin=22", "corners=2"]
    print(json.dumps({"input_sha256": frozen, "options": options}), flush=True)
    assert case[-1]
    with compiled(frozen) as binary:
        for idx in case[-1]:
            print("checking known vertex",idx,flush=True)
            subprocess.run([binary, *options], input=encode(case, idx), text=True, check=True)


if __name__ == "__main__":
    if not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("run with the shared scientific watchdog")
    case = radius(example())
    exercise(case)
    print("distinct actual farthest vertices", len(case[-1]))
