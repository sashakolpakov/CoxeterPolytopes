"""Check a single 13-ray type-cone chamber in the Fillastre–Izmestiev model."""

import argparse
import itertools
import json
import math
from fractions import Fraction
from functools import reduce
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix, Rational, zeros

from solve_compact_distance_lp import ROOT, inherited_lock


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def det(a, b, c):
    return dot(a, cross(b, c))


def normals():
    # Integer rays near a spherical Fibonacci configuration.
    rows = []
    for i in range(13):
        z = (12 - 2*i)/13
        r = math.sqrt(1 - z*z)
        t = i*math.pi*(3 - math.sqrt(5))
        rows.append(tuple(round(1000*x) for x in (r*math.cos(t), r*math.sin(t), z)))
    return rows


def fan(rays):
    vertices = {}
    for a, b, c in itertools.combinations(range(len(rays)), 3):
        x, y, z = rays[a], rays[b], rays[c]
        denominator = det(x, y, z)
        assert denominator, "three rays are coplanar"
        point = tuple(Fraction(sum(col), denominator)
                      for col in zip(cross(y,z), cross(z,x), cross(x,y)))
        values = [dot(v, point) for v in rays]
        if max(values) == 1:
            assert values.count(1) == 3
            vertices[a,b,c] = point
    assert len(vertices) == 22 and len(set(itertools.chain(*vertices))) == 13
    return vertices


def circuit(i, j, k, l, rays):
    indices = [i, j, k, l]
    row = [0]*len(rays)
    for q in range(4):
        signed_minor = (-1)**q * det(*(rays[v] for s, v in enumerate(indices) if s != q))
        row[indices[q]] = signed_minor
    # All supports equal one at K, giving the correct inequality orientation.
    divisor = reduce(math.gcd, row)
    assert sum(row) != 0
    if sum(row) < 0:
        divisor = -divisor
    return [a//divisor for a in row]


def type_cone(rays, vertices):
    hessian = zeros(13)
    walls = {}
    for i, j in itertools.combinations(range(13), 2):
        adjacent = [t for t in vertices if i in t and j in t]
        if not adjacent:
            continue
        t, u = adjacent
        k, = set(t) - {i,j}
        l, = set(u) - {i,j}
        row = circuit(i, j, k, l, rays)
        walls.setdefault(tuple(row), []).append((i, j))
        # Off-diagonal volume Hessian equals edge length / |n_i x n_j|.
        direction = cross(rays[i], rays[j])
        length_ratio = abs(dot(direction, [a-b for a,b in zip(vertices[t],vertices[u])])) / dot(direction,direction)
        hessian[i,j] = hessian[j,i] = Rational(length_ratio.numerator, length_ratio.denominator)
    for i, r in enumerate(rays):
        j = next(q for q in range(3) if r[q])
        hessian[i,i] = -sum(hessian[i,k]*rays[k][j] for k in range(13))/r[j]
    assert hessian*Matrix(rays) == zeros(13,3)
    return list(walls), list(walls.values()), hessian[3:,3:]


def exposed_walls(rows):
    # Integer witnesses make the claimed surviving facets exact.
    scaled = np.array(rows, dtype=float)[:,3:]
    scaled /= np.linalg.norm(scaled, axis=1)[:,None]
    exposed = {}
    for i, row in enumerate(rows):
        signed = scaled.copy()
        signed[i] *= -1
        sol = linprog(np.zeros(10), A_ub=-signed, b_ub=-np.ones(len(rows)),
                      bounds=[(None,None)]*10, method="highs")
        if sol.success:
            w = [round(x*10**8) for x in sol.x]
            dots = [dot(other[3:],w) for other in rows]
            assert dots[i] < 0 and all(y > 0 for j,y in enumerate(dots) if i != j)
            exposed[i] = w
    return exposed


def run():
    rays = normals()
    vertices = fan(rays)
    rows, edges, form = type_cone(rays, vertices)
    witnesses = exposed_walls(rows)
    ids = list(witnesses)
    walls = Matrix([rows[i][3:] for i in ids])
    polar = -walls*form.inv()*walls.T
    assert all(polar[i,i] > 0 for i in range(len(ids)))
    positive = [(i,j) for i,j in itertools.combinations(range(len(ids)),2) if polar[i,j] > 0]
    rejected = {}
    if positive:
        def cos_squared(pair):
            i,j = pair
            return polar[i,j]**2/(polar[i,i]*polar[j,j])
        i,j = max(positive, key=cos_squared)
        rejected = dict(
            wall_indices=[ids[i], ids[j]],
            edge_indices=[edges[ids[i]], edges[ids[j]]],
            signed_gram_positive=True,
            normalized_gram_entry=float(math.sqrt(float(cos_squared((i,j))))),
            squared_gram_entry_exact=str(cos_squared((i,j))),
        )
    return dict(normals=rays, maximal_cones=list(vertices), circuit_forms=rows,
                circuit_edges=edges, irredundancy_witnesses=witnesses,
                dimension=9, proven_distinct_facets=len(witnesses),
                positive_pairs_among_exposed=len(positive), obstruction=rejected)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    inherited_lock()
    if not __debug__ or args.out.exists() or not args.out.resolve().is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    result = run()
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k:result[k] for k in ("dimension", "proven_distinct_facets", "positive_pairs_among_exposed", "obstruction")}))
