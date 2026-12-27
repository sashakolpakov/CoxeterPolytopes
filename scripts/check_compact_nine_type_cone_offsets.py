"""Certify a small rational offset of a compact shape chamber in Klein space."""

import argparse
from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import random

import numpy as np
from flint import fmpz_mat
from scipy.spatial import ConvexHull
from sympy import Matrix, ilcm, ones

from check_compact_nine_mixed_volume_seed import dot, fan, type_cone
from solve_compact_distance_lp import ROOT, inherited_lock


def integral(matrix):
    return matrix * ilcm(*(x.q for x in matrix))


def time_form(rays):
    _, _, form = type_cone(rays, fan(rays))
    normals = Matrix(rays)
    center = ones(10,1) - normals[3:,:] * normals[:3,:].inv() * ones(3,1)
    time = integral(form * center)
    return [[int(x) for x in row] for row in integral(form).tolist()], [int(x) for x in time], center


def perturb(data, seed):
    full = data['circuit_forms']
    indices = [int(i) for i in data['irredundancy_witnesses']]
    rows = [full[i] for i in indices]
    scale = 1000000
    u = [sum(column) for column in zip(*rows)]
    rng = random.Random(seed)
    offsets = [rng.randrange(-990,991) for row in rows]
    adjusted = []
    for row, offset in zip(rows, offsets):
        values = [scale*sum(u)*a + offset*sum(row)*b for a,b in zip(row,u)]
        assert sum(values) > 0
        divisor = reduce(gcd,values)
        adjusted.append([v//divisor for v in values])
    return indices, offsets, adjusted


def extreme_rays(walls,center,form,time):
    rows = [w[3:] for w in walls]
    dual = np.array([[x/sum(row) for x in row[3:]] for row in walls])
    drop = max(range(10),key=lambda i: abs(center[i]))
    coords = np.delete(dual,drop,axis=1)
    coords -= coords.mean(axis=0)
    coords /= coords.std(axis=0)
    hull = ConvexHull(coords, qhull_options="Qx")
    facets = [tuple(sorted(map(int, f))) for f in hull.simplices]
    assert len(set(facets)) == len(facets) and set().union(*map(set,facets)) == set(range(len(walls)))
    incidence = Counter(ridge for f in facets for ridge in combinations(f,8))
    assert set(incidence.values()) == {2}
    for face in facets:
        kernel,nullity = fmpz_mat([rows[i] for i in face]).nullspace()
        assert nullity == 1
        ray = [int(kernel[i,0]) for i in range(10)]
        divisor = reduce(gcd,ray)
        ray = [x//divisor for x in ray]
        values = [dot(row,ray) for row in rows]
        if min(values) < 0:
            ray = [-x for x in ray]
            values = [-x for x in values]
        assert min(values) >= 0 and tuple(i for i,z in enumerate(values) if z == 0) == face
        assert dot(ray,time)>0 and dot(ray, [dot(r,ray) for r in form])>0
    return facets


def nonfaces(vertices,n):
    bits = [sum(1 << v for v,f in enumerate(vertices) if i in f) for i in range(n)]
    full = (1 << len(vertices)) - 1

    def face(group):
        common = full
        for i in group:
            common &= bits[i]
            if not common:
                break
        return bool(common)

    dotted = [p for p in combinations(range(n),2) if not face(p)]
    for size in range(6,11):
        for group in combinations(range(n),size):
            if not face(group) and all(face(group[:i]+group[i+1:]) for i in range(size)):
                return dotted, group
    return dotted, None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--seed",default=5281,type=int)
    args = p.parse_args()
    inherited_lock()
    if not __debug__ or args.out.exists() or not args.out.resolve().is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    data = json.loads(args.input.read_bytes())
    indices, offsets, walls = perturb(data,args.seed)
    form,time,center = time_form(data["normals"])
    vertices = extreme_rays(walls,center,form,time)
    dotted,obstruction = nonfaces(vertices,len(walls))
    result = dict(seed=args.seed,source_sha256=sha256(args.input.read_bytes()).hexdigest(),
                  original_wall_indices=indices,offset_numerators=offsets,offset_denominator=1000000,
                  facet_forms=walls,vertices=vertices,vertex_count=len(vertices),
                  exact_all_rays_common_timelike=True,exact_all_vertices_simple=True,
                  disjoint_pairs=dotted,large_minimal_nonface=obstruction)
    args.out.write_text(json.dumps(result, separators=(",",":"))+"\n")
    print(f"Facets {len(indices)}, vertices {len(vertices)}, disjoint pairs {len(dotted)}, large minimal nonface {obstruction}")


if __name__ == "__main__":
    main()
