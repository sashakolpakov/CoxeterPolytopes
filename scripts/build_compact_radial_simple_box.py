"""Certify the simple compact tube between two reflected D9 corners and classify all its ridges and missing faces."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import sys
from flint import fmpq, fmpq_mat
from build_compact_radial_pair_chamber import fm, rational_matrix
from solve_compact_distance_lp import ROOT, inherited_lock


def rows(v):
    return fmpq_mat([x.tolist()[0] for x in v])


def maximal_cliques(neighbors):
    def visit(selected, remaining, excluded):
        if not remaining and not excluded:
            yield tuple(sorted(selected))
            return
        piv = max(remaining | excluded, key=lambda i: len(remaining & neighbors[i]))
        for i in sorted(remaining - neighbors[piv]):
            yield from visit(selected + [i], remaining & neighbors[i], excluded & neighbors[i])
            remaining.remove(i)
            excluded.add(i)
    return set(visit([], set(range(len(neighbors))), set()))


def main():
    inherited_lock()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--core", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    inp, out = (ROOT / args.core).resolve(), (ROOT / args.out).resolve()
    mesh = out.with_suffix(".shape.json.gz")
    if not __debug__ or out.exists() or mesh.exists() or not out.is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh results path")
    source = json.loads(inp.read_bytes())
    assert source["status"] == "EXACT_NONCOMPACT_H9_COXETER_CHAMBER_WITH_TWO_D9_VERTICES"
    G = fm(source["metric"])
    p, q = [fm([v]) for v in source["endpoints"]]
    left = [fm([v]) for v in source["outward_unit_normals"][:9]]
    def dot(x, y):
        return (x * G * y.transpose())[0, 0]
    o, a = (p + q) * fmpq(1, 2), (q - p) * fmpq(1, 2)
    o2, a2 = dot(o, o), dot(a, a)
    assert o2 < 0 < a2 and o2 + a2 == -1 and dot(o, a) == 0
    right = [n - a * (2 * dot(a, n) / a2) for n in left]
    A = rows(left) * G * rows(left).transpose()
    assert rows(right) * G * rows(right).transpose() == A
    cross = rows(left) * G * rows(right).transpose()
    assert max(cross.entries()) < -1
    zcov, tcov = o * G * (1 / o2), a * G * (1 / a2)
    hcov = [n * G * (1 / dot(a, n)) for n in left]
    chart = rows([zcov, tcov] + [hcov[8] - hcov[i] for i in range(8)])
    T = chart.transpose().inv()
    assert T.tolist()[:2] == rows([o, a]).tolist()
    gram = T * G * T.transpose()
    base = (T * (zcov + tcov - hcov[8]).transpose()).entries()
    assert base[:2] == [0, 0]
    lipschitz = 8 * (1 + sum(abs(v) for v in base[2:]))
    transverse = 64 * sum(abs(gram[i, j]) for i in range(2, 10) for j in range(2, 10))
    eps = fmpq(1)
    while eps*lipschitz >= fmpq(1, 2) or a2*(2*eps*lipschitz+(eps*lipschitz)**2)+eps**2*transverse >= 1:
        eps /= 2
    sides, names = [], [f"left_{i}" for i in range(9)] + [f"right_{i}" for i in range(9)]
    for i in range(8):
        for sign, bound, prefix in ((-1, eps, "low"), (1, (i+1)*eps, "high")):
            chart_side = fmpq_mat([[-bound, 0]+[sign * int(j == i) for j in range(8)]])
            sides.append(chart_side * chart * G.inv())
            names.append(f"{prefix}_{i}")
    W = rows(left + right + sides)
    evaluation = T * G * W.transpose()
    wallgram = W * G * W.transpose()
    assert min(wallgram[i, i] for i in range(34)) > 0
    assert [dot(w, a) for w in sides] == [0]*16

    # The lower and upper graphs have the same max(0,y_0,...,y_7) fan.
    # At a vertex the tied maximum equals zero, or equals one fixed upper side.
    coordinates, masks = [], []
    projections = list(product(*[(-1, 0) for _ in range(8)]))
    for k in range(8):
        alternatives = [(k+1,) if j==k else (-1, min(j+1, k+1)) for j in range(8)]
        projections.extend(product(*alternatives))
    assert len(set(projections)) == len(projections) == 1280
    for y in projections:
        magnitude = max(0, *y)
        active = [i for i in range(8) if y[i] == magnitude] + ([8] if magnitude == 0 else [])
        lateral = [18+2*i+int(z > 0) for i,z in enumerate(y) if z == -1 or z == i+1]
        assert len(active)+len(lateral) == 9
        radius = 1-eps*(sum(v*w for v,w in zip(y, base[2:]))+magnitude)
        assert radius > 0
        for end, sign in enumerate((-1,1)):
            coord = [1, sign*radius, *[eps*v for v in y]]
            coordinates.append(coord)
            masks.append(tuple(sorted([9*end+i for i in active]+lateral)))
    assert len(set(masks)) == 2560
    # Every vertex is strictly timelike, and every listed mask binds precisely.
    vertices = fmpq_mat(coordinates)
    for j, values in enumerate((vertices * evaluation).tolist()):
        assert max(values)==0 and tuple(i for i,x in enumerate(values) if not x) == masks[j]
    dual_vertices = (vertices*gram).tolist()
    norm_max = max(sum(a*b for a,b in zip(v,d)) for v,d in zip(coordinates,dual_vertices))
    assert norm_max < 0
    for end, point in enumerate((p,q)):
        i = masks.index(tuple(range(9*end,9*end+9)))
        assert fmpq_mat([coordinates[i]])*T == point
    assert set(range(34)) == set().union(*(set(s) for s in masks))
    # Simple bounded polytopes have a ridge at every pair of incident facets.
    pairs = set(pair for mask in masks for pair in combinations(mask,2))
    neighbors = [set() for _ in range(34)]
    for i,j in pairs:
        neighbors[i].add(j)
        neighbors[j].add(i)
    assert maximal_cliques(neighbors) == set(masks)
    standard = {fmpq(0):"right",fmpq(1,4):"order_3",fmpq(1,2):"order_4",fmpq(3,4):"order_6"}
    types, examples = Counter(), {}
    missing, absent = [], Counter()
    for i,j in combinations(range(34),2):
        d = wallgram[i,j]
        rho = d*d/(wallgram[i,i]*wallgram[j,j])
        if (i,j) in pairs:
            assert rho < 1
            kind = "obtuse" if d>0 else standard.get(rho, "non_Coxeter_acute")
            types[kind] += 1
            examples.setdefault(kind, dict(facets=[names[i],names[j]],squared_cosine=str(rho),product=str(d)))
        else:
            kind = "intersecting_planes" if rho<1 else "parallel" if rho==1 else "ultraparallel"
            absent[kind]+=1
            missing.append((i,j,kind))
            if rho<1:
                examples.setdefault("non_Lanner_missing_pair",dict(facets=[names[i],names[j]],determinant=str(wallgram[i,i]*wallgram[j,j]-d*d),product=str(d)))
    assert "non_Lanner_missing_pair" in examples and types["obtuse"]+types["non_Coxeter_acute"]>0
    with gzip.open(mesh, "xt") as f:
        json.dump(conic.plain(dict(metric=source["metric"],homogeneous_chart_row_basis_to_lorentz=rational_matrix(T),
                 outward_normals=rational_matrix(W),facet_labels=names,chart_vertices=rational_matrix(vertices),
                 incident_facets=masks,missing_pairs=missing)),f,separators=(",",":"))
    conic.write_json(out, dict(status="EXACT_SIMPLE_COMPACT_H9_POLYTOPE_WITH_TWO_D9_VERTICES",dimension=9,
        facets=34,vertices=len(masks),ridges=len(pairs),simple=True,compact=True,coxeter=False,
        maximal_cliques=len(masks),largest_missing_face=2,facet_ridge_angles=dict(types),
        missing_pair_planes=dict(absent),witnesses=examples,epsilon=str(eps),maximum_vertex_square=str(norm_max),
        reciprocal_endpoint_cosh=source["r"],reflection_symmetric=True,left_height_atom=source["atom_indices"][0],
        source_chamber_sha256=sha256(inp.read_bytes()).hexdigest(),shape_file=mesh.relative_to(ROOT).as_posix(),
        shape_sha256=sha256(mesh.read_bytes()).hexdigest(),worker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        accepted_bounds_changed=False))
    print("Exact simple compact D9-ended tube",len(masks),len(pairs),dict(types),dict(absent),flush=True)


if __name__=="__main__":
    main()
