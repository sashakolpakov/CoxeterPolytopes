"""Recover the facet incidences of the cubic Coble section from divisor bounds."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json

from flint import fmpq, fmpq_mat
from solve_compact_distance_lp import ROOT, inherited_lock


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def outer_curves():
    # A row (d,b) represents the divisor dH-sum b_i e_i.
    rows = []
    for i in range(8):
        b = [0] * 10
        b[i], b[i+1] = -1, 1
        rows.append((0, tuple(b)))
    for i in (8, 9):
        b = [0] * 10
        b[i] = -1
        rows.append((0, tuple(b)))
    rows.extend([(2, (1,)*6+(0,)*4), (6, (2,)*10),
                 (1, (1,)+(0,)*8+(1,)), (1, (1,1)+(0,)*8)])
    return rows


def vertices(pole, rows):
    result = {}
    for face in combinations(range(len(rows)), 9):
        equations = [rows[i] for i in face]
        mat = fmpq_mat([list(pole[1:])] + [list(b) for _, b in equations])
        if not mat.det():
            continue
        m = tuple(mat.solve(fmpq_mat([[-pole[0]]] + [[d] for d, _ in equations])).entries())
        if m in result:
            continue
        slacks = [d-dot(b,m) for d,b in rows]
        if min(slacks) >= 0:
            result[m] = tuple(i for i,s in enumerate(slacks) if not s)
    return result


def multiplicities(length, limit, total, squares):
    if length == 0:
        if total == squares == 0:
            yield ()
        return
    if total > length * limit or total * total > length * squares or squares > limit * total:
        return
    for top in range(min(limit, total), -1, -1):
        if top * top <= squares:
            for tail in multiplicities(length-1, top, total-top, squares-top*top):
                yield (top,) + tail


def candidates(rows, radius):
    for k in (1, 2):
        degree = 1
        while (1-radius) * degree**2 <= k * radius:
            for last in range(degree+1):
                for front in multiplicities(9, degree, 3*degree+k-2-last,
                                            degree**2+k-last**2):
                    b = front + (last,)
                    if all(degree*d >= dot(b,c) for d,c in rows):
                        yield degree, b
            degree += 1


def face_data(points, rows):
    active = []
    for i in range(len(rows)):
        pts = [m for m, inc in points.items() if i in inc]
        if pts and fmpq_mat([[x-y for x,y in zip(m,pts[0])] for m in pts]).rank() == 8:
            active.append(i)
    vertex_facets = [sorted(set(inc).intersection(active)) for inc in points.values()]
    missing = []
    for size in range(2,len(active)+1):
        for s in combinations(active,size):
            support = set(s)
            if (not any(set(t) <= support for t in missing)
                    and not any(support <= set(i) for i in vertex_facets)):
                missing.append(s)
    return dict(facets=active, vertex_facets=sorted(vertex_facets), minimal_nonfaces=missing)


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    out = (ROOT/parser.parse_args().out).resolve()
    assert __debug__ and out.parent == ROOT/"results" and not out.exists()
    source = ROOT/"results/compact_coble_edge_coordinates_20261226.json"
    pole = [fmpq(s) for s in json.loads(source.read_bytes())["pole"]]
    rows = outer_curves()
    points = vertices(pole,rows)
    radius = max(dot(m,m) for m in points)
    assert radius == fmpq(36083,36963)
    cuts = [(d,b) for d,b in candidates(rows,radius) if any(dot(b,m)>d for m in points)]
    record = dict(source_sha256=sha256(source.read_bytes()).hexdigest(), outer_rows=rows,
                  radius_squared=str(radius), possible_strict_cuts=cuts,
                  outer_face_data=face_data(points,rows))
    out.open("x").write(json.dumps(record,indent=2)+"\n")
    print("outer facets:",record["outer_face_data"]["facets"], "possible additional cuts:",cuts)


if __name__ == "__main__":
    main()
