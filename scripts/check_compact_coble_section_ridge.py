"""Test the Coxeter angle and outer boundedness of the constructed Coble nef section."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import fmpq, fmpq_mat

from solve_compact_distance_lp import ROOT, inherited_lock


def product(v, w):
    return v[0] * w[0] - sum(a * b for a, b in zip(v[1:], w[1:], strict=True))


def combine(a, v, b, w):
    return tuple(a * s + b * t for s, t in zip(v, w, strict=True))


def compactness_outer_test(pole):
    # H.x = 1 and x = H - sum m_i e_i. Rows encode coefficient.m <= bound.
    facets = []
    for j in range(8):
        normal = [0] * 10
        normal[j], normal[j + 1] = -1, 1
        facets.append((normal, 0))
    for j in (8, 9):
        normal = [0] * 10
        normal[j] = -1
        facets.append((normal, 0))
    facets.extend([
        ([1] * 6 + [0] * 4, 2),  # strict conic
        ([1] * 10, 3),  # C/2
        ([1] + [0] * 8 + [1], 1),  # line through P and the node
        ([1, 1] + [0] * 8, 1),  # tangent line at P
    ])
    vertices = {}
    for active in combinations(range(len(facets)), 9):
        rows = [facets[i] for i in active]
        matrix = fmpq_mat([list(pole[1:])] + [r for r, _ in rows])
        if not matrix.det():
            continue
        v = tuple(matrix.solve(fmpq_mat([[-pole[0]]] + [[b] for _, b in rows])).entries())
        if v in vertices:
            continue
        if all(sum(m * u for m, u in zip(r, v, strict=True)) <= b for r, b in facets):
            vertices[v] = sum(t * t for t in v)
    maximum = max(vertices.values())
    return {
        "number_of_outer_vertices": len(vertices),
        "maximum_spatial_square": str(maximum),
        "timelike_outer_certificate": maximum < 1,
        "vertices_at_or_outside_unit_ball": [
            {"m": list(map(str, v)), "square": str(q)}
            for v, q in sorted(vertices.items()) if q >= 1
        ],
    }


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    output = (ROOT / parser.parse_args().out).resolve()
    if not __debug__ or output.parent != ROOT / "results" or output.exists():
        raise ValueError("Use a fresh result in the project results directory")
    source = ROOT / "results/compact_coble_edge_coordinates_20261226.json"
    record = json.loads(source.read_text())
    assert record["status"] == "EXACT_COBLE_NEF_SECTION_EDGE_COORDINATES"
    pole = tuple(95 * fmpq(s) for s in record["pole"])
    basis = [tuple(int(i == j) for i in range(11)) for j in range(11)]
    A = (3,) + (-1,) * 9 + (0,)
    F = combine(1, basis[0], -1, basis[10])
    chain = [combine(1, basis[i], -1, basis[i + 1]) for i in range(1, 9)]
    conic = (2,) + (-1,) * 6 + (0,) * 4
    C = combine(2, A, -2, basis[10])
    assert [product(F, v) for v in (A, conic, basis[10], C)] == [3, 2, 1, 4]
    assert product(A, pole) == -96 and product(F, pole) == 86
    assert product(pole, pole) == -42241
    x = combine(43, A, 48, F)
    assert product(x, pole) == 0 and product(x, x) == 12384
    assert all(product(x, u) == product(A, u) == product(F, u) == 0 for u in chain)
    assert [product(u, pole) for u in chain] == [-192] + [0] * 7
    projected = [combine(1, u, -product(u, pole) / product(pole, pole), pole) for u in chain]
    assert fmpq_mat([list(u) for u in projected]).rank() == 8
    u, v = projected[:2]
    cosine_square = product(u, v)**2 / (product(u, u) * product(v, v))
    assert cosine_square == fmpq(42241, 95236) and fmpq(1, 4) < cosine_square < fmpq(1, 2)
    p, q = [tuple(map(fmpq, endpoint)) for endpoint in record["edge_endpoints"]]
    eta = product(A, p)
    assert eta > 0 and eta == product(A, q)
    # For X=-h_t^2>=42241 the squared cosine is X/(4X-2*192^2).
    # It is strictly between 1/4 and 1/2 exactly when X>192^2.
    assert 42241 > 192**2 and fmpq(42241, 4*42241-2*192**2) == cosine_square
    result = {
        "status": "EXACT_NON_COXETER_RIDGE_ON_NODAL_COBLE_SECTION",
        "input": str(source.relative_to(ROOT)),
        "input_sha256": sha256(source.read_bytes()).hexdigest(),
        "checker_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "chain_face_nef_point": list(map(str, x)),
        "chain_face_nef_square": str(product(x, x)),
        "projected_gram_entries_T1_T2": list(map(str, (product(u,u), product(u,v), product(v,v)))),
        "squared_cosine": str(cosine_square),
        "eta": str(eta),
        "ample_deformation": "L+tA, t >= 0",
        "deformed_pole": "h_t=h+(96/eta)tA",
        "minus_deformed_pole_square": "X=42241+(18432/eta)t",
        "deformed_squared_cosine": "X/(4X-73728), strictly between 1/4 and 1/2",
        "outer_polytope": compactness_outer_test(pole),
        "accepted_bounds_changed": False,
    }
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "outer_polytope"}))
    print("Outer maximum spatial square:", result["outer_polytope"]["maximum_spatial_square"])


if __name__ == "__main__":
    main()
