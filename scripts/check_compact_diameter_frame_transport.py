"""Test diameter frame and partial transpose inequalities on the registered exact point."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
import json
import os
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat

import check_compact_wall_example as fixture
from check_compact_common_shared_matching import bilinear, negative_vector
from check_compact_diameter_exterior_square import h8_rank
from solve_compact_distance_lp import ROOT, inherited_lock


PARENT = ROOT / "results/compact_distance_20261223/n9/facetcountlinks1sdp"


def fast_q(x):
    return fmpq(x.numerator, x.denominator)


def exact_test(matrix):
    # A real symmetric M is PSD iff det(tI+M) has nonnegative coefficients.
    # For the converse a negative eigenvalue would give a positive real root.
    assert all(row[j] == matrix[j][i] for i, row in enumerate(matrix) for j in range(i))
    f = [[fast_q(x) for x in row] for row in matrix]
    if all(c >= 0 for c in (-fmpq_mat(f)).charpoly().coeffs()):
        return None
    v = negative_vector(f)
    assert v is not None
    return [Q(str(x)) for x in v]


def quadratic_rank(matrix):
    # Restriction of scalars from Q(sqrt(5)) doubles the rank.
    a = [[fast_q(x.a) for x in row] for row in matrix]
    b = [[fast_q(x.b) for x in row] for row in matrix]
    block = [ar + [5*x for x in br] for ar, br in zip(a, b)] + [br+ar for ar, br in zip(a, b)]
    rank = fmpq_mat(block).rank()
    assert rank % 2 == 0
    return rank//2


def matrices(a, b, moment):
    n = len(a)
    pairs = list(product(range(n), repeat=2))
    z = [[2 + 2*n + n*i + j for j in range(n)] for i in range(n)]
    r = moment(0, 1)
    for sign in (-1, 1):
        d = r + sign*moment(1, 1)
        cross = [[moment(0, z[i][j]) + sign*moment(1, z[i][j]) - moment(2+i, 2+n+j)
                  for j in range(n)] for i in range(n)]
        block = [[d*x for x in row] + c for row, c in zip(a, cross, strict=True)]
        block += [list(c) + [d*x for x in row] for c, row in zip(zip(*cross), b, strict=True)]
        yield f"transport_{sign:+d}", block
    yield "partial_transpose", [
        [moment(z[i][l], z[k][j]) + r*a[i][k]*b[j][l] for k, l in pairs] for i, j in pairs
    ]


def actual_control():
    field, _, dot, walls, gram, vertices, rays, norms, _ = fixture.example()
    records = {}
    for p, q in ((32, 33), (33, 32)):
        assert norms[p] == norms[q] and norms[p].sign() > 0
        r = -norms[p]/dot(rays[p], rays[q])
        assert r.sign() > 0 and (1-r).sign() > 0
        left, right = vertices[p], vertices[q]
        n = len(left)
        def metric(side):
            return [[gram[i][j]/2 for j in side] for i in side]
        # Coordinates 2 through 2+2*n-1 are heights with one common square-root factor.
        values = [field(1), r, *[-r*dot(rays[q], walls[i]) for i in left],
                  *[-r*dot(rays[p], walls[j]) for j in right],
                  *[-r*gram[i][j]/2 for i in left for j in right]]
        def moment(i, j):
            h = sum(2 <= v < 2+2*n for v in (i, j))
            assert h in (0, 2)
            value = values[i]*values[j]
            return value/(2*norms[p]) if h else value
        ranks = {name:(quadratic_rank(matrix) if name == "partial_transpose" else h8_rank(matrix))
                 for name, matrix in matrices(metric(left), metric(right), moment)}
        assert ranks == {"transport_-1":n, "transport_+1":n, "partial_transpose":n*n-n+1}
        records[f"{p}_{q}"] = ranks
    return records


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    output = (ROOT/parser.parse_args().out).resolve()
    if not output.is_relative_to(ROOT/"results") or output.exists():
        raise ValueError("Use a fresh results path")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import compact_diameter_pair as full, conic, solver_gate
    model = PARENT/"model.json"
    registration = PARENT/"registration/result.json"
    receipt = PARENT/"primal1/result.json"
    saved = PARENT/"primal1/original_point.exact.json"
    pins = {p.relative_to(ROOT).as_posix():solver_gate.file_digest(p) for p in (
        model, registration, saved, receipt, Path(__file__), Path(full.__file__), Path(fixture.__file__),
        ROOT/"scripts/check_compact_common_shared_matching.py", ROOT/"scripts/check_compact_diameter_exterior_square.py",
        ROOT/"data/known_examples/bugaenko_compact_h8.json")}
    result = json.loads(receipt.read_bytes())
    assert result["status"] == "EXACT_STRENGTHENED_DIMENSION_NINE_SDP_FEASIBLE"
    assert pins[model.relative_to(ROOT).as_posix()] == result["model_sha256"]
    solver_gate.check_registered_input(result["model_sha256"], registration)
    point = {k:Q(v) for k, v in json.loads(saved.read_bytes()).items()}
    assert conic.digest_bytes(conic.canonical(point)) == result["point_sha256"]
    h8 = actual_control()
    data = conic.read_model(model)
    assert set(data["variables"]) == set(point)
    blocks = {b["name"]:b["entries"] for b in data["blocks"]
              if b["name"].startswith("diameter_") and b["name"].endswith("_moment")}
    del data
    cells = {}
    for left, right in combinations_with_replacement(full.TYPES, 2):
        name = "diameter_" + (left+"_"+right).replace(":", "_") + "_moment"
        entries = blocks[name]
        assert len(entries) == 101 and all(len(row) == 101 for row in entries)
        def moment(i, j):
            (coord, coef), = entries[i][j].items()
            assert coef == 1
            return point[coord]
        checks = {}
        for label, matrix in matrices(full.metric(left), full.metric(right), moment):
            direction = exact_test(matrix)
            rec = dict(order=len(matrix), exact_psd=direction is None)
            if direction is not None:
                value = bilinear(matrix, direction, direction)
                assert value < 0
                rec.update(negative_direction=direction, quadratic_value=value)
            checks[label] = rec
        cells[name] = checks
    assert cells.keys() == blocks.keys() and len(cells) == 3
    cuts = any(not b["exact_psd"] for cell in cells.values() for b in cell.values())
    conic.write_json(output, dict(status="EXACT_FRAME_TRANSPORT_PRICING", cuts_saved_point=cuts,
                     source_bindings=pins, point_sha256=result["point_sha256"], cells=cells, h8_ranks=h8))
    print("EXACT_FRAME_TRANSPORT_PRICING", "cuts saved point", cuts, flush=True)


if __name__ == "__main__":
    main()
