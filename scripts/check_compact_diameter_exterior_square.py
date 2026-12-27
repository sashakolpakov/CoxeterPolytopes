"""Price the exterior-square diameter inequalities in the original registered moments."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
import os
from pathlib import Path
import sys

import check_compact_wall_example as fixture
from check_compact_common_shared_matching import bilinear, negative_vector
from solve_compact_distance_lp import ROOT, inherited_lock


PARENT = ROOT/"results/compact_distance_20261223/n9/vinberglinks1sdp"
NOTE = "research/global_formulation/compact_diameter_exterior_square.md"


def compound(a):
    pairs = list(combinations(range(len(a)), 2))
    return [[a[i][j]*a[k][l] - a[i][l]*a[k][j] for j, l in pairs] for i, k in pairs]


def joint(a, b, cross, r):
    left, right = compound(a), compound(b)
    return ([[r*x for x in row]+list(z) for row, z in zip(left, cross, strict=True)]
            + [list(z)+[r*x for x in row] for z, row in zip(zip(*cross), right, strict=True)])


def h8_rank(matrix):
    """Exact semidefinite elimination in the ordered field Q(sqrt(5))."""
    m = [row[:] for row in matrix]
    n = len(m)
    rank = 0
    for i in range(n):
        p = m[i][i]
        assert p.sign() >= 0
        if not p.sign():
            assert all(x.sign() == 0 for x in m[i][i:])
            continue
        rank += 1
        for j in range(i+1, n):
            if not m[i][j].sign():
                continue
            factor = m[i][j]/p
            for k in range(j, n):
                if m[i][k].sign():
                    m[j][k] = m[k][j] = m[j][k] - factor*m[i][k]
    return rank


def control(template):
    f, _, dot, _, gram, vertices, rays, norms, _ = fixture.example()
    p, q = 32, 33
    assert norms[p] == norms[q]
    r = -norms[p]/dot(rays[p], rays[q])
    assert r.sign() > 0 and (1-r).sign() > 0
    def matrix(i, j):
        a, b = vertices[i], vertices[j]
        def old(t):
            assert all(gram[x][y].b == 0 for x in t for y in t)
            return [[gram[x][y].a/2 for y in t] for x in t]
        z = [[-r*gram[x][y]/2 for y in b] for x in a]
        A, B = old(a), old(b)
        result = joint(A, B, compound(z), r)
        symbolic = template.block("h8", A, B, lambda s,t:tuple(sorted((s,t))))["entries"]
        values = [f(1), r, *([f(0)]*16), *(x for row in z for x in row)]
        for s, row in enumerate(symbolic):
            for t, expr in enumerate(row):
                assert result[s][t] == sum((values[u]*values[v]*co for (u,v),co in expr.items()), f(0))
        return result
    m = matrix(p, q)
    size = len(m)
    assert size == 56 and all(m[i][j] == m[j][i] for i in range(size) for j in range(i))
    order = [*range(size//2, size), *range(size//2)]
    assert matrix(q, p) == [[m[i][j] for j in order] for i in order]
    rank = h8_rank(m)
    assert rank == 49 and any(x != f(0) for row in m[:28] for x in row[28:])
    return dict(vertices=[p, q], both_orientations=True, matrix_order=size, rank=rank,
                nullity=size-rank, reciprocal_cosh=r.encoded())


def price(a, b, entries, point, template, conic):
    n = len(a)
    pairs = list(combinations(range(n), 2))
    def key(i, j):
        (name, coefficient), = entries[i][j].items()
        assert coefficient == 1
        return name
    def product(i, j, k, l):
        return key(2+2*n+n*i+j, 2+2*n+n*k+l)
    def minor(i, k, j, l):
        return point[product(i, j, k, l)] - point[product(i, l, k, j)]
    cross = [[minor(i, k, j, l) for j, l in pairs] for i, k in pairs]
    r = point[key(0, 1)]
    m = joint(a, b, cross, r)
    symbolic = template.block("pricing", a, b, key)["entries"]
    assert m == [[conic.value(expr, point) for expr in row] for row in symbolic]
    w = negative_vector(m)
    record = dict(matrix_order=len(m), cell_mass=point[key(0, 0)], reciprocal_cosh_moment=r,
                  cross_minors=len(pairs)**2, nonzero_cross_entries=sum(v != 0 for row in cross for v in row),
                  exact_psd=w is None)
    if w is not None:
        value = bilinear(m, w, w)
        assert value < 0
        left, right = w[:len(pairs)], w[len(pairs):]
        coefficients = {key(0, 1):bilinear(compound(a), left, left)+bilinear(compound(b), right, right)}
        for s, (i, k) in enumerate(pairs):
            for t, (j, l) in enumerate(pairs):
                v = 2*left[s]*right[t]
                if v:
                    for name, factor in ((product(i,j,k,l), v), (product(i,l,k,j), -v)):
                        coefficients[name] = coefficients.get(name, Q(0))+factor
        row = {name:v for name, v in coefficients.items() if v}
        assert sum(point[name]*v for name, v in row.items()) == value
        record.update(negative_direction=w, cut_in_original_coordinates=row, exact_value=value)
    return record


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = (ROOT/args.output).resolve()
    if not out.is_relative_to(ROOT/"results") or out.exists():
        raise ValueError("Use a fresh results path")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import compact_diameter_pair as full, conic, solver_gate
    from research.global_formulation import compact_diameter_exterior_square as template
    file = PARENT/"model.json"
    reg = PARENT/"registration/result.json"
    source = PARENT/"constant2/result.json"
    saved = PARENT/"constant2/original_point.exact.json"
    original = json.loads(source.read_bytes())
    assert original["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE_AT_CONSTANT_DIAMETER"
    files = [Path(__file__), file, reg, source, saved, ROOT/NOTE, Path(full.__file__), Path(template.__file__),
             Path(conic.__file__), Path(solver_gate.__file__), Path(fixture.__file__),
             ROOT/"scripts/check_compact_common_shared_matching.py", ROOT/"scripts/solve_compact_distance_lp.py",
             ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
             ROOT/"data/known_examples/bugaenko_compact_h8.json"]
    def pins():
        return {p.relative_to(ROOT).as_posix():solver_gate.file_digest(p) for p in files}
    before = pins()
    for name in original["source_bindings"].keys() & before.keys():
        assert before[name] == original["source_bindings"][name]
    solver_gate.check_registered_input(before[file.relative_to(ROOT).as_posix()], reg)
    point = {k:Q(v) for k, v in json.loads(saved.read_bytes()).items()}
    assert conic.digest_bytes(conic.canonical(point)) == original["point_sha256"]
    data = conic.read_model(file)
    assert set(point) == set(data["variables"])
    blocks = {b["name"]:b["entries"] for b in data["blocks"]
              if b["name"].startswith("diameter_") and b["name"].endswith("_moment")}
    del data
    checks = {}
    for left, right in combinations_with_replacement(full.TYPES, 2):
        name = "diameter_"+(left+"_"+right).replace(":", "_")+"_moment"
        entries = blocks[name]
        assert len(entries) == 101 and all(len(row) == 101 for row in entries)
        checks[name] = price(full.metric(left), full.metric(right), entries, point, template, conic)
    assert len(checks) == len(blocks) == 3
    h8 = control(template)
    assert before == pins()
    result = dict(status="EXACT_DIAMETER_EXTERIOR_SQUARE_PRICING", source_bindings=before,
                  point_sha256=original["point_sha256"], original_cells=checks, h8_control=h8,
                  cuts_saved_point=any(not t["exact_psd"] for t in checks.values()), accepted_bounds_changed=False)
    conic.write_json(out, result)
    print(result["status"], "cuts saved point", result["cuts_saved_point"], "H8 rank", h8["rank"], flush=True)


if __name__ == "__main__":
    main()
