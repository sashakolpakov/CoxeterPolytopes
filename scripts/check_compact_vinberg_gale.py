"""Compare every principal Gram to the full homogeneous Gale coface test on two chambers."""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import os
from pathlib import Path

import check_compact_wall_example as fixture
from solve_compact_distance_lp import ROOT, inherited_lock

P6 = Path("data/known_examples/p6_10_exact_certificate.json")
H8 = Path("data/known_examples/bugaenko_compact_h8.json")


def six_gram(record, field):
    scaling = record["golden_crystallographic_scaling"]
    phi = field(Fraction(1, 2), Fraction(1, 2))
    diagonal = scaling["diagonal"]
    gram = [[field(x if i == j else 0) for j in range(len(diagonal))]
            for i, x in enumerate(diagonal)]

    def put(i, j, entry):
        a, b = entry
        gram[i-1][j-1] = gram[j-1][i-1] = a + b*phi

    for i, j, m in record["unit_gram"]["ordinary_edges_i_j_m"]:
        put(i, j, scaling["ordinary_entry_by_m_as_a_plus_b_phi"][str(m)])
    for edge in scaling["dotted_entries_as_a_plus_b_phi"]:
        put(*edge["facets"], edge["entry"])
    return gram


def kernel(rows, columns, field):
    mat = [row.copy() for row in rows]
    pivots = []
    for col in range(columns):
        r = len(pivots)
        found = next((i for i in range(r, len(mat)) if mat[i][col] != 0), None)
        if found is None:
            continue
        mat[r], mat[found] = mat[found], mat[r]
        mat[r] = [v / mat[r][col] for v in mat[r]]
        for i, row in enumerate(mat):
            if i != r and row[col] != 0:
                mat[i] = [v - row[col]*w for v, w in zip(row, mat[r], strict=True)]
        pivots.append(col)
    basis = []
    for free in sorted(set(range(columns)) - set(pivots)):
        v = [field(int(j == free)) for j in range(columns)]
        for i, p in enumerate(pivots):
            v[p] = -mat[i][free]
        assert all(sum(a*b for a, b in zip(v, row, strict=True)) == 0 for row in rows)
        basis.append(v)
    return basis


def gram_inertia(matrix, field):
    """Symmetric elimination using exact congruences, including zero-diagonal pivots."""
    mat = matrix
    pos = neg = 0
    det = field(1)
    while mat:
        pivot = next((i for i, row in enumerate(mat) if row[i] != 0), None)
        if pivot is not None:
            p = mat[pivot][pivot]
            left = [i for i in range(len(mat)) if i != pivot]
            pos += p.sign() > 0
            neg += p.sign() < 0
            det *= p
            mat = [[mat[i][j] - mat[i][pivot]*mat[pivot][j]/p for j in left] for i in left]
            continue
        pair = next(((i, j) for i, j in combinations(range(len(mat)), 2) if mat[i][j] != 0), None)
        if pair is None:
            return (pos, neg, len(mat)), field(0)
        i, j = pair
        p = mat[i][j]
        left = [k for k in range(len(mat)) if k not in pair]
        pos += 1
        neg += 1
        det *= -p*p
        mat = [[mat[a][b] - (mat[a][i]*mat[j][b] + mat[a][j]*mat[i][b])/p
                for b in left] for a in left]
    return (pos, neg, 0), det


def mask(indices):
    return sum(1 << j for j in indices)


def cofaces(gram, field, dim):
    count = len(gram)
    basis = kernel(gram, count, field)
    assert len(basis) == count-dim-1
    circuits = []
    for size in range(1, len(basis)+2):
        for subset in combinations(range(count), size):
            restricted = [[row[j] for j in subset] for row in basis]
            dep = kernel(restricted, size, field)
            if len(dep) == 1 and len(signs := {v.sign() for v in dep[0]}) == 1 and 0 not in signs:
                circuits.append(mask(subset))
    # Positive on every coordinate of the complement iff it is the union
    # of supports of positive circuits; all circuits used must lie inside it.
    full = (1 << count)-1
    faces = set()
    for omitted in range(1, full+1):
        union = 0
        for circuit in circuits:
            if circuit & omitted == circuit:
                union |= circuit
        if omitted == union:
            faces.add(full ^ omitted)
    return faces, circuits


def inspect(gram, field, dim, known_vertices=None):
    n = len(gram)
    ids = range(n)
    faces, circuits = cofaces(gram, field, dim)
    data = {}
    for size in range(n+1):
        for subset in combinations(ids, size):
            inertia, scaled_det = gram_inertia([[gram[i][j] for j in subset] for i in subset], field)
            p, m, z = inertia
            k = mask(subset)
            assert p+m+z == size and p <= dim and m <= 1 and (not z or m == 1)
            assert (k in faces) == (m == z == 0)
            assert size < dim+2 or scaled_det == 0
            unit_det = scaled_det
            for i in subset:
                unit_det /= gram[i][i]
            data[k] = (inertia, unit_det)
    assert data[(1<<n)-1][0] == (dim, 1, n-dim-1)
    vertices = {k for k in faces if k.bit_count() == dim}
    assert len(vertices) == len(circuits)
    if known_vertices is not None:
        assert vertices == {mask(v) for v in known_vertices}
    missing = [k for k in data if k not in faces and all((k ^ (1<<j)) in faces for j in ids if (k>>j)&1)]
    assert all(2 <= k.bit_count() <= 5 and data[k][0] == (k.bit_count()-1,1,0) for k in missing)
    def labels(k):
        return [i+1 for i in ids if k & (1<<i)]
    witness = None
    counts = Counter()
    for a,b in combinations(missing, 2):
        if a & b:
            continue
        inertia, det = data[a | b]
        assert inertia[1] == 1
        assert any(gram[i][j] != 0 for i in ids for j in ids if a & (1<<i) and b & (1<<j))
        counts["singular" if det == 0 else "nonsingular"] += 1
        if det != 0 and (witness is None or (a|b).bit_count() < len(witness["union"])):
            witness = dict(first=labels(a), second=labels(b), union=labels(a|b), inertia=inertia,
                           first_unit_det=data[a][1].encoded(), second_unit_det=data[b][1].encoded(),
                           union_unit_det=det.encoded())
    return dict(dimension=dim, facets=n, full_inertia=data[(1<<n)-1][0], subsets=len(data),
                vertices=len(vertices), positive_gale_circuits=len(circuits),
                face_subsets_including_empty=len(faces), missing_faces=[labels(k) for k in missing],
                all_large_determinants_zero=sum(k.bit_count()>=dim+2 for k in data),
                disjoint_missing_face_unions=dict(counts), nonsingular_example=witness,
                coefficient_field_encoding="a+b sqrt(5), coefficients [a,b], original unit diagonal")


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = (ROOT / args.output).resolve()
    if not out.is_relative_to(ROOT/"results") or out.exists():
        raise ValueError("Use a fresh results path")
    paths = [P6,H8,Path(__file__).resolve().relative_to(ROOT),Path(fixture.__file__).resolve().relative_to(ROOT),
             Path("scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"),Path("scripts/solve_compact_distance_lp.py")]
    def hashes():
        return {str(p):hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths}
    pins = hashes()
    field = fixture.field(5)
    six = inspect(six_gram(json.loads((ROOT/P6).read_bytes()),field),field,6)
    field, _, _, _, gram, vertices, *_ = fixture.example()
    eight = inspect(gram,field,8,vertices)
    assert six["vertices"] == 31 and eight["vertices"] == 41
    assert six["nonsingular_example"] or eight["nonsingular_example"]
    assert pins == hashes()
    results = dict(status="EXACT_GALE_AND_GRAM_CONTROLS", source_bindings=pins, p6=six, h8=eight, accepted_bounds_changed=False)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    print(json.dumps({k:results[k] for k in ("status","p6","h8")}))


if __name__ == "__main__":
    main()
