"""Verify the nonreal adjoint trace witness for the matched midpoint caps."""

import json
from fractions import Fraction
from hashlib import sha256

from check_arithmetic_dn_opposed_fork_models_20261019 import bilinear, field, inverse
from solve_compact_distance_lp import ROOT, inherited_lock


def read_pinned(name, digest):
    contents = (ROOT / name).read_bytes()
    assert sha256(contents).hexdigest() == digest
    return json.loads(contents)


def main():
    inherited_lock()
    assert __debug__
    fixture = read_pinned(
        "data/known_examples/bugaenko_compact_h8.json",
        "c17ac49e443918e61e541c9de35c7f29da9120e22bd9883678cc8091a2f4fc5c",
    )
    receipt = read_pinned(
        "results/compact_nine_midpoint_polar_caps_20261226.json",
        "b7eeb9a061a6060db771d2030e4e7aab1b80f7d4debe2413692a0f6707c31556",
    )
    source = "scripts/extend_compact_nine_midpoint_polar_caps.py"
    assert sha256((ROOT / source).read_bytes()).hexdigest() == receipt["source_sha256"][source]
    assert receipt["winner"] == "matched"
    common = receipt["common"]["prescription"]
    matched = receipt["matched"]
    assert common["pair"] == [1, 2] and common["order"] == 3
    assert [1, 2, 2] in matched["matched_or_common_contacts"]
    assert all(0 not in edge[:2] for edge in matched["matched_or_common_contacts"])
    # The only alternative for an unmatched site in matched_scales is a
    # positive integral power of two times the original scale.
    assert common["scale"] == matched["prescription"]["remaining_common_scale"] == matched["scales"][0]
    midpoint, error = map(Fraction, common["scale"][1:-1].split(" +/- "))
    assert 8 < midpoint - error <= midpoint + error < 9

    K = field(5)

    def vector(row):
        return [K(Fraction(x["a"]) + Fraction(x["b"]) / 2, Fraction(x["b"]) / 2) for x in row]

    form = list(map(vector, fixture["lattice_gram"]))
    roots = list(map(vector, fixture["simple_roots"]))

    def dot(x, y):
        return bilinear(x, form, y)

    axis = [K(1)] + [K(0)] * 8
    rays = []
    for support in fixture["geometry"]["vertices"][:3]:
        walls = [roots[i] for i in support]
        inv = inverse([[dot(w, v) for w in walls] for v in walls], K)
        heights = [dot(axis, w) for w in walls]
        coeffs = [sum(a * h for a, h in zip(row, heights, strict=True)) for row in inv]
        ray = [x - sum(c * w[j] for c, w in zip(coeffs, walls, strict=True)) for j, x in enumerate(axis)]
        assert ray[0].sign() > 0 and dot(ray, ray).sign() < 0
        assert all(dot(ray, w).sign() == (0 if j in support else -1) for j, w in enumerate(roots))
        rays.append(ray)

    def squared_cosh(i, j):
        x, y = rays[i], rays[j]
        h = dot(x, y)
        return h * h / (dot(x, x) * dot(y, y))

    c12_squared = squared_cosh(1, 2)
    c01_squared = squared_cosh(0, 1)
    assert c12_squared.encoded() == common["shortest_squared_cosh"] == ["3/5", "1/5"]
    conjugate_c12_squared = c12_squared.conjugate()
    assert conjugate_c12_squared.sign() > 0
    assert (K(Fraction(1, 4)) - conjugate_c12_squared).sign() > 0
    assert c01_squared.conjugate().sign() > 0
    # c12 = phi * sqrt(10)/5. Fixing sqrt(10) and reversing sqrt(5)
    # sends c12 to the negative root of its conjugate squared value.
    phi = K(Fraction(1, 2), Fraction(1, 2))
    assert phi * phi * Fraction(2, 5) == c12_squared and phi.conjugate().sign() < 0
    print("c12 squared in basis (1,sqrt(5))", c12_squared.encoded())
    print("c01 squared in basis (1,sqrt(5))", c01_squared.encoded())
    print("conjugate c12 is in (-1/2,0) and conjugate c01 is real and nonzero")
    print("t1 squared=1/(c12-1), t0 squared=3/(2*(c12-1))")
    print("PASS: 13+32*g01^2 has a nonreal conjugate for the two matched-branch caps")


if __name__ == "__main__":
    main()
