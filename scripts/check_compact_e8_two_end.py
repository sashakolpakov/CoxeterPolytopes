"""Check two-end comparisons on the perpendicular singleton edge of the compact H8 example."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
import os
from pathlib import Path

from check_arithmetic_dn_opposed_fork_models_20261019 import bilinear, field, inverse
from check_compact_vinberg_gale import kernel
from solve_compact_distance_lp import ROOT, inherited_lock


def inspect(path):
    Q = field(5)
    raw = json.loads(path.read_bytes())
    vertices = list(map(frozenset, raw["geometry"]["vertices"]))
    G = [[Q(Fraction(x["a"])/2+Fraction(x["b"])/4, Fraction(x["b"])/4) for x in row]
         for row in raw["wall_gram"]]
    assert all(G[i][i] == 1 for i in range(len(G)))
    left, right = 11, 12
    K = sorted(vertices[left] & vertices[right])
    n, = vertices[left]-set(K)
    v, = vertices[right]-set(K)
    assert len(K) == 7 and all(G[n][j] == G[v][j] == 0 for j in K)
    h = -G[n][v]
    assert (h-1).sign() > 0
    basis = K+[n, v]
    ambient = [[G[i][j] for j in basis] for i in basis]
    ray_cache = {}

    def ray(idx):
        if idx not in ray_cache:
            incidence = [[G[i][j] for j in basis] for i in sorted(vertices[idx])]
            x, = kernel(incidence, len(basis), Q)
            products = [sum(G[i][j]*a for j, a in zip(basis, x, strict=True)) for i in range(len(G))]
            trial = next(q for q in products if q != 0)
            if trial.sign() > 0:
                x, products = [-a for a in x], [-a for a in products]
            assert all(q.sign() == (0 if i in vertices[idx] else -1) for i, q in enumerate(products))
            assert bilinear(x, ambient, x).sign() < 0
            ray_cache[idx] = x
        return ray_cache[idx]

    def sech2(i, j):
        x, y = ray(i), ray(j)
        xy = bilinear(x, ambient, y)
        assert xy.sign() < 0
        return bilinear(x, ambient, x)*bilinear(y, ambient, y)/(xy*xy)

    def opposite(idx, j):
        keep = vertices[idx]-{j}
        other, = [k for k, walls in enumerate(vertices) if k != idx and keep <= walls]
        wall, = vertices[other]-keep
        return other, wall

    def contacts(indices, w):
        return [-G[i][w] for i in indices]

    outside = [i for i in range(len(G)) if i not in basis]
    C = inverse([[G[i][j] for j in K] for i in K], Q)
    for u, w in combinations_with_replacement(outside, 2):
        P = bilinear(contacts(K, u), C, contacts(K, w))
        b, c = -G[n][u], -G[v][u]
        bb, cc = -G[n][w], -G[v][w]
        assert (P-G[u][w])*(h*h-1) == b*bb+c*cc+h*(b*cc+c*bb)
        assert (P-G[u][w]).sign() > 0
    y2 = sech2(left, right)
    assert y2*h*h == 1
    records = []
    for j in K:
        l, u = opposite(left, j)
        r, w = opposite(right, j)
        t2, s2 = 1-sech2(left, l), 1-sech2(right, r)
        assert t2.sign() > 0 and s2.sign() > 0
        R = [k for k in K if k != j]
        inv = inverse([[G[i][k] for k in R] for i in R], Q)
        for idx in (u, w):
            beta = contacts(R, idx)
            residual = 1-bilinear(beta, inv, beta)
            assert residual.sign() > 0
            if u == w:
                assert (residual-Q(Fraction(1, 4))).sign() > 0
                assert (residual-G[idx][n]*G[idx][n]).sign() > 0
                assert (residual-G[idx][v]*G[idx][v]).sign() > 0
        margin = t2*s2-y2
        if u != w:
            assert margin.sign() >= 0 and (t2-y2).sign() > 0 and (s2-y2).sign() > 0
        records.append(dict(axis=j, left_opposite=u, right_opposite=w, same=(u == w),
                            left_tanh_squared=t2.encoded(), right_tanh_squared=s2.encoded(),
                            squared_product_minus_sech_squared=margin.encoded()))
    distinct = [row for row in records if not row["same"]]
    assert len(distinct) == 1 and distinct[0]["axis"] == 4
    assert distinct[0]["squared_product_minus_sech_squared"] == ["0", "0"]

    # Unit-Gram E8 with the long tip l=0 and its neighbor s=1.
    diagram = [[Q(int(i == j)) for j in range(8)] for i in range(8)]
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 7)):
        diagram[i][j] = diagram[j][i] = Q(Fraction(-1, 2))
    E = inverse(diagram, Q)
    assert (E[0][0], E[0][1], E[1][1]) == (4, 6, 12)
    P = inverse([row[1:] for row in diagram[1:]], Q)
    assert P[0][0] == 3
    assert Fraction(3, 4) < Fraction(12, 13)**2 < Fraction(15155, 16384)**2
    assert Fraction(5, 2)*(Fraction(16384, 15155)**2-1) < Fraction(1, 2)
    # Each coefficient of the gap at an actual finite attached pair is nonnegative
    # by the monotonicity proof in the bound note. Check its limiting equality.
    a = Q(Fraction(7, 2))
    assert (a*a+Q(Fraction(3, 4)))*Fraction(12, 13) == a*a-Q(Fraction(1, 4))
    phi = Q(Fraction(1, 2), Fraction(1, 2))
    c5sq = (phi/2)*(phi/2)
    assert 4*c5sq == Q(Fraction(3, 2), Fraction(1, 2))
    assert (c5sq/(12+c5sq)-Q(Fraction(1, 49))).sign() > 0
    assert (c5sq-Q(Fraction(25, 48))).sign() > 0 and Fraction(13, 12) < Fraction(7, 6)
    return dict(vertices=[left, right], end_walls=[n, v], retained=K, sech_squared=y2.encoded(),
                checked_rapidity_pairs=len(outside)*(len(outside)+1)//2,
                axes=records, shared=len(records)-len(distinct), distinct=len(distinct),
                distinct_equality_axis=4, e8_inverse_entries=[4, 6, 12], e7_inverse_diagonal=3,
                mixed_finite_limit_sech="12/13", pure_finite_limit_sech_squared="3/4")


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    path = (ROOT/parser.parse_args().output).resolve()
    if not path.is_relative_to(ROOT/"results") or path.exists():
        raise ValueError("Use a fresh results file")
    example = ROOT/"data/known_examples/bugaenko_compact_h8.json"
    sources = [
        example, Path(__file__).resolve(),
        ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        ROOT/"scripts/check_compact_vinberg_gale.py", ROOT/"scripts/check_compact_wall_example.py",
        ROOT/"scripts/solve_compact_distance_lp.py",
        ROOT/"research/global_formulation/compact_e8_two_end.md",
        ROOT/"research/global_formulation/compact_e8_opening_rows.md",
        ROOT/"research/global_formulation/compact_e8_first_masks.md",
        ROOT/"research/global_formulation/compact_walls/joint_returns.md",
    ]

    def hashes():
        return {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in sources}
    pins = hashes()
    assert pins[str(example.relative_to(ROOT))] == "c17ac49e443918e61e541c9de35c7f29da9120e22bd9883678cc8091a2f4fc5c"
    result = inspect(example)
    assert pins == hashes()
    record = dict(status="EXACT_TWO_END_EDGE_CONTROL", model=result, source_bindings=pins,
                  accepted_bounds_changed=False)
    with path.open("x") as out:
        json.dump(record, out, indent=2)
        out.write("\n")
    print(record["status"], "shared", result["shared"], "distinct", result["distinct"], flush=True)


if __name__ == "__main__":
    main()
