"""Exact H3 and middle-opening comparisons for the perpendicular singleton slices."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import isqrt
import os
from pathlib import Path
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


GRID = 1 << 52
HALF = Q(1, 2)


def root(x):
    x = Q(x)
    n = isqrt(x*GRID**2 // 1)
    l, h = Q(n, GRID), Q(n+1, GRID)
    assert l**2 <= x < h**2
    return l, h


def first_failure(x, limit):
    """First nonpositive path determinant, with the path size increased by one."""
    n, d = x.numerator, x.denominator
    a, b = 0, 1
    for i in range(2, limit+1):
        a, b = b, 2*n*b-d*d*a
        if b <= 0:
            return i, b < 0
    return None


@lru_cache(None)
def cosine(m):
    lo, hi = 0, GRID
    while hi-lo > 1:
        x = (lo+hi)//2
        if first_failure(Q(x, GRID), m) is None:
            hi = x
        else:
            lo = x
    a, b = Q(lo, GRID), Q(hi, GRID)
    assert first_failure(a, m) and first_failure(b, m) is None
    return a, b


def strict_gap(l, h):
    assert 0 < l <= h < 1
    i, strict = first_failure(h, 4096)
    assert strict and first_failure(l, i-1) is None
    return dict(bounds=[l, h], gap=[i-1, i])


def verify(C, graph):
    assert (C[4][4], C[6][6], C[4][6]) == (4, 8, 4)
    retained = {j: C[j][j]-C[j][6]**2/8 for j in range(8) if j != 6}
    assert min(retained.values()) >= 2
    assert {j: (C[6][j], C[4][j], r/4) for j, r in retained.items() if r < 4} == {
         4: (4, 4, HALF), 5: (14, 8, Q(7, 8)), 7: (10, 6, Q(7, 8))}
    # On the five old nodes in the affine obstruction, G times w is e_6.
    w = {6: 2, 5: 2, 0: 2, 1: 1, 7: 1}
    assert all(w[i]-HALF*sum(w.get(j, 0) for j in graph[i]) == int(i == 6) for i in w)
    p, q = ((1+x)/2 for x in root(5))
    x, y = (1+t for t in root(2))
    assert Q(1) < p < q < 2 and x < y
    # H3 on n,W,N and W,n,T, respectively.
    delta = Q(3, 4)-(p/2)**2
    assert Q(3, 4) > (q/2)**2
    s = root(q+Q(1, 4))[1]
    high, low = HALF/s, HALF/(s+root(q)[1])
    cap = 1-Q(143, 200)
    assert high**2*(1-(q/2)**2) > delta*cap
    assert low**2 > delta*cap

    # At order five, the j=4 envelope increases up to a=1.
    assert 2*(p+Q(1, 4)) > q*q
    assert root(2*(q+Q(1, 4)))[1]*Q(5, 2) < 3*p
    # No attachment. At a=1 bound the convex function at both b=0,1.
    assert 8*(p+Q(1, 4)) > 4*q*q
    for b in (0, 1):
        assert root((q+Q(1, 4))*(7+b*b))[1] - b*HALF - 2*p < HALF

    def attached(j, m, upper, d0, d1):
        a = 1 if m is None else cosine(m)[upper]
        z = 2*a+C[6][j]/8
        assert C[4][j]/4-C[6][j]/8 == Q(1, 4)
        d, e = (d1, d0) if upper else (d0, d1)
        return (root((d+Q(1, 4))*(2*z*z-Q(1, 8)))[upper]
                - root(e+1)[1-upper]*(z+Q(1, 4)))

    five = []
    for j, split, target in [(5, 7, 3), (7, 5, 2)]:
        for a, b, gap in [(4, split, target), (split+1, None, target+1)]:
            row = strict_gap(attached(j, a, 0, p, q), attached(j, b, 1, p, q))
            assert row["gap"] == [gap, gap+1]
            five.append(dict(j=j, orders=[a, b], **row))

    # Reversed eight. The no-attachment test is symmetric in the endwalls.
    bare = []
    for a, b, gap in [(4, 5, 3), (6, 10, 4), (11, None, 5)]:
        l = (8*cosine(a)[0]**2-1)/(4*y)
        h = (8*(1 if b is None else cosine(b)[1])**2-1)/(4*x)
        assert cosine(gap)[1]**2 < l <= h < cosine(gap+1)[0]**2 < 1
        bare.append(dict(orders=[a, b], squared=[l, h], gap=[gap, gap+1]))
    assert 2*(x+Q(1, 4)) > y+1

    def at_four(m, b, upper):
        a = 1 if m is None else cosine(m)[upper]
        d, e = (y, x) if upper else (x, y)
        return (root((d+Q(1, 4))*(8*a*a+4*a+b*b))[upper]
                - b*HALF - root(e+1)[1-upper]*(2*a+1))

    assert at_four(None, HALF, 1) < 0 and at_four(6, 0, 1) < 0
    assert 0 < at_four(7, 0, 0) < at_four(None, 0, 1) < HALF
    eight, tails = [], {}
    for j in (5, 7):
        for m in range(4, 65):
            l, h = attached(j, m, 0, x, y), attached(j, m, 1, x, y)
            if l > 1:
                tails[j] = dict(first_order=m, v_lower=l)
                break
            eight.append(dict(j=j, order=m, **strict_gap(l, h)))
        assert j in tails  # Strict increase covers the entire remaining tail.
    return dict(six_dimensional_floor=1-cap, H3_determinant_upper=delta,
                singleton_height_lower={"5_3_3": high, "5_3_2": low},
                five_gaps=five, reversed_eight_bare=bare, reversed_eight_gaps=eight,
                reversed_eight_remaining_finite=tails)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions and --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import compact_axis_residual_budget as budget, conic, solver_gate as gate
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out.resolve()
    assert out.parent == ROOT / "results" and not out.exists()
    receipt = ROOT / "results/compact_rad6scope1_20261223.json"
    doc = ROOT / "research/global_formulation"
    sources = [Path(__file__), ROOT / "scripts/check_compact_axis_residual_budget.py", receipt,
               Path(budget.__file__), Path(gate.__file__), Path(conic.__file__)]
    sources.extend(doc / name for name in ("data.py", "compact_distances.py", "compact_e8_five_middle.md",
        "compact_e8_singleton_slices.md", "compact_e8_eight_middle.md", "compact_e8_two_end.md",
        "compact_e8_tip_residual_ratio.md", "compact_e8_five_closers.md", "compact_walls/projections.md",
        "compact_walls/diameter_walls.md", "compact_walls/joint_returns.md"))
    pins = {str(p.resolve().relative_to(ROOT)): gate.file_digest(p) for p in sources}
    r = json.loads(receipt.read_bytes())
    assert r["status"] == "PASS_BOUNDED_RESEARCH_CHECK" and r["command"][1:3] == ["--energy", "7150"]
    data = json.loads(r["stdout"])
    assert data["status"] == "FULL_FAMILY_COVERAGE" and len(data["covered"]) == data["cases"] == 684
    result = verify(budget.diagram_metric("E", 8), budget.data.graph("E", 8))
    assert all(gate.file_digest(ROOT / key) == value for key, value in pins.items())
    status = "EXACT_E8_PERPENDICULAR_FIVE_MIDDLE_AND_REVERSED_EIGHT"
    conic.write_json(out, dict(status=status, source_sha256=pins, excluded=["5_3_3"],
        dotted_middle_required=["5_3_2"], dotted_middle_excluded=False,
        scientific_model_changed=False, accepted_bounds_changed=False, **result))
    print(status, result["reversed_eight_remaining_finite"], flush=True)


if __name__ == "__main__":
    main()
