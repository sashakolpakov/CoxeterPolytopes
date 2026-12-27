"""Exclude every finite middle opening for a pure order-eight long tip at high y9."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


GRID = 1 << 32


def root(x):
    """Closed rational enclosure of a nonnegative square root."""
    q = Q(x)
    n = isqrt(q.numerator*GRID**2 // q.denominator)
    lo, hi = Q(n, GRID), Q(n+1, GRID)
    assert lo**2 <= q < hi**2
    return lo, hi


def cosine(m):
    """The spectral radius of the (m-1)-node path with edge weights 1/2."""
    def above(x):
        prev, cur = Q(0), Q(1)
        for _ in range(m-1):
            prev, cur = cur, 2*x*cur-prev
            if cur <= 0:
                return False
        return True

    lo, hi = 0, GRID
    while hi-lo > 1:
        mid = (lo+hi)//2
        if above(Q(mid, GRID)):
            hi = mid
        else:
            lo = mid
    l, h = Q(lo, GRID), Q(hi, GRID)
    assert not above(l) and above(h)
    return l, h


def verify(C):
    assert C[4][4] == 4 and C[6][6] == 8 and C[4][6] == 4
    D = {j: C[j][j]-C[j][6]**2/8 for j in range(8) if j != 6}
    attachments = {j: (C[6][j], C[4][j], d/4) for j, d in D.items() if d < 4}
    assert attachments == {4: (4, 4, Q(1, 2)), 5: (14, 8, Q(7, 8)), 7: (10, 6, Q(7, 8))}
    assert min(D.values()) >= 2  # No retained double bond.
    k0, k1 = (2+x for x in root(2))
    assert (k1-1)*(Q(16384, 15155)**2-1) < Q(1, 2)
    c = {m: cosine(m) for m in (3, 4, 5, 6, 10, 11, 12, 13)}
    # j=4. Even P=A would give a negative contact with the long-tip closer.
    assert 2*(k1-1)*Q(5, 2)**2 < 9*k0
    assert 2*(k0-1) > k1  # Positive slope in the increasing upper envelope.

    def span(j, m, upper):
        a = Q(1) if m is None else c[m][upper]
        if j is None:
            return (8*a*a-1)/(4*((k0 if upper else k1)-1))
        z = 2*a + attachments[j][0]/8
        assert C[4][j]/4-C[6][j]/8 == Q(1, 4)
        return (root(((k1 if upper else k0)-1)*(2*z*z-Q(1, 8)))[upper]
                - root(k0 if upper else k1)[1-upper]*(z+Q(1, 4)))

    # Each adjacent pair bounds a gap in the contact spectrum. None as upper
    # order includes the closed a=1 limit and therefore the whole finite tail.
    ranges = {None: [(4, 5, 3), (6, 10, 4), (11, None, 5)],
              5: [(4, 5, 3), (6, 12, 4), (13, None, 5)],
              7: [(4, 4, 2), (5, None, 3)]}
    c[2] = (Q(0), Q(0))
    gaps = []
    for j, parts in ranges.items():
        start = 4
        power = 2 if j is None else 1
        for low, high, gap in parts:
            assert low == start and (high is None or high >= low)
            start = None if high is None else high+1
            left, right = span(j, low, 0), span(j, high, 1)
            assert c[gap][1]**power < left <= right < c[gap+1][0]**power < 1
            gaps.append(dict(attachment=j, orders=[low, high], gap=[gap, gap+1],
                             quantity="t_squared" if j is None else "v", bounds=[left, right]))
        assert start is None
    return dict(attachments=attachments, retained_inverse_diagonals=D,
                k_bounds=[k0, k1], cosine_bounds=c, attachment_4_negative=True, gaps=gaps)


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
    doc = ROOT / "research/global_formulation"
    sources = [Path(__file__), ROOT / "scripts/check_compact_axis_residual_budget.py",
               Path(budget.__file__), Path(gate.__file__), Path(conic.__file__)]
    sources.extend(doc / name for name in ("data.py", "compact_distances.py", "compact_e8_eight_middle.md",
        "compact_e8_two_end.md", "compact_e8_tip_residual_ratio.md", "compact_height_certificates.md",
        "compact_walls/e8_singleton_length.md", "compact_walls/joint_returns.md"))
    pins = {str(p.resolve().relative_to(ROOT)): gate.file_digest(p) for p in sources}
    result = verify(budget.diagram_metric("E", 8))
    assert all(gate.file_digest(ROOT / key) == value for key, value in pins.items())
    status = "EXACT_E8_PURE_EIGHT_FINITE_MIDDLE_EXCLUSION"
    conic.write_json(out, dict(status=status, source_sha256=pins, y9_min=Q(15155, 16384),
        dotted_middle_excluded=False, scientific_model_changed=False, accepted_bounds_changed=False,
        **result))
    print(status, flush=True)


if __name__ == "__main__":
    main()
