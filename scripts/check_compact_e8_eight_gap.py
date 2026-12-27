"""Check the E8 projection gap outside the pure order-eight long-tip wall."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_e8_eight_middle import ROOT, cosine, inherited_lock, root, verify as middle


def verify(C):
    # Recheck the no-attachment finite-order gaps of the middle calculation.
    finite = middle(C)
    d0, d1 = (x-1 for x in finite["k_bounds"])
    k0, k1 = d0+1, d1+1
    M = Q(10657, 1000)
    r = Q(781, 1000)
    assert 1+4*d1 < M and (d1+Q(1, 4))/k0 < r
    diag = [C[i][i] for i in range(8)]
    row = list(C[4])
    assert diag == [60, 40, 24, 12, 4, 28, 8, 16]
    assert row == [12, 10, 8, 6, 4, 8, 4, 6]
    assert min(C[i][j] for i in range(8) for j in range(i)
               if 4 not in (i, j)) >= 8
    assert (8+12+2*8)/Q(4)+2 > M
    assert 24/Q(4)+2+8*root(Q(1, 2))[0] > M
    # The component off 4 is 3, 6, or 7.
    assert Q(3, 4)*M > r*(M-1)
    assert max((diag[i]-row[i]**2/4)/4 for i in (3, 6, 7)) == Q(7, 4)
    assert 2+2+4*root(Q(1, 2))[0] > 6
    assert (1-r)*6+r > Q(7, 4)
    assert 1+12/Q(2)+6*root(Q(1, 2))[0] > M
    z = Q(88, 100)
    assert (1+2*z)**2+4*z*z > M
    assert (1-r)*(1+2*z)**2 > r*(4*z*z-1)
    c = {m: cosine(m) for m in (3, 4, 5, 6, 7, 8, 9, 22, 23)}
    assert 16*c[6][0]**2 > M
    sept = {}
    for m, gap in [(4, 5), (5, 22)]:
        lo = (16*c[m][0]**2-1)/(4*d1)
        hi = (16*c[m][1]**2-1)/(4*d0)
        assert c[gap][1]**2 < lo <= hi < c[gap+1][0]**2
        sept[m] = [lo, hi]
    assert c[5][1]**2 < 7/(4*d1)
    assert 2*d0 > k1  # Both sixth-node contact functions increase.

    def contact(m, end, high):
        t = 1 if m is None else c[m][high]
        d, e = (d1, d0) if high else (d0, d1)
        return (2*root(d*(d+end))[high]*t
                - root((1+e)*(1+4*e*t*t)/2)[1-high])

    gaps = []
    for end, split, first in [(Q(0), 8, 2), (Q(1, 4), 7, 3)]:
        for a, b, gap in [(6, split, first), (split+1, None, first+1)]:
            lo, hi = contact(a, end, 0), contact(b, end, 1)
            assert (0 if gap == 2 else c[gap][1]) < lo <= hi < c[gap+1][0]
            gaps.append(dict(end=end, orders=[a, b], gap=[gap, gap+1], bounds=[lo, hi]))
    return dict(diagonal=diag, row4=row, coefficient_upper=r, J_threshold_upper=M,
                middle_finite_gaps=finite["gaps"][:3], node7_squared_bounds=sept,
                middle_dotted_gaps=gaps, cosine_bounds=c)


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
               ROOT / "scripts/check_compact_e8_eight_middle.py",
               Path(budget.__file__), Path(gate.__file__), Path(conic.__file__)]
    sources.extend(doc / name for name in ("data.py", "compact_distances.py", "compact_e8_eight_gap.md",
        "compact_e8_eight_middle.md", "compact_e8_two_end.md", "compact_height_certificates.md",
        "compact_walls/e8_singleton_length.md", "compact_walls/joint_returns.md"))
    pins = {str(p.resolve().relative_to(ROOT)): gate.file_digest(p) for p in sources}
    result = verify(budget.diagram_metric("E", 8))
    assert all(gate.file_digest(ROOT / key) == value for key, value in pins.items())
    status = "EXACT_E8_PURE_EIGHT_EXTERIOR_PROJECTION_GAP"
    conic.write_json(out, dict(status=status, source_sha256=pins, y9_min=Q(15155, 16384),
        dotted_middle_excluded=False, scientific_model_changed=False, accepted_bounds_changed=False,
        **result))
    print(status, flush=True)


if __name__ == "__main__":
    main()
