"""Rational inequalities bounding the finite long-tip order at E8+A1."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from check_compact_e8_eight_middle import ROOT, cosine, inherited_lock, root


def verify(C):
    assert (C[4][4], C[6][6], C[4][6]) == (4, 8, 4)
    retained = {j: C[j][j]-C[j][6]**2/8 for j in range(8) if j != 6}
    assert min(retained.values()) >= 2
    assert {j: (C[6][j], C[4][j], r/4) for j, r in retained.items() if r < 4} == {
        4: (4, 4, Q(1, 2)), 5: (14, 8, Q(7, 8)), 7: (10, 6, Q(7, 8))}
    pi, c = Q(22, 7), Q("1.145")
    assert root(2)[1]/(root(5)[0]-1) < c
    cos = {i: cosine(i) for i in (4, 5, 6, 9, 10)}
    half = Q(1, 2)

    def error(m, h):
        return pi/m * root(1+2*h*c)[1]

    bounds = {}
    for name, m, attached, g in (("attached", 24, True, cos[5][0]),
                                  ("pure", 29, False, half)):
        a = 1-(pi/m)**2/2
        lo = (2*a+Q("1.5"))**2-Q(".25") if attached else 4*a*a-1
        hi = 12 if attached else 3
        lower = g/(root(1+g*g/lo)[1]+1)
        upper = error(m, root(hi)[1])
        assert 0 < lo < hi and lower > upper
        bounds[name] = dict(last_order=m-1, lower=lower, upper=upper)

    cap = Q(".3163")
    assert root(Q(1, 10))[1] < cap
    for name, m, b, h, f in (("singleton_four", 63, cos[4][0], root(Q("3.5"))[1], cap),
                            ("singleton_from_five", 27, cos[5][0], Q(2), Q(".263"))):
        assert (1-b*b)/5 < f*f
        upper = error(m, h)
        assert b-h*f > upper
        bounds[name] = dict(last_order=m-1, lower=b-h*f, upper=upper)

    # Only a simple bond to the singleton can remain.
    g, h, H, eps = Q(".9995"), Q("1.8"), Q("1.803"), Q(".0715")
    s = pi/100
    assert 1-s*s/2 > g and h*h < 4*g*g-Q(".75") < Q("3.25") < H*H
    assert error(100, H) < eps and (half-eps)/H > Q(".237")
    rt = Q("1.415")
    assert rt*rt > 2
    c4, c5 = cos[4][0], cos[5][0]
    assert 8*c5*c5-1 > 4
    assert 2*(2*c4+Q("1.25"))**2-Q(".125") > 9
    assert 8*c4*c4+4*c4 > Q("2.6")**2
    assert rt/4 < Q(".354") and Q(".354")+Q(".25")/(4*Q(".354")) < Q(".54")
    assert half+rt/(16*3) < Q(".54")
    assert Q(".75")+rt/(4*Q("2.6")) < Q(".90")

    def factor(k, l):
        return root(1/(l*l)+2*k/h+(s*k/h)**2)[1]

    assert (1+Q(".90"))/(h-rt) < 5
    assert Q(".42")*H+eps*factor(5, Q(1)) < 1
    assert (1+Q(".54")/c4)/(h-rt) < Q("4.6")
    assert cap*H/c4+eps*factor(Q("4.6"), c4) < 1
    # v=1/2, b_T >= c4 with no E8 attachment.
    assert (half+Q(".54"))/(h-rt) < Q("2.71")
    upper = H*(cap-c4*Q(".237")) + eps*root(
        1+Q("2.71")/h+(s*Q("2.71")/h)**2)[1]
    assert upper < half

    # Uniform lower bounds for the middle contact in the two remaining shapes.
    z = 2*c4+Q("1.25")
    assert h*root(2*z*z-Q(".125"))[0]-2*(z+Q(".25")) > half
    assert root(4*g*g-1)[0]*root(8*c5*c5-1)[0] > 4*cos[5][1]
    assert H*root(8*cos[5][1]**2-1)[1]-4*g*c5 < half
    assert h*root(8*cos[6][0]**2-1)[0]-4*cos[6][1] > half
    assert 4*g/H > 2  # The j=4 contact increases in gamma.
    gaps = []
    for b, i in ((Q(0), 4), (half, 9)):
        a, A = cos[i][1], cos[i+1][0]
        upper = (root(Q("3.25")*(8*a*a+4*a+b*b))[1]-b/2-2*(2*a+1))
        lower = (root((4*g*g-Q(".75"))*(8*A*A+4*A+b*b))[0]-b/2-2*g*(2*A+1))
        assert upper < 0 < lower
        gaps.append(dict(singleton=b, between=[i, i+1], left_upper=upper, right_lower=lower))
    return dict(branch_bounds=bounds, cosine_bounds=cos, ridge_error_upper=eps,
                attachment_four_gaps=gaps, simple_singleton_last_order=99)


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
    receipt = ROOT / "results/compact_vertex_ridge2_20261226.json"
    prior = json.loads(receipt.read_bytes())
    assert prior["status"] == "EXACT_VERTEX_RIDGE_CHECK"
    doc = ROOT / "research/global_formulation"
    sources = [Path(__file__), ROOT / "scripts/check_compact_axis_residual_budget.py", receipt,
               ROOT / "scripts/check_compact_e8_eight_middle.py",
               Path(budget.__file__), Path(gate.__file__), Path(conic.__file__)]
    sources.extend(doc / name for name in ("data.py", "compact_distances.py", "compact_e8_long_order_cap.md",
        "compact_e8_first_masks.md", "compact_e8_two_end.md", "compact_e8_eight_middle.md",
        "compact_e8_tip_residual_ratio.md", "compact_e8_five_closers.md", "compact_vertex_ridge.md",
        "compact_walls/diameter_walls.md", "compact_walls/joint_returns.md"))
    pins = dict(prior["source_sha256"])
    for p in sources:
        key = str(p.resolve().relative_to(ROOT))
        pins.setdefault(key, gate.file_digest(p))
    assert all(gate.file_digest(ROOT / key) == value for key, value in pins.items())
    result = verify(budget.diagram_metric("E", 8))
    assert all(gate.file_digest(ROOT / key) == value for key, value in pins.items())
    status = "EXACT_E8_LONG_FINITE_ORDER_CAP"
    conic.write_json(out, dict(status=status, source_sha256=pins, finite_max_order=99,
        disjoint_long_excluded=False, scientific_model_changed=False, accepted_bounds_changed=False,
        **result))
    print(status, 99, flush=True)


if __name__ == "__main__":
    main()
