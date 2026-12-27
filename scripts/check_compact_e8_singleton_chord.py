"""Exact E8 tip and hub comparisons on a short singleton edge."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from check_compact_e8_eight_middle import ROOT, cosine, inherited_lock, root


def verify(C, graph):
    rt2 = root(2)[1]
    rt5 = root(5)[1]
    assert set(graph[0]) == {1, 5, 7} and 5 not in graph[1]
    assert list(C[0]) == [60, 48, 36, 24, 12, 40, 20, 30]
    assert [C[i][i] for i in range(8)] == [60, 40, 24, 12, 4, 28, 8, 16]
    diag = {i: [C[j][j]-C[i][j]**2/C[i][i] for j in range(8) if j != i]
            for i in (0, 4, 6, 7)}
    assert diag[0] == [Q(8, 5), Q(12, 5), Q(12, 5), Q(8, 5), Q(4, 3), Q(4, 3), 1]
    assert [min(diag[i])/4 for i in (4, 6, 7)] == [Q(3, 4), Q(1, 2), Q(7, 16)]

    def norm_upper(weights):
        ids = (4, 6, 7, 0)
        return root(sum(x*y*root(C[i][j]**2/(C[i][i]*C[j][j]))[1]
                        for i, x in zip(ids, weights) for j, y in zip(ids, weights)))[1]

    def parameters(s):
        a = root(1-s*s)[0]
        v = s/a
        return a, v

    def tip_bound(s, factor):
        a, v = parameters(s)
        pure = (1-Q(".84")*v/a)/root(1+4*v*v)[1]
        z = factor*v
        other = root(1+z*z)[0]-z/a
        return min(pure, other)

    a, v = parameters(Q(".09"))
    trip = Q(".909")
    assert tip_bound(Q(".09"), 1) > trip
    pair = norm_upper([Q(1), Q(1)])
    tri = norm_upper([Q(".4"), Q(".2"), Q(".4")])
    assert pair-trip < Q(".939")
    assert tri < Q(".9245") < Q(".6")*trip+Q(".4")*Q(".948")
    assert tip_bound(Q(".08"), 1) > Q(".9205")
    assert tip_bound(Q(".08"), rt5/2) > Q(".9139")
    hub = norm_upper([Q(".48"), Q(".36"), Q(".025"), Q(".21")])
    assert hub < Q(".84")*Q(".9205")+Q(".025")*Q(".9139")+Q(".21")*Q(".942")

    chord = (1+a)/2-root((1/a-1)/2+(1-a)**2/4)[1]
    assert chord > Q(".952")
    # B=0, two positive contacts or at least one multiple bond.
    assert Q(".3163")**2 > Q(1, 10)
    two = (1-Q(".42")*v/a)/root(1+v*v)[1]
    multiple = (1-Q(".3163")*rt2*v/a)/root(1+2*v*v)[1]
    assert two > Q(".957") and multiple > Q(".951")
    # B>0, use the other point of the edge with a large singleton contact.
    assert 1-rt5*v/(4*a) > Q(".948")
    a8, v8 = parameters(Q(".08"))
    assert 1-rt2*v8/(2*a8) > Q(".942")

    def projection(s):
        return 1+(1-s*s)/(4*s*s)
    lo, hi = projection(Q(".08")), projection(Q(".077"))
    assert projection(Q(".09")) > 4
    assert lo == Q("39.8125") and hi < 43
    c4, c5, c6 = (cosine(m) for m in (4, 5, 6))
    assert 60*c5[1]**2 < lo < 43 < 60*c6[0]**2
    assert 60*c5[0]**2+12*c5[0] > 43
    assert 30+30*c4[0] > 43
    assert Q(8, 5)/2 > Q(3, 4) and Q(4, 3)*c5[0]**2 > Q(3, 4)
    assert 15+14+40*c4[0] > 43
    assert 15+4+20*c4[1] < lo
    assert 15+8+30*c4[0] > 43
    return dict(retained_diagonals=diag, pair_norm_upper=pair, tip_norm_upper=tri,
                hub_norm_upper=hub, distinct_chord_lower=chord, two_positive_pure_lower=two,
                multiple_pure_lower=multiple, hub_projection_interval=[lo, hi])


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
    sources.extend(doc / name for name in ("data.py", "compact_distances.py", "compact_e8_singleton_chord.md",
        "compact_e8_two_end.md", "compact_e8_tip_residual_ratio.md", "compact_d9_four_chord.md",
        "compact_tip_lengths.md", "compact_surviving_openings.md", "compact_diameter_pair.md",
        "compact_walls/diameter_walls.md", "compact_walls/joint_returns.md"))
    pins = {str(p.resolve().relative_to(ROOT)): gate.file_digest(p) for p in sources}
    result = verify(budget.diagram_metric("E", 8), budget.data.graph("E", 8))
    assert all(gate.file_digest(ROOT / key) == value for key, value in pins.items())
    status = "EXACT_E8_SINGLETON_CHORD_BOUNDS"
    conic.write_json(out, dict(status=status, source_sha256=pins, strict_tanh_lower=Q(".08"),
        common_tip_simple_contact_through=Q(".09"), finite_long_strict_tanh_lower=Q(".09"),
        scientific_model_changed=False,
        accepted_bounds_changed=False, **result))
    print(status, flush=True)


if __name__ == "__main__":
    main()
