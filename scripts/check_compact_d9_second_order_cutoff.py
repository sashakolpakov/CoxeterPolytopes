"""Verify the high-order long-tip second-edge contradiction against the D4 link."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path

from solve_compact_distance_lp import ROOT, inherited_lock


def digest(name):
    return sha256((ROOT / name).read_bytes()).hexdigest()


def inherited_proof(name, expected_status):
    report = f"results/compact_d9_{name}_20261226.json"
    run = f"results/compact_d9_{name}_run_20261226.json"
    checker = f"scripts/check_compact_d9_{name}.py"
    result = json.loads((ROOT / report).read_text())
    ledger = json.loads((ROOT / run).read_text())
    assert result["status"] == expected_status and ledger["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert ledger["command"] == [checker, "--out", report] and ledger["checker_sha256"] == digest(checker)
    assert all(digest(p) == h for p, h in result["source_sha256"].items())
    return {report: digest(report), run: digest(run), **result["source_sha256"]}


def direction_cosine_squared(j, gamma):
    return (4*gamma+3)**2 / (j*(8*gamma**2+4*gamma+5))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = (ROOT / parser.parse_args().out).resolve()
    assert out.parent == ROOT / "results" and not out.exists()

    sources = inherited_proof("second_bond_gap", "EXACT_D9_HIGH_SECOND_BOND_CUTOFF_CONSTANTS_VERIFIED")
    sources.update(inherited_proof("third_edge_cap", "D9_THIRD_AXIS_UNIFORM_SEPARATION_AND_EDGE_LENGTH_CAP"))
    for path in ("research/global_formulation/compact_d9_second_order_cutoff.md",
                 "scripts/check_compact_d9_second_order_cutoff.py"):
        sources[path] = digest(path)

    pi_bound = Q(22, 7)
    gamma_lower = Q(999, 1000)
    h_lower = Q(291, 100)
    assert 1 - (pi_bound/96)**2/2 > gamma_lower
    assert h_lower**2 < 4*gamma_lower**2 + 4*gamma_lower + Q(1, 2)
    assert 14-16*gamma_lower < 0 and (2*Q(13, 8)-1)**2 > 5
    assert 1+6*Q(13, 8) < Q(82, 25)**2
    assert (Q(13, 8)*(pi_bound/96)**2) < h_lower and pi_bound/1600 < h_lower

    tangent_error_squared = {
        "with_7D_radius_m96": (Q(82, 25)*pi_bound/(96*h_lower))**2,
        "elementary_projection_m1600": ((pi_bound/1600)**2 + 6*pi_bound/1600)/h_lower**2,
    }
    margins = {}
    for j, axial, perp, target in [(7, Q(642, 1000), Q(77, 100), Q(671, 1000)),
                                   (9, Q(567, 1000), Q(83, 100), Q(598, 1000))]:
        assert direction_cosine_squared(j, gamma_lower) < axial**2
        assert 1-direction_cosine_squared(j, Q(1)) < perp**2
        assert target > axial
        margins[j] = {name: (target-axial)**2-perp**2*err2
                      for name, err2 in tangent_error_squared.items()}
        assert all(value > 0 for value in margins[j].values())
    assert Q(2449, 1000)**2 < 6 and Q(2645, 1000)**2 < 7 < Q(2646, 1000)**2
    assert Q(1415, 1000)**2 > 2
    assert Q(2449, 3646) > Q(671, 1000) and Q(2645, 4415) > Q(598, 1000)

    result = dict(status="EXACT_D9_FINITE_SECOND_ORDER_AT_MOST_95_WITH_RADIUS_INPUT",
                  first_excluded_long_order=96, first_excluded_fork_order=71,
                  first_excluded_finite_order=96, fallback_first_excluded_finite_order=1600,
                  squares_of_direction_error_bounds=tangent_error_squared,
                  squared_comparison_margins=margins, forced_triangles=[[5, 6], [6, 7], [6, 8]],
                  geometry_review_pending=True, source_sha256=sources, accepted_bounds_changed=False)
    with out.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")
    print(result["status"], flush=True)


if __name__ == "__main__":
    main()
