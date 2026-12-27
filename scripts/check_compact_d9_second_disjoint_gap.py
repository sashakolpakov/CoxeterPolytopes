"""Check the disjoint second-opening gap and both sides of the parallel contact."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path

from check_compact_d9_second_order_cutoff import digest, direction_cosine_squared, inherited_proof
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--midpoint", action="store_true", help="Bind the independent disjoint-wall midpoint proof")
    args = parser.parse_args()
    out = (ROOT / args.out).resolve()
    assert out.parent == ROOT / "results" and not out.exists()
    sources = inherited_proof("second_order_cutoff", "EXACT_D9_FINITE_SECOND_ORDER_AT_MOST_95_WITH_RADIUS_INPUT")
    for path in ("research/global_formulation/compact_d9_second_disjoint_gap.md",
                 "research/global_formulation/compact_d9_retained.md",
                 "scripts/check_compact_d9_second_disjoint_gap.py"):
        sources[path] = digest(path)

    endpoint = Q(101, 100)
    epsilon = Q(1, 512)
    assert endpoint**2 < Q(79, 60)
    for c, u in ((Q(1, 2), Q(1, 2)), (Q(1, 4), Q(7, 8))):
        assert 4*(endpoint+c)**2+u-1 < 9
    assert Q(177, 500)**2 > Q(1, 8)
    assert 6*epsilon < (Q(1, 2)-Q(177, 500))**2

    norm_floor = Q(291, 100)
    assert norm_floor**2 < Q(17, 2)
    perpendicular_squared = 6*epsilon/norm_floor**2
    thresholds = [(7, Q(642, 1000), Q(77, 100), Q(671, 1000)),
                  (9, Q(567, 1000), Q(83, 100), Q(598, 1000))]
    margins = {}
    for j, axial, perp, target in thresholds:
        assert direction_cosine_squared(j, Q(1)) < axial**2
        assert 1-direction_cosine_squared(j, endpoint) < perp**2
        margins[j] = (target-axial)**2-perp**2*perpendicular_squared
        assert target > axial and margins[j] > 0

    elementary_delta = epsilon**2/2
    assert elementary_delta == Q(1, 524288) and 1+elementary_delta < endpoint
    # Monotonicity of cosine and its alternating Taylor bound at 3/95.
    angle_lower = Q(3, 95)
    assert angle_lower**2/2-angle_lower**4/24 > Q(1, 2048)
    result = dict(status="EXACT_D9_SECOND_DISJOINT_GAP_DIAMETER_ONLY", finite_contact_gap_lower=Q(1, 2048),
                  disjoint_contact_gap_lower=elementary_delta, sufficient_sum_of_wall_heights=epsilon,
                  pure_disjoint_contact_square_lower=Q(79, 60), squared_direction_margins=margins,
                  geometry_review_pending=True, source_sha256=sources, accepted_bounds_changed=False)
    if args.midpoint:
        name = "results/compact_disjoint_wall_midpoint_20261226.json"
        log = "results/compact_disjoint_wall_midpoint_run_20261226.json"
        checker = "scripts/check_compact_disjoint_wall_midpoint.py"
        midpoint = json.loads((ROOT / name).read_text())
        run = json.loads((ROOT / log).read_text())
        assert midpoint["status"] == "EXACT_DISJOINT_WALL_MIDPOINT_BOUNDS"
        assert run["status"] == "PASS_BOUNDED_RESEARCH_CHECK" and run["command"][0] == checker
        assert name in run["command"] and run["checker_sha256"] == digest(checker)
        pins = midpoint["source_sha256"]
        for source in ("research/global_formulation/compact_disjoint_wall_midpoint.md",
                       "research/global_formulation/compact_disjoint_wall_midpoint.py"):
            assert pins[source] == digest(source)
        sources.update({name: digest(name), log: digest(log), checker: digest(checker), **pins})
        assert all(digest(path) == expected for path, expected in sources.items())
        slope = Q(midpoint["constants"]["height_slope"])
        assert slope == 51 and epsilon/slope == Q(1, 26112) and 1+epsilon/slope < endpoint
        low, high = Q(2357, 10000), Q(943, 4000)
        assert low < high and 2*low**2*(3+2*epsilon/slope)**2 > 1
        assert 2*high**2*(3-2*Q(1, 2048))**2 < 1
        # The finite gamma >= 1/sqrt(2) > 7/10 is the smallest possible on a fork.
        assert Q(7, 10)**2 < Q(1, 2) and 32*low**2*(Q(7, 10)+Q(1, 4))**2 > 1
        for path in ("research/global_formulation/compact_d9_second_secant_gap.md",
                     "research/global_formulation/compact_d9_ridge_marginals.md"):
            sources[path] = digest(path)
        result.update(status="EXACT_D9_SECOND_DISJOINT_GAP_WITH_MIDPOINT_BOUND", midpoint_height_slope=slope,
                      disjoint_contact_gap_lower=epsilon/slope, elementary_disjoint_contact_gap_lower=elementary_delta,
                      empty_tilted_secant_interval=[low, high],
                      tilted_secant_row={"mass": low*high, "sech_length": -low-high, "sech_squared": 1})
    with out.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")
    print(result["status"], "disjoint gap >", result["disjoint_contact_gap_lower"], flush=True)


if __name__ == "__main__":
    main()
