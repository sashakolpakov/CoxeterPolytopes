"""Check the second-edge bond cutoffs and bind the inherited seven-dimensional audit."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path

from solve_compact_distance_lp import ROOT, inherited_lock


def digest(name):
    return sha256((ROOT / name).read_bytes()).hexdigest()


def radius_evidence():
    name = "results/compact_rad7scope1_20261223.json"
    assert digest(name) == "428c51dd5dceef6b03f4c72f717d15a3ef1ae1f71568fb85e88e7064fadd90b2"
    saved = json.loads((ROOT / name).read_text())
    assert saved["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    coverage = json.loads(saved["stdout"])
    assert coverage["status"] == "FULL_FAMILY_COVERAGE" and coverage["dimension"] == 7
    assert coverage["energy_per_10000"] == 8000 and coverage["cases"] == len(coverage["covered"]) == 486
    assert coverage["uncovered"] == [] and coverage["unattempted"] == [] and len(coverage["ledgers"]) == 6
    sources = {name: digest(name), **coverage["ledgers"], coverage["archive"]: coverage["archive_sha256"],
               "scripts/check_compact_radius7.py": saved["checker_sha256"],
               "scripts/check_compact_wall_scope.py": coverage["scope_checker_sha256"]}
    assert all(digest(path) == expected for path, expected in sources.items())
    return sources


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = (ROOT / parser.parse_args().out).resolve()
    assert out.parent == ROOT / "results" and not out.exists()

    attachments = {"long_tip": (Q(1, 2), Q(1, 2)), "fork": (Q(1, 4), Q(7, 8))}
    h2_upper = {key: 4 * (1+c)**2 + u - 1 for key, (c, u) in attachments.items()}
    assert h2_upper == {"long_tip": Q(17, 2), "fork": Q(49, 8)} and max(h2_upper.values()) < 9
    pi_upper = Q(22, 7)
    limit = Q(73, 500)
    # The basic ridge projection, the radius-only bound and the whole-ridge displacement.
    s900, s400, s71 = [pi_upper / m for m in (900, 400, 71)]
    assert Q(56, 125)**2 > Q(1, 5) and (2*Q(13, 8)-1)**2 > 5
    square_bounds = {900: s900**2 + 6*s900, 400: s400**2 + 6*Q(56, 125)*s400,
                     71: (1 + 6*Q(13, 8))*s71**2}
    assert 1 + 6*Q(13, 8) < Q(82, 25)**2 and Q(82, 25)*s71 < limit
    assert all(bound < limit**2 for bound in square_bounds.values())
    assert (Q(1, 2)-limit)**2 > 1-attachments["fork"][1]
    assert Q(707, 1000)**2 < 1-attachments["long_tip"][1]
    assert Q(707, 1000)-Q(1, 2)-limit == Q(61, 1000) > 3*Q(1, 50)

    assert Q(889, 100)**2 > 79 and Q(388, 100)**2 > 15
    assert 8/(Q(889, 100)+Q(388, 100)) > Q(313, 500)
    w_upper = Q(249, 250)
    sech_lower = (1-w_upper**2)/(1+w_upper**2)
    pure_gap = sech_lower * (Q(313, 500)-Q(21, 50))
    assert sech_lower == Q(499, 124501) and pure_gap > 0

    sources = radius_evidence()
    for path in ("scripts/check_compact_d9_second_bond_gap.py", "scripts/solve_compact_distance_lp.py",
                 "research/global_formulation/compact_d9_second_bond_gap.md",
                 "research/global_formulation/compact_d9_opening_rows.md",
                 "research/global_formulation/compact_d9_finite_unshared_axis.md",
                 "research/global_formulation/compact_walls/joint_returns.md",
                 "research/global_formulation/compact_walls/projections.md",
                 "research/global_formulation/compact_walls/diameter_walls.md",
                 "research/global_formulation/compact_surviving_openings.md"):
        sources[path] = digest(path)
    result = dict(status="EXACT_D9_HIGH_SECOND_BOND_CUTOFF_CONSTANTS_VERIFIED",
                  error_squared_upper=square_bounds, height_squared_upper=h2_upper,
                  absolute_error_upper=limit, fork_excluded_at_or_above=71,
                  long_tip_gap_strict_lower="1/50", pure_dotted_gap_lower=pure_gap,
                  radius_energy_inherited="4/5", radius_coverage_cases=486,
                  independent_geometric_review_pending=True, source_sha256=sources,
                  accepted_bounds_changed=False)
    with out.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")
    print(result["status"], "m >= 71, long-tip gap > 1/50", flush=True)


if __name__ == "__main__":
    main()
