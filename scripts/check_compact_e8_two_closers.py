"""Exclude the unique two-facet E8 axial cover at an edge endpoint by its mutual Gram entry."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


SOURCE = Path("results/compact_e8_exterior_cover_20261225.json")
NOTE = Path("research/global_formulation/compact_e8_two_closers.md")


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = (ROOT / parser.parse_args().output).resolve()
    if not out.is_relative_to(ROOT / "results") or out.exists():
        raise ValueError("Use a fresh results file")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import compact_angular_incidence as incidence
    from research.global_formulation import compact_endpoint_reach as core

    cover = json.loads((ROOT / SOURCE).read_bytes())
    assert cover["status"] == "EXACT_E8_EXTERIOR_WALL_COVER"
    paths = set(cover["source_bindings"]) | {str(SOURCE), str(NOTE), str(Path(__file__).resolve().relative_to(ROOT))}

    def pins():
        return {p: sha256((ROOT / p).read_bytes()).hexdigest() for p in sorted(paths)}

    before = pins()
    assert all(before[p] == h for p,h in cover["source_bindings"].items())
    lower = cover["common_anchor_two_walls"]
    assert lower["label_pairs_covering_axes"] == 1
    witness, = lower["surviving_cross_tests"]
    left = tuple(witness["left"])
    right = tuple(witness["right"])
    assert left == (2,2,2,2,2,2,4,3) and right == (2,2,2,2,5,2,2,2)
    masks = (witness["left_mask"], 255 ^ witness["left_mask"])
    assert masks == (225, 30) and all(m.bit_count() == 4 for m in masks)
    paid = {f: sorted({p["paid"] for p in cover["mask_pairs"] if p["free"] == f}) for f in masks}
    assert all(paid[f] and f not in paid[f] for f in masks)
    assert cover["both_endpoint_axes"]["minimum"] == 4
    assert all(len(case["closed_axis_masks"]) == 3 for case in cover["h8_one_anchor_controls"])

    c = core.inverse(incidence.labels(("E", 8)))
    long_tip, middle_tip, short_tip = 4, 6, 7
    assert [[c[i][j] for j in (long_tip, middle_tip, short_tip)] for i in (long_tip, middle_tip, short_tip)] == [
        [4,4,6], [4,8,10], [6,10,16]]
    # Squared spatial projections minus one are 7+5 sqrt(2) and phi.
    # The spatial cross coefficient is phi*(3+2 sqrt(2))/2.
    root_low, root_high = Q(14142, 10000), Q(14143, 10000)
    phi_low, phi_high = Q(16180, 10000), Q(16181, 10000)
    assert 0 < root_low and root_low**2 < 2 < root_high**2
    assert 0 < 2*phi_low-1 and (2*phi_low-1)**2 < 5 < (2*phi_high-1)**2
    cross_low, cross_high = phi_low*(3+2*root_low)/2, phi_high*(3+2*root_high)/2
    d_low, d_high = phi_low*(7+5*root_low), phi_high*(7+5*root_high)
    assert 0 < cross_low <= cross_high and cross_high**2 < d_low
    assert d_high < (cross_low + Q(1,2))**2
    result = dict(status="EXACT_E8_TWO_CLOSERS_EXCLUDED_AT_EITHER_ENDPOINT", source_bindings=before,
                  unique_two_axial_labels=[left, right], full_masks=masks, allowed_nonorthogonal_end_masks=paid,
                  positive_gap_proving_negative_product=str(d_low-cross_high**2),
                  positive_gap_proving_product_above_minus_half=str((cross_low+Q(1,2))**2-d_high),
                  distinct_closing_facets_per_endpoint_at_least=3,
                  distinct_closing_facets_in_union_of_both_endpoints_at_least=4,
                  accepted_bounds_changed=False)
    assert pins() == before
    with out.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(result["status"], "at least 3 at each endpoint, at least 4 across endpoints", flush=True)


if __name__ == "__main__":
    main()
