"""Four external walls at a common D9 endpoint, in the existing marked-frame moments."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations

from .compact_all_label_radius import FAMILIES, bond
from .compact_transverse_neighbour_cut import moments

NOTE = "research/global_formulation/compact_quartet_row_lift.md"
H = Q(123, 50)
GAP = Q(7, 20)


def choose_certificate(tests):
    valid = [t for t in tests if t["possible_quartets"] == 0 and not t["require_dotted"]
             and Q(t["lower"]) == 0 and Q(t["upper"]) > H and Q(t["height_spread"]) > 0]
    def width(t):
        return min(Q(t["height_spread"]), Q(t["upper"])-H, GAP)
    best = max(valid, key=lambda t: (width(t), not t["retained_d8_opening"]))
    return best, width(best)


def build(available, delta):
    assert 0 < delta <= GAP and H*H < 7
    rows = []
    for types in FAMILIES:
        if types[0] != "D9":
            continue
        # D9 is first in the mixed cell. The homogeneous cell averages endpoint exchange.
        m = moments(types)
        tag = "_".join(types).replace(":", "_")
        for subset in combinations(range(9), 4):
            expr = defaultdict(Q)
            for i in subset:
                li = f"l{i}"
                expr[m(li, li)] += 1
                expr[m(1, li)] -= H
            for i,j in combinations(subset, 2):
                left, right = f"l{i}", f"l{j}"
                weight = 7 / delta**2
                expr[m(left,left)] += weight
                expr[m(right,right)] += weight
                expr[m(left,right)] -= 2*weight
                key = bond(i,j)
                expr[m(key,key)] += 28
            assert expr.keys() <= available
            label = "d9_external_quartet_" + tag + "_" + "".join(map(str,subset))
            rows.append(dict(name=label,entries=[[dict(expr)]]))
    assert len(rows) == 252
    return rows
