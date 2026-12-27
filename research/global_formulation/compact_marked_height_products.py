"""Products of nonnegative direct heights, complements, and inverse-Gram slacks."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from .compact_diameter_pair import TYPES


NOTE = "research/global_formulation/compact_marked_height_products.md"
FAMILIES = tuple(combinations_with_replacement(TYPES, 2))


def coord(types, left, right):
    """Canonical entry of the existing third-frame block, including endpoint exchange."""
    exchange = {"a": "b", "b": "a", "l": "m", "m": "l", "x": "y", "y": "x"}
    pair = tuple(sorted((left, right)))
    if types[0] == types[1]:
        reverse = tuple(sorted(exchange[name[0]] + name[1:] for name in pair))
        pair = min(pair, reverse)
    tag = "_".join(types).replace(":", "_")
    return f"tubemark_{tag}_m_{pair[0]}_{pair[1]}"


def factors():
    for direct, inverse, time in (("l", "x", "a"), ("m", "y", "b")):
        for k in range(9):
            h, w = direct + str(k), inverse + str(k)
            yield h, {h: 1}
            yield time + "_less_" + h, {time: 1, h: -1}
            yield w + "_less_" + h, {w: 1, h: -1}


def build(available):
    """All unequal factor pairs. A square is already in the parent moment PSD cone."""
    result = []
    for types in FAMILIES:
        tag = "_".join(types).replace(":", "_")
        seen = set()
        for (name_a, a), (name_b, b) in combinations(factors(), 2):
            row = defaultdict(int)
            for left, weight_l in a.items():
                for right, weight_r in b.items():
                    row[coord(types, left, right)] += weight_l * weight_r
            row = {name: v for name, v in row.items() if v}
            key = tuple(sorted(row.items()))
            if key not in seen:
                assert row and row.keys() <= available
                seen.add(key)
                name = f"mark_height_{tag}_{name_a}_times_{name_b}"
                result.append(dict(name=name, entries=[[row]]))
    return result


def singleton_controls(point, law):
    """Price the singleton slacks in the original coordinates of the signed repair."""
    t = Q(law["common_spatial_mean_length"])
    a = Q(law["scaled_endpoint_distances"])
    r = Q(law["reciprocal_diameter_cosh"])
    gamma = r * (1-r)
    s = Q(137, 201)
    orientations = [Q(v, 11) for v in (7, 6, 6)]
    assert sum(v*v for v in orientations) == 1
    noise_gap = gamma/2 - (t*s)**2
    types = ("D9", "D9")
    pairs, complements = {}, {}
    for pos, oi in enumerate(orientations):
        i = "l" + str(pos+6)
        for index in range(pos):
            oj = orientations[index]
            j = "l" + str(index+6)
            value = point[coord(types, i, j)]
            assert value == -oi*oj*noise_gap
            pairs[i+"_"+j] = value
        value = point[coord(types, "a", i)] - point[coord(types, i, i)]
        assert value == a*t*s*oi - (t*s*oi)**2 - gamma*(1-oi*oi)/2
        complements[i] = value
    return dict(pair_prices=pairs, complement_prices=complements,
                complement_sum=sum(complements.values()), signed_noise_gap=noise_gap)
