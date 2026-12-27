"""Joint width constraints for actual transverse marks and the diameter endpoint prism."""
from collections import defaultdict
from fractions import Fraction as Q

from .compact_all_label_radius import FAMILIES
from .compact_shared_wall_residuals import A4, A5
from .compact_transverse_neighbour_cut import moments

NOTE = "research/global_formulation/compact_endpoint_prism_width.md"
COORDS = (0, "u", "W")
LABELS = {4: A4, 5: A5}


def add_entries(*terms):
    out = defaultdict(Q)
    for multiplier, form in terms:
        for key, value in form.items():
            out[key] += multiplier * value
    return {key: value for key, value in out.items() if value}


def build(original, floors):
    """Split the three-dimensional tube moment matrix over disjoint endpoint events."""
    registered = set(original)
    variables, blocks, parts = [], [], []
    for m, mass in LABELS.items():
        tag = f"endpoint_prism_width_label_{m}"
        names = {(i, j): mass if i == j == 0 else f"{tag}_{i}_{j}"
                 for i in range(3) for j in range(i, 3)}
        variables.extend(key for key in names.values() if key != mass)
        B = [[{names[min(i, j), max(i, j)]: 1} for j in range(3)] for i in range(3)]
        parts.append(B)
        blocks.append(dict(name=tag + "_moments", entries=B))
        c = floors[m]
        blocks.append(dict(name=tag + "_radius_floor", entries=[[add_entries(
            (1, B[0][2]), (c, B[0][1]), (-c, B[0][0]))]]))
    total = [[{moments(types)(v, w): 1 for types in FAMILIES} for w in COORDS] for v in COORDS]
    complement = [[add_entries((1, total[i][j]), *((-1, b[i][j]) for b in parts))
                   for j in range(3)] for i in range(3)]
    blocks.append(dict(name="endpoint_prism_width_complement", entries=complement))
    assert all(set(f) <= registered for row in total for f in row)
    assert set(LABELS.values()) <= registered and not registered.intersection(variables) and len(variables) == 10
    return variables, blocks


def deterministic_extension(point, floors):
    """When the total moments are rank one, the label blocks are forced."""
    from . import conic

    total = [[sum(point[moments(types)(v, w)] for types in FAMILIES) for w in COORDS] for v in COORDS]
    u, W = total[0][1:]
    t = (Q(1), u, W)
    assert 0 <= u < 1 and W > 0 and total == [[v*w for w in t] for v in t]
    out = dict(point)
    names, blocks = build(point, floors)
    assert all(out[k] >= 0 for k in LABELS.values()) and sum(out[k] for k in LABELS.values()) <= 1
    slacks = {}
    for m, mass in LABELS.items():
        B = next(b["entries"] for b in blocks if b["name"] == f"endpoint_prism_width_label_{m}_moments")
        for i in range(3):
            for j in range(i, 3):
                key, = B[i][j]
                out[key] = out[mass] * t[i] * t[j]
        s = blocks[2 * list(LABELS).index(m) + 1]["entries"][0][0]
        slacks[m] = conic.value(s, out)
        assert slacks[m] == out[mass] * (W - floors[m] * (1-u))
    assert set(out) - set(point) == set(names)
    return out, dict(sinh_squared_radius=W/(1-u), smoothed_radius=W, reciprocal_diameter_squared=u,
                     label_masses={m: out[k] for m,k in LABELS.items()}, forced_floor_slacks=slacks,
                     extension_exists=min(slacks.values()) >= 0)
