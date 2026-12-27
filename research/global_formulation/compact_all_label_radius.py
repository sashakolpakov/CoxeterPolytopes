"""All labelled D6+3A1 transverse-radius comparisons in three fixed-nine endpoint cells."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations

from . import compact_diameter_pair as pair, conic
from .compact_transverse_neighbour_cut import moments


NOTE = "research/global_formulation/compact_all_label_radius.md"
VERTICES = tuple(range(9))
PAIRS = tuple(combinations(VERTICES, 2))
FAMILIES = tuple(combinations_with_replacement(pair.TYPES, 2))
PENALTY = 200
STATUS = "COMPACT_H9_D6_THREE_SINGLETON_TRANSVERSE_SINH_SQUARED_RADIUS_BELOW_589"


def bond(i, j):
    i, j = sorted((i, j))
    return f"c{i}_{j}"


def groups():
    for center in VERTICES:
        other = [i for i in VERTICES if i != center]
        for arm in combinations(other, 3):
            paths = [
                (bond(center, c), bond(c, b), bond(b, a))
                for c, b, a in permutations(arm)
            ]
            branches = [(bond(center, e), bond(center, f))
                        for e, f in combinations((i for i in other if i not in arm), 2)]
            yield str(center) + "_" + "".join(map(str, arm)), paths, branches


def cell(types, threshold):
    """Return each cell's affine definition and its two lists of epigraph inequalities."""
    m = moments(types)
    tag = "d6_radius_" + "_".join(types).replace(":", "_") + "_"
    z = tag + "total"
    total_form = {m(0, 1): threshold, m(1, "u"): -threshold, m(1, "W"): -1,
                  m(0, 0): Q(5 * PENALTY, 4)}
    for i, j in PAIRS:
        key = bond(i, j)
        total_form[m(key, key)] = PENALTY
    return tag, m, z, total_form


def build(original_variables, threshold):
    """Append only scalar nonnegativities and affine identities in registered slots."""
    original = set(original_variables)
    variables, equations, blocks = [], {}, []
    for types in FAMILIES:
        tag, m, z, form = cell(types, threshold)
        assert set(form) <= original
        variables.append(z)
        equations[z + "_definition"] = {z: 1, **{key: -a for key, a in form.items()}}
        for group, paths, branches in groups():
            peak = tag + "peak_" + group
            variables.append(peak)
            for index, path in enumerate(paths):
                row = {m(0, k): -PENALTY for k in path}
                assert set(row) <= original and len(row) == 3
                row[peak] = 1
                blocks.append(dict(name=peak + "_path_" + str(index), entries=[[row]]))
            for index, branch in enumerate(branches):
                row = {m(0, k): -PENALTY for k in branch}
                assert set(row) <= original and len(row) == 2
                row.update({z: 1, peak: -1})
                blocks.append(dict(name=peak + "_branch_" + str(index), entries=[[row]]))
    assert len(equations) == 3 and len(variables) == len(set(variables)) == 1515
    assert not original.intersection(variables) and len(blocks) == 24192
    return variables, equations, blocks


def extension(point, threshold, *, compare_literal=False):
    """Choose the smallest feasible path peaks and price the projected inequalities."""
    out, report = dict(point), {}
    for types in FAMILIES:
        tag, m, z, form = cell(types, threshold)
        out[z] = conic.value(form, point)
        weighted = {bond(i, j): PENALTY * point[m(0, bond(i, j))] for i, j in PAIRS}
        best = None
        negative = 0
        for group, paths, branches in groups():
            peak = tag + "peak_" + group
            paths = [(sum(weighted[k] for k in t), t) for t in paths]
            branches = [(sum(weighted[k] for k in t), t) for t in branches]
            a, p = max(paths)
            b, q = max(branches)
            out[peak] = a
            slack = out[z] - a - b
            if best is None or slack < best[0]:
                best = slack, (*p, *q)
            if compare_literal:
                direct = [out[z] - s - t for s, _ in paths for t, _ in branches]
                assert min(direct) == slack
                negative += sum(v < 0 for v in direct)
        report[tag[:-1]] = dict(minimum_literal_slack=best[0], minimizing_edges=best[1],
                                 negative_literal_rows=negative if compare_literal else None)
    return out, report


def check_all_numberings():
    """Independently compare every constructed edge set to relabellings of a fixed diagram."""
    bits = {bond(i, j): 1 << k for k, (i, j) in enumerate(PAIRS)}
    native = {(0, 1), (1, 2), (2, 3), (3, 4), (3, 5)}
    # Assign six labelled D6 nodes; swapping the tips produces the only repeat.
    expected = Counter(sum(bits[bond(v[i], v[j])] for i, j in native)
                       for v in permutations(VERTICES, 6))
    encodings = [sum(bits[k] for k in (*path, *branch))
                 for _, paths, branches in groups() for path in paths for branch in branches]
    assert len(encodings) == len(set(encodings)) == len(expected) == 30240
    assert all(count == 2 for count in expected.values()) and set(encodings) == expected.keys()
    assert all(mask.bit_count() == 5 for mask in encodings)
    return dict(labelled_diagrams=len(expected), parent_endpoint_cells=len(FAMILIES),
                literal_rows=len(expected) * len(FAMILIES), center_arm_groups_per_cell=504,
                path_orders=6, branch_pairs=10, scalar_rows_per_cell=8064)
