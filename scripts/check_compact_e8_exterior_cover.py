"""Count exterior facets required to close the normal directions of a compact E8 edge."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


NODES = tuple(range(8))
ALL = (1 << 8) - 1
H8 = Path("data/known_examples/bugaenko_compact_h8.json")


def bits(nodes):
    return sum(1 << j for j in nodes)


def append_wall(diagram, labels):
    return tuple((*row, label) for row, label in zip(diagram, labels, strict=True)) + ((*labels, 1),)


def minimum_cover(masks, target):
    """Breadth-first search of reachable unions. A subset mask never improves a cover."""
    ordered = sorted(set(masks), key=lambda m: (-m.bit_count(), m))
    maximal = []
    for mask in ordered:
        if not any(mask & other == mask for other in maximal):
            maximal.append(mask)
    frontier = {0: ()}
    visited = set(frontier)
    sizes = [1]
    while frontier:
        following = {}
        for union, path in frontier.items():
            for mask in maximal:
                new = union | mask
                if new not in visited:
                    following.setdefault(new, (*path, mask))
        sizes.append(len(following))
        if target in following:
            path = following[target]
            assert len(path) == len(sizes)-1
            assert (len(path) <= 2) == any(a | b == target for a, b in combinations_with_replacement(maximal, 2))
            return dict(minimum=len(path), first_cover=path, states_in_each_layer=sizes,
                        maximal_masks=sorted(maximal))
        visited.update(following)
        frontier = following
    raise AssertionError("Each axis can be covered individually")


def h8_controls(old, spherical, sub, bounded):
    chamber = json.loads((ROOT / H8).read_bytes())
    relations = chamber["coxeter_relations"]
    relations = tuple(tuple(0 if m == "ultraparallel" else m for m in row) for row in relations)
    vertices = [frozenset(v) for v in chamber["geometry"]["vertices"]]

    def finite(indices):
        diagram = sub(relations, tuple(indices))
        return all(0 not in row for row in diagram) and spherical(diagram)

    controls = []
    for idx, vertex in enumerate(vertices):
        neighbors = {i: {j for j in vertex if j != i and relations[i][j] == 3} for i in vertex}
        hubs = [i for i in vertex if len(neighbors[i]) == 3]
        if len(hubs) != 1 or any(relations[i][j] not in (2, 3) for i,j in combinations(vertex, 2)):
            continue
        hub, = hubs
        arms = []
        for first in neighbors[hub]:
            arm = [first]
            previous = hub
            while following := neighbors[arm[-1]] - {previous}:
                if len(following) != 1:
                    break
                previous = arm[-1]
                arm.append(next(iter(following)))
            arms.append(arm)
        arms.sort(key=len, reverse=True)
        if list(map(len, arms)) != [4, 2, 1]:
            continue
        frame = (hub, *(i for arm in arms for i in arm))
        assert sub(relations, frame) == old
        exteriors = set(range(len(relations))) - vertex
        actual = {w: 0 for w in exteriors}
        for j in NODES:
            held = vertex - {frame[j]}
            other, = [v for v in vertices if v != vertex and held <= v]
            owner, = other - held
            actual[owner] |= 1 << j
        for w, mask in actual.items():
            direct = bits(j for j in NODES if finite((*sorted(vertex - {frame[j]}), w)))
            assert direct == mask and mask
            labels = tuple(relations[i][w] for i in frame)
            if all(m in (2,3,4,5) for m in labels):
                assert bounded[labels] == mask
        assert len(actual) == 3 and sum(m.bit_count() for m in actual.values()) == 8
        # In every two-axis polygon, track the actual sequence of exterior
        # sides. A third exterior side may separate the two axis winners.
        transitions = Counter()
        for j,k in combinations(NODES, 2):
            held = vertex - {frame[j], frame[k]}
            pairs = [tuple(sorted(v-held)) for v in vertices if held <= v]
            adjacent = {}
            for a,b in pairs:
                assert finite((*held, a, b))
                adjacent.setdefault(a, set()).add(b)
                adjacent.setdefault(b, set()).add(a)
            assert all(len(v) == 2 for v in adjacent.values())
            start, finish = frame[j], frame[k]
            path = []
            previous, current = start, next(iter(adjacent[start] - {finish}))
            while current != finish:
                assert current in exteriors and current not in path
                path.append(current)
                next_item, = adjacent[current] - {previous}
                previous, current = current, next_item
            assert actual[path[0]] & (1 << k) and actual[path[-1]] & (1 << j)
            transitions[len(path)] += 1
        controls.append(dict(vertex_zero_based=idx, frame=frame, closed_axis_masks=actual,
                             two_axis_polygons_by_number_of_intervening_exterior_sides=dict(transitions)))
    assert len(controls) == 2
    return controls


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = (ROOT / parser.parse_args().output).resolve()
    if not out.is_relative_to(ROOT / "results") or out.exists():
        raise ValueError("Use a fresh results path")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import compact_angular_extension as extension
    from research.global_formulation import compact_angular_incidence as incidence
    from research.global_formulation import compact_endpoint_reach as core
    from research.global_formulation import data

    files = [Path(module.__file__) for module in (extension, incidence, core, data)]
    files.extend(ROOT / path for path in (H8, "scripts/solve_compact_distance_lp.py",
                 "scripts/check_compact_d7_exterior_cover.py", "research/global_formulation/compact_e8_exterior_cover.md",
                 "research/global_formulation/compact_walls/joint_returns.md"))
    files.append(Path(__file__))

    def pins():
        return {str(p.resolve().relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files}

    before = pins()
    old = incidence.labels(("E", 8))
    removed = {j: tuple(i for i in NODES if i != j) for j in NODES}
    parts = {j: tuple(extension.cparts(old, (j,))) for j in NODES}
    counts = Counter()
    cases = {}
    examples = {}

    def add_pair(free, paid, case):
        assert paid & free == paid and 0 < free <= ALL
        examples.setdefault((free, paid), case)

    for h in NODES:
        add_pair(1 << h, 1 << h, dict(tail="singleton upper allowance", node=h))
        neighbors = [i for i in NODES if old[h][i] == 3]
        if len(neighbors) == 1:
            j, = neighbors
            add_pair((1 << h) | (1 << j), 1 << h, dict(tail="high finite leaf upper allowance", leaf=h))

    @cache
    def retained(j, contacts, end):
        diagram = append_wall(core.sub(old, removed[j]), contacts)
        if end != 2:
            diagram = append_wall(diagram, (2,)*7 + (end,))
        return extension.spherical(diagram)

    def compact(ordinary, diagram):
        # Every minimal nonspherical subset must contain the new wall.
        # Each old spherical deletion forces that old node into the subset.
        forced = tuple(i for i in range(len(diagram)-1) if ordinary & (1 << i))
        optional = tuple(i for i in range(len(diagram)-1) if i not in forced)
        missing = []
        for n in range(len(optional)+1):
            for extra in combinations(optional, n):
                subset = frozenset((*forced, *extra))
                if any(s <= subset for s in missing):
                    continue
                block = core.sub(diagram, (*sorted(subset), len(diagram)-1))
                if extension.spherical(block):
                    continue
                if len(block) > 5 or core.det_sign(block) != -1:
                    return False
                missing.append(subset)
        assert missing
        return True

    # The deletion components must each attach to w at most once for
    # the enlarged diagram to be a forest. Index this cheap test by support.
    cycles_ok = {}
    for support in range(256):
        cycles_ok[support] = [j for j in NODES if all((bits(p) & support).bit_count() <= 1 for p in parts[j])]
    for labels in product((2,3,4,5), repeat=8):
        counts["bounded_assignments"] += 1
        support = bits(i for i,m in enumerate(labels) if m != 2)
        if not support:
            continue
        eligible = cycles_ok[support]
        free = bits(j for j in eligible if retained(j, tuple(labels[i] for i in removed[j]), 2))
        if not free:
            continue
        counts["bounded_nonspherical_with_a_spherical_deletion"] += 1
        diagram = append_wall(old, labels)
        assert not extension.spherical(diagram)
        if not compact(free, diagram):
            continue
        assert free.bit_count() <= 4
        cases[labels] = free
        counts["bounded_compact_compatible"] += 1
        # End contact 2 is free. For actual end labels 3..5 retain their
        # individual minimal-nonface test on K+e+w (w appended last).
        # For >=6 its rank-two component must be isolated after deletion.
        add_pair(free, 0, dict(labels=labels, paid_end="no paid axis used"))
        for end in (3,4,5):
            paid = bits(j for j in NODES if free & (1 << j)
                        and retained(j, tuple(labels[i] for i in removed[j]), end))
            if not paid:
                continue
            end_diagram = append_wall(append_wall(old, (2,)*8), (*labels, end))
            if compact(paid, end_diagram):
                add_pair(free, paid, dict(labels=labels, paid_end=end))
        if support.bit_count() == 1:
            # For m>=6 this is the only possible retained-axis mask.
            # The unrepresented determinant conditions are relaxed here.
            paid = free & support
            if paid:
                add_pair(free, paid, dict(labels=labels, paid_end=">=6 upper allowance"))
    assert counts["bounded_assignments"] == 4**8
    one = minimum_cover({a for a,b in examples}, ALL)
    oriented = {a | b << 8 for f,p in examples for a,b in ((f,p), (p,f))}
    both = minimum_cover(oriented, ALL | ALL << 8)
    assert both["minimum"] >= one["minimum"]
    wide = [(labels,mask) for labels,mask in cases.items() if mask.bit_count() == 4]
    ties = []
    tested = 0
    for (left, a), (right, b) in combinations_with_replacement(wide, 2):
        if a | b != ALL:
            continue
        assert not a & b
        tested += 1
        diagram = append_wall(append_wall(old, left), (*right, 2))
        if all(extension.spherical(core.sub(diagram, [i for i in range(10) if i not in (j,k)]))
               for j in NODES if a & (1 << j) for k in NODES if b & (1 << k)):
            ties.append(dict(left=left, right=right, left_mask=a))
    controls = h8_controls(old, extension.spherical, core.sub, cases)
    assert one["minimum"] <= 3
    result = dict(status="EXACT_E8_EXTERIOR_WALL_COVER", source_bindings=before, counts=dict(counts),
                  index_order="hub 0, arm 1..4, arm 5..6, arm 7, outward from hub",
                  mask_pairs=[dict(free=f, paid=p, example=case) for (f,p),case in sorted(examples.items())],
                  one_anchor=one, both_endpoint_axes=both,
                  common_anchor_two_walls=dict(label_pairs_covering_axes=tested, surviving_cross_tests=ties),
                  h8_one_anchor_controls=controls, accepted_bounds_changed=False)
    assert pins() == before
    with out.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(result["status"], dict(counts), "one anchor", one["minimum"], "both ends", both["minimum"],
          "two-wall cross survivors", len(ties), flush=True)


if __name__ == "__main__":
    main()
