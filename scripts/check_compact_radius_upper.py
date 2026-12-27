"""Radius comparison in dimensions five through eight without a pure opposite premise."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from functools import lru_cache
import itertools
import json
import os
from pathlib import Path

import check_compact_wall_scope as wall
from check_compact_radius7 import partitions


@lru_cache(maxsize=None)
def pair_floor(m):
    """Round both different-opposite and common-opposite estimates down."""
    assert 3 <= m <= 46
    c = 1-Q(22, 7*m)**2/2
    lo, hi = 90, 1000
    while lo+1 < hi:
        mid = (lo+hi)//2
        v = Q(mid, 1000)
        if c > 2*v/(1+v*v) and 4-3/c**2 > 4*v/(1+v)**2:
            lo = mid
        else:
            hi = mid
    return lo


@lru_cache(maxsize=100000)
def packed(components):
    """An integral price from disjoint inequalities and the sum of the pair inequalities.

    Each component is (rank, individual price), prices in thousandths.
    """
    if len(components) <= 1:
        return sum(f for r, f in components)
    a, rest = components[0], components[1:]
    pairs = sum(267 if r == s == 1 else 317 for (r, x), (s, y)
                in itertools.combinations(components, 2))
    best = max(pairs//len(rest), a[1]+packed(rest))
    for j, b in enumerate(rest):
        p = 267 if a[0] == b[0] == 1 else 317
        best = max(best, p+packed(rest[:j]+rest[j+1:]))
    return best


def lower(ranks, labels):
    f = {1: 0, 3: 298, 4: 309, 5: 448, 6: 560, 7: 0, 8: 0}
    other = tuple((r, f[r]) for r in ranks if r != 2)
    price = [pair_floor(m) for m in labels]
    if not price:
        return packed(other)

    # Designate a least-energy dihedral. At most one can be below .25.
    # If the least is below .23, every other one must cost >= .267.
    def alternative(i, least, rest):
        return packed(other+tuple((2, max(p, least if j == i else rest))
                                  for j, p in enumerate(price)))

    return min(min(alternative(i, 90, 267), alternative(i, 230, 250))
               for i in range(len(price)))


def table(n, target):
    assert n in (5, 6, 7, 8) and {5: 4480, 6: 7150, 7: 8000, 8: 8500}[n] < target <= 9400
    assert target % 10 == 0
    assert (2-Q(267, 1000))**2 > 3 and (2-Q(268, 1000))**2 < 3
    assert Q(23, 100)+Q(268, 1000) < Q(1, 2)
    g = Q(317, 1000)
    assert (1-g*g)**2 > 8*g*g
    assert pair_floor(32)+267 >= 940
    letters = {1: "A", 3: "ABH", 4: "ABDFH", 5: "ABD", 6: "ABDE",
               7: "ABDE", 8: "ABDE"}
    out = {}
    for ranks in partitions(n, n):
        for labels in itertools.combinations_with_replacement(range(3, 32), ranks.count(2)):
            if lower(ranks, labels)*10 >= target:
                continue
            labels_at = iter(labels)
            choices = [[("I", next(labels_at))] if r == 2 else [(t, r) for t in letters[r]]
                       for r in ranks]
            for blocks in itertools.product(*choices):
                if any(ranks[i] == ranks[i-1] and blocks[i] < blocks[i-1]
                       for i in range(1, len(blocks))):
                    continue
                name = "+".join(f"{t}{m}" for t, m in blocks)
                assert name not in out
                out[name] = dict(dimension=n, pure=0, outside=n-ranks[0])
    return out


def bonds(name, n):
    edges = []
    shift = 0
    for token in name.split("+"):
        letter, m = token[0], int(token[1:])
        r = 2 if letter == "I" else m
        for i in range(1, r):
            label = 3
            start = i
            if i == r-1 and letter in "DE":
                start = r-(2 if letter == "D" else 3)
            elif letter == "I":
                label = m
            elif (letter == "F" and i == 2) or (letter == "B" and i == r-1):
                label = 4
            elif letter == "H" and i == 1:
                label = 5
            edges.append(f"{shift+start}-{shift+i+1}-{label}")
        shift += r
    assert shift == n
    return "incident"+"".join(" "+edge for edge in edges)


def project(n, target, paths, archive=None):
    expected = table(n, target)
    inputs = wall.archived_hashes(archive) if archive else wall.hashes()
    covered, regional, bindings, attempted = {}, {}, {}, set()
    for path in paths:
        path = path.resolve()
        assert path.is_relative_to(wall.ROOT/"results")
        bindings[str(path.relative_to(wall.ROOT))] = wall.digest(path)
        record = json.loads(path.read_bytes())
        opts = dict(x.split("=", 1) for x in record["command"][2:])
        assert int(opts.get("prior", "0")) == 0
        assert set(opts) <= set("""
phase goal labels slices cycles cuts ladder strong strips depth rigid adjacent
tight hi_first interim symmetry angular thin budget chart bands move trees level
parts late period axial corners energy trans seconds early hull cones reach fast memo
half radial links complements cap_rounds spend focused triples single boost visible rescue
recap propagate polish split force_first relay normals retry every exchange joint blocks
warm extend join angle_steps around chord high timing feet polygon paths path_stage guided
hot_stage look_trace common common_limit common_count look_cap corners_all corners_limit
corners_rows corners_price corners_stage points points_cap points_keep favorites early_vertices
early_corner corners_mode slack window window_low tiny mutual partners planes vectors fan prior secants
share strip_limit region first cap face simple root probe pure minor rounds open pair detail report
passes distinct look look_at look_slots look_early deep common_trace favorite_trace
points_trace points_stage points_work corners_trace marks pg_early pg_limit pg_trace footinfo shiftinfo
edges edges_stage edges_limit edges_slots edges_trace outside tilts tilt_size tilt_start sparse_shift
require_same jumps gap_depth gap_stage gap_limit gap_price pivots recent follow follow_limit follow_count
follow_axes tubes section section_start section_limit simultaneous simultaneous_price simultaneous_size
simultaneous_start rotation steps step_rounds step_width step_margin
""".split())
        names = record["command"][1].split(",")
        assert [s for s in record["stdout"].splitlines() if s.startswith("incident")] == [
            bonds(name, n) for name in names]
        for key, proof in wall.audit(path, inputs, expected, n, target, 750):
            attempted.add(key)
            if proof is None:
                continue
            if "region" not in proof:
                covered[key] = proof
                continue
            cut = proof["cutoff"]
            route = wall.parse_region(proof["region"], n, cut)
            regional.setdefault((key, cut, proof["half"]), {})[route] = proof
    for (key, cut, half), leaves in regional.items():
        group = wall.join_regions(leaves)
        if group and key not in covered:
            covered[key] = dict(regions=group, cutoff=cut, half=half,
                                **{k: sum(p[k] for p in group)
                                   for k in ("boxes", "nodes", "checked_prices")})
    assert inputs == (wall.archived_hashes(archive) if archive else wall.hashes())
    return dict(status=("FULL_FAMILY_COVERAGE" if covered.keys()==expected.keys()
                        else "PARTIAL_COVERAGE"), dimension=n, energy_per_10000=target,
                cases=len(expected), covered=covered, uncovered=sorted(expected.keys()-covered.keys()),
                unattempted=sorted(expected.keys()-attempted), inputs=inputs, ledgers=bindings,
                scope_checker_sha256=wall.digest(Path(wall.__file__)),
                partition_checker_sha256=wall.digest(Path(__file__).with_name("check_compact_radius7.py")),
                source_review="pending", accepted_bounds_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("use the serial scientific watchdog with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dimension", type=int, choices=(5, 6, 7, 8), required=True)
    p.add_argument("--energy", type=int, required=True)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--archive", type=Path)
    group.add_argument("--freeze", type=Path)
    group.add_argument("--list-domains", action="store_true")
    p.add_argument("ledgers", type=Path, nargs="*")
    args = p.parse_args()
    if args.list_domains:
        assert not args.ledgers
        print(json.dumps(table(args.dimension, args.energy), sort_keys=True))
        return
    assert args.ledgers
    report = project(args.dimension, args.energy, args.ledgers, args.archive)
    if args.freeze:
        wall.snapshot(args.freeze, report["inputs"])
    if path := args.archive or args.freeze:
        report["archive"] = str(path.resolve().relative_to(wall.ROOT))
        report["archive_sha256"] = wall.digest(path.resolve())
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
