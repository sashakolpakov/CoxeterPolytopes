"""Full rank and label coverage for stronger eight-dimensional radius tests."""
from __future__ import annotations

import argparse
import itertools
import json
import os
from fractions import Fraction as Q
from pathlib import Path

import check_compact_wall_scope as wall
from check_compact_radius7 import partitions, short_partner_checks


def table():
    """Use the elementary component and pair prices in projections.md."""
    short_partner_checks()
    p, g = Q(267, 1000), Q(317, 1000)
    d, t, r = Q(90, 1000), Q(298, 1000), Q(309, 1000)
    f, h = Q(448, 1000), Q(560, 1000)
    e = Q(17, 20)
    assert (2-p)**2 > 3 and (1-g*g)**2 > 8*g*g
    assert Q(23, 100)+Q(268, 1000) < Q(1, 2) and (2-Q(268, 1000))**2 < 3
    # At most one dihedral costs < 1/4. If one costs < .23, all
    # other dihedrals cost >= 2-sqrt(3), by the joint low pair bound.
    omitted = {
        (1,)*8: 4*p,
        (2,)+(1,)*6: d+3*p,
        (2, 2, 1, 1, 1, 1): min(Q(1, 2), d+p)+2*p,
        (2, 2, 2, 1, 1): d+Q(1, 2)+p,
        (2, 2, 2, 2): min(4*Q(23, 100), d+3*p),
        (3,)+(1,)*5: t+5*p/2,
        (3, 2, 1, 1, 1): t+g+p,
        (3, 2, 2, 1): t+Q(1, 4)+g,
        (3, 3, 1, 1): 2*t+p,
    }
    assert min(omitted.values()) >= e

    def cutoff(first_excluded, b):
        k = 1 - Q(22, 7*first_excluded)**2/2
        assert k > 2*b/(1+b*b)
        assert 4-3/(k*k) > 4*b/(1+b)**2
        return first_excluded-1

    labels = {
        (6, 2): (cutoff(11, e-h),),
        (5, 2, 1): (cutoff(14, e-f),),
        (4, 2, 2): (cutoff(10, (e-r)/2), cutoff(16, e-r-d)),
        (4, 2, 1, 1): (cutoff(10, e-r-p),),
        (3, 3, 2): (cutoff(10, e-2*t),),
    }
    types = {1: "A", 3: "ABH", 4: "ABDFH", 5: "ABD",
             6: "ABDE", 7: "ABDE", 8: "ABDE"}
    out = {}
    actual = set()
    for ranks in partitions(8, 8):
        if ranks in omitted:
            continue
        ends = labels.get(ranks, ())
        assert ranks[0] >= 3 and len(ends) == ranks.count(2)
        families = []
        for i, m in enumerate(ranks):
            if m == 2:
                ceiling = ends[ranks[:i].count(2)]
                families.append([("I", k) for k in range(3, ceiling+1)])
            else:
                families.append([(letter, m) for letter in types[m]])
        for blocks in itertools.product(*families):
            if any(ranks[i] == ranks[i-1] and blocks[i] < blocks[i-1]
                   for i in range(1, len(ranks))):
                continue
            name = "+".join(f"{a}{k}" for a, k in blocks)
            assert name not in out
            out[name] = dict(dimension=8, pure=int(ranks in {(7, 1), (6, 2)}),
                             outside=8-ranks[0])
            actual.add(ranks)
    assert actual == set(partitions(8, 8))-set(omitted)
    assert len(out) == 551
    return out


def project(target, paths, archive=None):
    assert 7900 < target <= 8500
    expected = table()
    inputs = wall.archived_hashes(archive) if archive else wall.hashes()
    covered, regional, bindings, attempted = {}, {}, {}, set()
    for path in paths:
        path = path.resolve()
        assert path.is_relative_to(wall.ROOT/"results")
        bindings[str(path.relative_to(wall.ROOT))] = wall.digest(path)
        for key, proof in wall.audit(path, inputs, expected, 8, target, 750):
            attempted.add(key)
            if proof is None:
                continue
            if "region" not in proof:
                covered[key] = proof
                continue
            cut = proof["cutoff"]
            route = wall.parse_region(proof["region"], 8, cut)
            regional.setdefault((key, cut, proof["half"]), {})[route] = proof
    for (key, cut, half), leaves in regional.items():
        group = wall.join_regions(leaves)
        if group and key not in covered:
            covered[key] = dict(regions=group, cutoff=cut, half=half,
                                **{k: sum(p[k] for p in group)
                                   for k in ("boxes", "nodes", "checked_prices")})
    assert inputs == (wall.archived_hashes(archive) if archive else wall.hashes())
    return dict(status=("FULL_FAMILY_COVERAGE" if covered.keys()==expected.keys()
                        else "PARTIAL_COVERAGE"), dimension=8, energy_per_10000=target,
                cases=len(expected), covered=covered, uncovered=sorted(expected.keys()-covered.keys()),
                unattempted=sorted(expected.keys()-attempted), inputs=inputs, ledgers=bindings,
                scope_checker_sha256=wall.digest(Path(wall.__file__)),
                partition_checker_sha256=wall.digest(Path(__file__).with_name("check_compact_radius7.py")),
                source_review="pending", accepted_bounds_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("use the serial scientific watchdog with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--energy", type=int, required=True)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--archive", type=Path)
    group.add_argument("--freeze", type=Path)
    group.add_argument("--list-domains", action="store_true")
    p.add_argument("ledgers", type=Path, nargs="*")
    args = p.parse_args()
    assert 7900 < args.energy <= 8500
    if args.list_domains:
        assert not args.ledgers
        print(json.dumps(table(), sort_keys=True))
        return
    assert args.ledgers
    report = project(args.energy, args.ledgers, args.archive)
    if args.freeze:
        wall.snapshot(args.freeze, report["inputs"])
    if path := args.archive or args.freeze:
        report["archive"] = str(path.resolve().relative_to(wall.ROOT))
        report["archive_sha256"] = wall.digest(path.resolve())
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
