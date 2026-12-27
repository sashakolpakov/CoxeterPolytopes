"""Full six-dimensional radius cover using the common wall comparison."""
from __future__ import annotations

import argparse
import itertools
import json
import os
from fractions import Fraction as Q
from pathlib import Path

import check_compact_wall_scope as wall
from check_compact_radius7 import partitions


def table():
    """Uniform cutoff on old labels, independent of the other types."""
    base, e = Q(267, 1000), Q(715, 1000)
    assert (2-base)**2 > 3 and 3*base > e
    b = e-base
    c = 1-Q(22, 7*16)**2/2
    assert c > 2*b/(1+b*b) and 4-3/c**2 > 4*b/(1+b)**2
    choices = {1: ("A1",), 2: tuple(f"I{m}" for m in range(3, 16))}
    for k, families in ((3, "ABH"), (4, "ABDFH"), (5, "ABD"), (6, "ABDE")):
        choices[k] = tuple(a+str(k) for a in families)
    out = {}
    seen = set()
    for ranks in partitions(6):
        if ranks == (1,)*6:
            continue
        for tags in itertools.product(*(choices[r] for r in ranks)):
            key = [(a[0], int(a[1:])) for a in tags]
            if any(ranks[i-1] == ranks[i] and key[i-1] > key[i]
                   for i in range(1, len(tags))):
                continue
            name = "+".join(tags)
            assert name not in out
            out[name] = dict(dimension=6, pure=0, outside=6-ranks[0])
            seen.add(ranks)
    assert seen == set(partitions(6))-{(1,)*6}
    assert len(out) == 684
    return out


def bonds(name):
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
    assert shift == 6
    return "incident"+"".join(" "+edge for edge in edges)


def project(target, paths, archive=None):
    assert 5970 < target <= 7150 and target % 10 == 0
    expected = table()
    inputs = wall.archived_hashes(archive) if archive else wall.hashes()
    covered, regional, bindings, attempted = {}, {}, {}, set()
    for path in paths:
        path = path.resolve()
        assert path.is_relative_to(wall.ROOT/"results")
        bindings[str(path.relative_to(wall.ROOT))] = wall.digest(path)
        record = json.loads(path.read_bytes())
        opts = dict(x.split("=", 1) for x in record["command"][2:])
        assert int(opts.get("prior", "0")) == 0
        names = record["command"][1].split(",")
        assert [s for s in record["stdout"].splitlines() if s.startswith("incident")] == [
            bonds(name) for name in names]
        for key, proof in wall.audit(path, inputs, expected, 6, target, 750):
            attempted.add(key)
            if proof is None:
                continue
            if "region" not in proof:
                covered[key] = proof
                continue
            cut = proof["cutoff"]
            route = wall.parse_region(proof["region"], 6, cut)
            regional.setdefault((key, cut, proof["half"]), {})[route] = proof
    for (key, cut, half), leaves in regional.items():
        group = wall.join_regions(leaves)
        if group and key not in covered:
            covered[key] = dict(regions=group, cutoff=cut, half=half,
                                **{k: sum(p[k] for p in group)
                                   for k in ("boxes", "nodes", "checked_prices")})
    assert inputs == (wall.archived_hashes(archive) if archive else wall.hashes())
    return dict(status=("FULL_FAMILY_COVERAGE" if covered.keys()==expected.keys()
                        else "PARTIAL_COVERAGE"), dimension=6, energy_per_10000=target,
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
    assert 5970 < args.energy <= 7150 and args.energy % 10 == 0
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
