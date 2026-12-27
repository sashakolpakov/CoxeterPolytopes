"""Unmarked energy and marked inverse-Gram reduction for a greatest wall height."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from functools import lru_cache
import itertools
import json
import os
from pathlib import Path
import re

from check_compact_radius7 import partitions
from check_compact_radius_upper import pair_floor
import check_compact_wall_scope as wall
from check_compact_energy_scope import control


def shape(tag):
    a, r = tag
    return 2 if a == "I" else r


def edges(tag, offset=0):
    a, m = tag
    r = shape(tag)
    for i in range(1, r):
        parent, label = i-1, 3
        if a == "I":
            label = m
        elif a in "DE" and i == r-1:
            parent = r-(3 if a == "D" else 4)
        elif (a == "F" and i == 2) or (a == "B" and i == r-1):
            label = 4
        elif a == "H" and i == 1:
            label = 5
        yield offset+parent, offset+i, label


def marks(tag):
    """One node per orbit, distinguished by rooted, labelled tree isomorphism."""
    r = shape(tag)
    adj = [[] for _ in range(r)]
    for i, j, m in edges(tag):
        adj[i].append((j, m))
        adj[j].append((i, m))

    def rooted(i, parent):
        return tuple(sorted((m, rooted(j, i)) for j, m in adj[i] if parent != j))

    def inverse(i, parent):
        v = 1-sum(sq[m]*inverse(j, i) for j, m in adj[i] if j != parent)
        assert v > 0
        return Q(1, 1)/v

    # A smaller squared cosine decreases the inverse diagonal.
    sq = {3: Q(1, 4), 4: Q(1, 2), 5: Q(6545, 10000)}
    assert (8*sq[5]-3)**2 < 5
    used = set()
    for i in range(r):
        if any(m >= 4 for j, m in adj[i]):
            continue
        key = rooted(i, -1)
        if key in used:
            continue
        used.add(key)
        v = inverse(i, -1)
        assert v >= Q(2*r, r+1)
        yield i, v


def types(r):
    return {1: "A", 3: "ABH", 4: "ABDFH", 5: "ABD", 6: "ABDE",
            7: "ABDE", 8: "ABDE", 9: "ABD", 10: "ABD"}[r]


def marked(n):
    for r in range(1, n+1):
        tags = [("I", 3)] if r == 2 else [(a, r) for a in types(r)]
        for t in tags:
            for i, cost in marks(t):
                yield t, i, cost


@lru_cache(maxsize=20000)
def block_sum(ranks, labels):
    """All values are integral lower bounds in thousandths."""
    count = len(ranks)
    singletons = ranks.count(1)
    other = sum(414 if r >= 5 else 267 for r in ranks if r >= 3)
    if singletons >= 2:
        other += (singletons*267)//2
    if not labels:
        return max(other, count*267//2 if count >= 2 else 0)
    d = tuple(pair_floor(m) for m in labels)
    low = min(min(sum(max(p, a if i == j else b) for j, p in enumerate(d))
                  for i in range(len(d))) for a, b in ((90, 267), (230, 250)))
    return max(other+low, count*267//2 if count >= 2 else 0)


def table(n, height):
    assert n in (9,10) and 354 <= height <= 550
    b = Q(height, 1000)
    assert 8*b*b > 1 and 2*b*b > Q(1, 5)
    assert Q(414, 1000)+1 < Q(141421, 100000) and Q(141421, 100000)**2 < 2
    assert (2-Q(267, 1000))**2 > 3 and (2-Q(268, 1000))**2 < 3
    assert Q(23,100)+Q(268,1000) < Q(1,2)
    # An unmarked dihedral beside at most one unmarked singleton
    # leaves a marked block of rank >= n-3 >= 6. Otherwise
    # the remaining unmarked components contain a rank >= 3
    # or a pair. Allow the case of one additional dihedral alone
    # separately: the marked rank is then at least five.
    high = Q(pair_floor(46), 1000)
    assert high + 12*b*b/7 >= 1
    assert high + b*b + Q(267,1000) >= 1
    assert high + 5*b*b/3 + Q(90,1000) >= 1
    out = {}
    for tag, axis, diag in marked(n):
        r = shape(tag)
        start = b*b*diag
        for ranks in partitions(n-r, n):
            k = ranks.count(2)
            if start+Q(block_sum(ranks, (3,)*k), 1000) >= 1:
                continue
            for labels in itertools.combinations_with_replacement(range(3, 46), k):
                if start+Q(block_sum(ranks, labels), 1000) >= 1:
                    continue
                label = iter(labels)
                choices = [[("I", next(label))] if j == 2 else [(a,j) for a in types(j)]
                           for j in ranks]
                for items in itertools.product(*choices):
                    if any(ranks[i] == ranks[i-1] and items[i] < items[i-1]
                           for i in range(1,len(ranks))):
                        continue
                    blocks = sorted((tag,*items), key=lambda z: (-shape(z), z))
                    shift = sum(map(shape, blocks[:blocks.index(tag)]))
                    name = "+".join(f"{t}{v}" for t,v in blocks)+f".{shift+axis+1}"
                    assert name not in out
                    pos, bonds = 0, []
                    for u in blocks:
                        for i,j,m in edges(u,pos):
                            bonds.append(f"{i+1}-{j+1}-{m}")
                        pos += shape(u)
                    assert pos == n
                    out[name] = " ".join(bonds)
    return out

def project(n, height, paths, archive, example):
    expected = table(n, height)
    inputs = wall.archived_hashes(archive) if archive else wall.hashes()
    lifts = control(example, inputs)
    lines = json.loads(example.read_bytes())["stdout"].splitlines()
    assert sum(v.startswith("FACET_LIFT ") for v in lines) >= 2
    covered, tried, logs = {}, set(), {}
    for path in paths:
        path = path.resolve()
        logs[str(path.relative_to(wall.ROOT))] = wall.digest(path)
        job = json.loads(path.read_bytes())
        assert job["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
        assert job["checker_sha256"] == inputs[wall.DRIVER]
        cmd = job["command"]
        assert cmd[0] == wall.DRIVER
        lines = job["stdout"].splitlines()
        meta = json.loads(lines[0])
        assert meta["input_sha256"] == inputs and meta["arguments"] == cmd[1:]
        names = cmd[1].split(",")
        assert len(set(names)) == len(names) > 0 and set(names) <= set(expected)
        opts = {}
        for arg in cmd[2:]:
            k, val = arg.split("=", 1)
            assert k not in opts and re.fullmatch(r"[0-9]+", val)
            opts[k] = int(val)
        assert opts.keys() <= set("""phase facet facet_level facet_two facet_full facet_power rotation
            b7 b8 labels slices jumps steps step_rounds step_width step_margin seconds
            fan memo depth thin fast sparse_shift interim budget cap_rounds high""".split())
        assert opts["phase"] == 5 and opts["facet"] == height
        assert all(opts.get(k, 0) in (0,1) for k in ("facet_level","facet_two","facet_full"))
        assert 0 <= opts.get("facet_power",0) <= 2
        assert 0 <= opts.get("rotation",0) <= 3
        assert opts.get("b7",607) <= 800 and opts.get("b8",6975) <= 8500
        assert opts.get("high",4096) <= 2**24 and 6 <= opts.get("labels",9) <= 20
        assert 1 <= opts.get("slices",4) <= 65536
        assert lines[-1] == "Completed geometric checks. Inspect each scope for open boxes."
        starts = [j for j,v in enumerate(lines) if v.startswith("marked ")]
        assert len(starts) == len(names)
        starts.append(len(lines)-1)
        for k, name in enumerate(names):
            tried.add(name)
            axis = int(name.split(".")[1])
            mask = (1<<n)-1
            if not opts.get("facet_full", 1):
                mask ^= 1<<(axis-1)
            a, b = starts[k], starts[k+1]
            header = f"marked {name} rank {n} axis {axis} test {height}/1000 remaining {mask} bonds"
            assert lines[a] == (header+" "+expected[name]).rstrip()
            info = re.fullmatch(
                r"facet profiles (\d+) active (\d+)/(\d+) nodes (\d+) boxes (\d+) open (\d+) "
                r"tests (\d+) shifted (\d+) exact (\d+) seconds ([0-9.e+-]+)", lines[b-2])
            assert info
            if lines[b-1] == "FACET_COVERED":
                assert b == a+3 and int(info[6]) == 0
                covered[name] = [str(path.relative_to(wall.ROOT)), int(info[4]), int(info[5])]
            else:
                assert lines[b-1] == "FACET_STOPPED"
    assert inputs == (wall.archived_hashes(archive) if archive else wall.hashes())
    return dict(status="FULL_FAMILY_COVERAGE" if covered.keys()==expected.keys() else "PARTIAL_COVERAGE",
                dimension=n, height_per_1000=height, floor7_per_1000=800, floor8_per_10000=8500,
                cases=len(expected), covered=covered, uncovered=sorted(expected.keys()-covered.keys()),
                unattempted=sorted(expected.keys()-tried), logs=logs, inputs=inputs,
                control=str(example.resolve().relative_to(wall.ROOT)), control_sha256=wall.digest(example),
                positive_lifts=lifts,
                libraries={f: wall.digest(Path(__file__).with_name(f+".py")) for f in
                           ("check_compact_wall_scope","check_compact_radius7",
                            "check_compact_radius_upper","check_compact_energy_scope")},
                source_review="pending", accepted_bounds_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("use the serial scientific watchdog with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dimension", type=int, choices=(9,10), required=True)
    p.add_argument("--height", type=int, required=True)
    p.add_argument("--control", type=Path)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--archive", type=Path)
    group.add_argument("--freeze", type=Path)
    group.add_argument("--list-domains", action="store_true")
    p.add_argument("ledgers", type=Path, nargs="*")
    args = p.parse_args()
    if args.list_domains:
        assert not args.ledgers
        print(json.dumps(list(table(args.dimension, args.height))))
        return
    assert args.ledgers and args.control
    report = project(args.dimension, args.height, args.ledgers, args.archive, args.control)
    if args.freeze:
        wall.snapshot(args.freeze, report["inputs"])
    if path := args.archive or args.freeze:
        report["archive"] = str(path.resolve().relative_to(wall.ROOT))
        report["archive_sha256"] = wall.digest(path.resolve())
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
