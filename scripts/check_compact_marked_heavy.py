"""Check the marked facet comparison, including a shared height on every heavy ridge.

The underlying domain, C++ price checker, and H8 controls are unchanged.
See research/global_formulation/compact_walls/marked_ridges.md.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path

import check_compact_marked_scope as mark
import check_compact_wall_scope as wall


def restrictions(name, n, height):
    raw, position = name.split(".")
    components = [(s[0], int(s[1:])) for s in raw.split("+")]
    start = 0
    unmarked = []
    diag = None
    for tag in components:
        end = start + mark.shape(tag)
        if start < int(position) <= end:
            diag = dict(mark.marks(tag))[int(position)-1-start]
        else:
            unmarked.append(tag)
        start = end
    assert start == n and diag is not None
    b2 = Q(height, 1000)**2
    cap2 = Q(11, 20)**2
    ridge = Q(1, 5) if n == 9 else Q(3, 20)
    labels = tuple(v for t, v in unmarked if t == "I")
    ranks = tuple(map(mark.shape, unmarked))
    # At q the mark a has squared price diag*a^2. Every disjoint
    # dihedral with a multiple bond has energy v <= a^2*ridge/b^2.
    # The least dihedral and the other ones use the same alternative
    # as in the original unmarked price, on these very occurrences.
    priced = Q(mark.block_sum(ranks, labels), 1000)
    assert diag*b2 + priced < 1
    if not any(m >= 4 for m in labels):
        return None
    other = tuple(r for r in ranks if r != 2)
    floor = Q(mark.block_sum(other, ()), 1000)
    failures = []
    for least in range(len(labels)):
        for low, high in ((90, 267), (230, 250)):
            prices = [max(mark.pair_floor(m), low if i == least else high)
                      for i, m in enumerate(labels)]
            v = Q(max(t for t, m in zip(prices, labels) if m >= 4), 1000)
            forced = b2 * max(1, v/ridge)
            cost = max(priced, floor + Q(sum(prices), 1000))
            if forced >= cap2:
                failures.append("facet")
            elif forced*diag + cost >= 1:
                failures.append("energy")
            else:
                return None
    return "+".join(sorted(set(failures)))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("use the scientific watchdog with assertions")
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--dimension", type=int, required=True, choices=(9, 10))
    ap.add_argument("--height", type=int, required=True)
    ap.add_argument("--control", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--archive", type=Path)
    ap.add_argument("ledgers", type=Path, nargs="*")
    args = ap.parse_args()
    target = args.output.resolve()
    assert target.is_relative_to(wall.ROOT/"results") and not target.exists()
    n, h = args.dimension, args.height
    notes = ("compact_marked_wall.md", "compact_walls/marked_ridges.md",
             "compact_walls/projections.md", "compact_walls/simple_pair.md")
    def binding():
        paths = [Path(__file__).resolve(), Path(mark.__file__).resolve()]
        paths.extend(wall.ROOT/"research/global_formulation"/p for p in notes)
        return {str(p.relative_to(wall.ROOT)): wall.digest(p) for p in paths}
    before = binding()
    proof = mark.project(n, h, args.ledgers, args.archive, args.control)
    if args.archive:
        proof.update(archive=str(args.archive), archive_sha256=wall.digest(args.archive))
    skipped = {}
    keep = []
    for name in proof["uncovered"]:
        reason = restrictions(name, n, h)
        if reason:
            skipped[name] = reason
        else:
            keep.append(name)
    assert len(keep)+len(skipped)+len(proof["covered"]) == proof["cases"]
    untried = set(proof["unattempted"])
    assert before == binding()
    proof.update(status="PARTIAL_COVERAGE" if keep else "FULL_FAMILY_COVERAGE",
                 uncovered=keep, unattempted=sorted(untried.intersection(keep)),
                 ridge_prices=skipped, sources=before)
    with target.open("x") as output:
        json.dump(proof, output, sort_keys=True, indent=2)
        output.write("\n")
    report = json.loads(target.read_bytes())
    assert report == proof
    print(json.dumps(dict(status=proof["status"], dimension=n, height=h, cases=proof["cases"],
                          local=len(proof["covered"]), ridge=len(skipped),
                          uncovered=len(keep), unattempted=len(proof["unattempted"]),
                          output=str(target.relative_to(wall.ROOT)), sha256=wall.digest(target),
                          first=keep[:8], attempted_open=sorted(set(keep)-untried)[:20])))


if __name__ == "__main__":
    main()
