"""Uniform seven-dimensional radius table above 3/4, with all thin products."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
import itertools
import json
import os
from pathlib import Path

import check_compact_wall_scope as wall


def partitions(k, ceiling=7):
    if not k:
        yield ()
    for r in range(min(k, ceiling), 0, -1):
        for rest in partitions(k-r, r):
            yield (r, *rest)


def short_partner_checks():
    """The short-wall obstruction in the two enlarged radius tables."""
    def H(v):
        return 4*v/(1-v)**2

    def T(v):
        return 4*v/(1+v)**2

    def exterior(v):
        return v*(3+v)/(1+v)**2

    assert exterior(Q(".19")) < Q(3, 7)
    assert exterior(Q(".15")) < Q(7, 16)
    assert Q(".24") < 2 and (2-Q(".24"))**2 > 3
    assert Q(3, 8) < Q(5, 12)
    f, g = Q("1.61803"), Q("1.61804")
    assert f*f < f+1 and g*g > g+1
    for r, vmax, small, large in [(5, Q(".352"), Q(".09"), Q(".091")),
                                  (6, Q(".29"), Q(".122"), Q(".123"))]:
        D = Q(2*r, r+1)
        assert small < D*f*f/4 - 1 < D*g*g/4 - 1 < large
        assert T(vmax) < D/2   # at most a simple contact
        assert large * H(vmax) * (1-D/4) < Q(1, 4)
        for j in range(1, r+1):
            cost = Q(j*(r+1-j), 2*(r+1))
            if cost >= T(vmax):
                continue
            coeff = Q(r+1-j, 2*(r+1))
            low = (coeff*f)**2/large
            high = (coeff*g)**2/small
            if (r, j) == (5, 4):
                assert low > Q(".79")
                assert cost + Q(1, 4) >= 1 or low > H(vmax)*(1-cost-Q(1, 4))
                assert low/(1+low-cost) > T(Q(".52")**2)
            else:
                assert high < cost or low > H(vmax)*(1-cost)
        # No retained native contact for a pure closing wall.
        low = 1/(4*large)
        assert low > H(vmax)*Q(3, 4)
        x = Q(".52") if r == 5 else Q(".50")
        assert low/(1+low) > T(x*x)
        if r == 6:
            assert low > H(Q(".24"))
        assert 4*x*x > 3*vmax
    assert (1+Q(".352"))**2 < 2    # sqrt(2) - 1 > .352


def table():
    short_partner_checks()
    # Prices rounded down. See compact_walls/projections.md.
    p, g = Q(267, 1000), Q(317, 1000)
    assert (2-p)**2 > 3 and (1-g*g)**2 > 8*g*g
    threshold = Q(4, 5)
    assert 3*p >= threshold and Q(1, 2)+g >= threshold
    assert Q(1, 2)+3*p/2 >= threshold

    def exclude(high, budget):
        # k >= 1-(pi/high)^2/2, with elementary pi < 22/7.
        k = 1 - Q(22, 7*high)**2/2
        # J(k) > budget, and T(budget) < the common-opposite threshold.
        assert k > 2*budget/(1+budget**2)
        assert 4-3/k**2 > 4*budget/(1+budget)**2

    exclude(19, threshold-p)
    exclude(10, (threshold-p)/2)
    omitted = {(1,)*7, (2,1,1,1,1,1), (2,2,1,1,1), (2,2,2,1), (3,1,1,1,1)}
    assert omitted == {s for s in partitions(7) if len(s) >= 5 or s[0] <= 2}
    allowed = {1: "A", 3: "ABH", 4: "ABDFH", 5: "ABD", 6: "ABDE", 7: "ABDE"}
    families = {r: [f"{a}{r}" for a in types] for r, types in allowed.items()}
    families[2] = [f"I{k}" for k in range(3, 19)]
    out = {}
    for ranks in partitions(7):
        if ranks in omitted:
            continue
        assert ranks[0] >= 3 and ranks.count(2) <= 2
        for blocks in itertools.product(*(families[r] for r in ranks)):
            if any(ranks[i] == ranks[i-1] and blocks[i][0] < blocks[i-1][0]
                   for i in range(1, len(ranks))):
                continue
            labels = [int(b[1:]) for b in blocks if b.startswith("I")]
            if len(labels) == 2 and (labels[0] > labels[1] or labels[0] >= 10):
                continue
            key = "+".join(blocks)
            assert key not in out
            out[key] = dict(dimension=7, pure=int(ranks in {(6, 1), (5, 2)}),
                            outside=7-ranks[0])
    assert len(out) == 486
    return out


def project(target, paths, archive=None):
    assert 7500 < target <= 8000 and target % 10 == 0
    expected = table()
    inputs = wall.archived_hashes(archive) if archive else wall.hashes()
    covered, regional, bindings, attempted = {}, {}, {}, set()
    for path in paths:
        path = path.resolve()
        assert path.is_relative_to(wall.ROOT/"results")
        bindings[str(path.relative_to(wall.ROOT))] = wall.digest(path)
        for key, proof in wall.audit(path, inputs, expected, 7, target, 750):
            attempted.add(key)
            if proof is None:
                continue
            if "region" not in proof:
                covered[key] = proof
                continue
            cut = proof["cutoff"]
            route = wall.parse_region(proof["region"], 7, cut)
            regional.setdefault((key, cut, proof["half"]), {})[route] = proof
    for (key, cut, half), leaves in regional.items():
        group = wall.join_regions(leaves)
        if group and key not in covered:
            covered[key] = dict(regions=group, cutoff=cut, half=half,
                                **{k: sum(p[k] for p in group)
                                   for k in ("boxes", "nodes", "checked_prices")})
    assert inputs == (wall.archived_hashes(archive) if archive else wall.hashes())
    return dict(status=("FULL_FAMILY_COVERAGE" if covered.keys()==expected.keys()
                        else "PARTIAL_COVERAGE"), dimension=7, energy_per_10000=target,
                cases=len(expected), covered=covered, uncovered=sorted(expected.keys()-covered.keys()),
                unattempted=sorted(expected.keys()-attempted), inputs=inputs, ledgers=bindings,
                scope_checker_sha256=wall.digest(Path(wall.__file__)),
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
