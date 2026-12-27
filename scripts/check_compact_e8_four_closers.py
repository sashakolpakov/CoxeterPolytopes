"""Check four active closing facets against the two endpoint partitions and one Lorentz plane."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
import json
import os
from pathlib import Path
import sys

from check_compact_e8_exterior_cover import ALL, NODES, bits, append_wall
from solve_compact_distance_lp import ROOT, inherited_lock


S = 1 << 42
FULL = (1 << 16)-1
MASKS = "results/compact_e8_exterior_cover_20261225.json"
TWO = "results/compact_e8_two_closers_20261225.json"
NOTE = "research/global_formulation/compact_e8_four_closers.md"
ZERO = (0, 0)
ONE = (S, S)


def up(a, b):
    return -(-a // b)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def times(a, b):
    assert min(a[0], b[0]) >= 0
    return a[0]*b[0]//S, up(a[1]*b[1], S)


def root(a):
    assert a[0] >= 0
    return isqrt(a[0]*S), isqrt(a[1]*S)+1


def overlap(a, b):
    lo = max(a[0], b[0])
    finite = [v for v in (a[1], b[1]) if v is not None]
    hi = min(finite) if finite else None
    return (lo, hi) if hi is None or lo <= hi else None


def contacts():
    two, three, five = (root((k*S, k*S)) for k in (2,3,5))
    return {0:(S,None), 2:ZERO, 3:(S//2,S//2), 4:(two[0]//2,up(two[1],2)),
            5:((S+five[0])//4, up(S+five[1],4)), 6:(three[0]//2,up(three[1],2)),
            7:(9*S//10,S)}


WEIGHT = contacts()


def length_point(d, a, b):
    d, a, b = (d,d), (a,a), (b,b)
    numerator = add(times(a,b), root(times(add(d,times(a,a)), add(d,times(b,b)))))
    return numerator[0]*S//d[0], up(numerator[1]*S,d[0])


def lengths(d, a, b):
    low = length_point(d[1], a[0], b[0])[0]
    high = (None if a[1] is None or b[1] is None
            else length_point(d[0], a[1], b[1])[1])
    return max(S,low), high


@dataclass(frozen=True)
class Wall:
    labels: tuple
    end: tuple
    d: tuple
    h: tuple


def describe(w):
    return dict(labels=w.labels, end_labels=w.end, h_dyadic=w.h) if w else {"old_contacts":"unrestricted singleton"}


def compatible_pair(u, v, h, cross):
    bounds = None
    for end in (0,1):
        a = height(u, end, h)
        b = height(v, end, h)
        if a is None or b is None:
            return False
        if a[1] is None or b[1] is None:
            continue
        time = root(times(add(u.d,times(a,a)), add(v.d,times(b,b))))
        ab = add(cross(u.labels, v.labels), times(a,b))
        interval = ab[0]-time[1], ab[1]-time[0]
        bounds = overlap(bounds,interval) if bounds else interval
        if bounds is None:
            return False
    if bounds is None:
        return True
    # The same inner product at both ends must be an ordinary or dotted bond.
    return (bounds[0] <= -S or any(overlap(bounds, (-w[1],-w[0])) is not None
            for m,w in WEIGHT.items() if m))


def predicted(d, h, b):
    # sqrt((D+b^2)(h^2-1)) - h*b, monotone + in D,h, decreasing in b.
    hh = times((h,h),(h,h))
    factor = max(0,hh[0]-S), max(0,hh[1]-S)
    y = root(times(add((d,d),times((b,b),(b,b))), factor))
    hb = times((h,h),(b,b))
    return y[0]-hb[1], y[1]-hb[0]


@cache
def height(w, end, h):
    known = WEIGHT[w.end[end]]
    other = WEIGHT[w.end[1-end]]
    low = 0 if other[1] is None else max(0,predicted(w.d[0],h[0],other[1])[0])
    high = None if h[1] is None else predicted(w.d[1],h[1],other[0])[1]
    return overlap(known, (low,high))


def search(cases, groups, cap, cross):
    """Existence in the interval tests. Keep one witness per exact bit partition."""
    reasons = Counter()
    survivors = []
    forbidden = []

    @cache
    def pair(u,v,h):
        return compatible_pair(u,v,h,cross)

    for group in groups:
        group = tuple(sorted(group, key=lambda mask:len(cases[mask])))

        def visit(ix, h, walls, selected):
            if ix == len(group):
                return dict(h_dyadic=h, walls=[describe(w) for w in selected])
            for w in cases[group[ix]]:
                if w is None:
                    valid = visit(ix+1,h,walls,(*selected,None))
                else:
                    joint = overlap(h,w.h)
                    if joint is None:
                        reasons["inconsistent_common_length"] += 1
                        continue
                    all_walls = (*walls,w)
                    if any(height(z,e,joint) is None for z in all_walls for e in (0,1)):
                        reasons["inconsistent_endpoint_contacts"] += 1
                        continue
                    if not all(pair(a,b,joint) for a,b in combinations(all_walls,2)):
                        reasons["inconsistent_mutual_gram"] += 1
                        continue
                    valid = visit(ix+1,joint,all_walls,(*selected,w))
                if valid is not None:
                    return valid
            return None

        possible = visit(0,(S,cap),(),())
        if possible is None:
            forbidden.append(group)
        else:
            survivors.append(dict(partition=group, **possible))
    return dict(excluded_partitions=forbidden, surviving_partitions=survivors,
                candidates_pruned=dict(reasons))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = (ROOT / parser.parse_args().output).resolve()
    if not out.is_relative_to(ROOT/"results") or out.exists():
        raise ValueError("Use a fresh results file")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_angular_extension as ext
    from research.global_formulation import compact_endpoint_reach as core
    from research.global_formulation import compact_angular_incidence as incidence
    receipt = json.loads((ROOT/MASKS).read_bytes())
    two = json.loads((ROOT/TWO).read_bytes())
    assert two["distinct_closing_facets_per_endpoint_at_least"] == 3
    files = {MASKS,TWO,NOTE,str(Path(__file__).resolve().relative_to(ROOT)),
             "research/global_formulation/compact_e8_two_end.md", *two["source_bindings"]}

    def pins():
        return {p:sha256((ROOT/p).read_bytes()).hexdigest() for p in sorted(files)}

    before = pins()
    assert all(before[p] == digest for p,digest in two["source_bindings"].items())
    old = incidence.labels(("E",8))
    inv = core.inverse(old)
    assert all(x.denominator == 1 and x > 0 for row in inv for x in row)
    ci = tuple(tuple(int(x) for x in row) for row in inv)
    known = defaultdict(set)
    for row in receipt["mask_pairs"]:
        known[row["free"]].add(row["paid"])
    old_deletions = {j:core.omit(old,j) for j in NODES}

    @cache
    def deleted(j, labels, end):
        d = append_wall(old_deletions[j], labels[:j]+labels[j+1:])
        if end != 2:
            d = append_wall(d,(2,)*7+(end,))
        return ext.spherical(d)

    @cache
    def cross(u, v):
        lo = hi = 0
        for i,a in enumerate(u):
            for j,b in enumerate(v):
                if a == 2 or b == 2:
                    continue
                c = times(WEIGHT[a],WEIGHT[b])
                lo += ci[i][j]*c[0]
                hi += ci[i][j]*c[1]
        return lo,hi

    wide = {}
    old_types = set()
    for free in known:
        if free.bit_count() < 2:
            continue
        required = [j for j in NODES if (1 << j) & free]
        # In each mandatory spherical deletion, erasing other contacts
        # preserves sphericity. Enumerate only labels that pass singly.
        pools = []
        for i in NODES:
            pools.append([m for m in (2,3,4,5) if all(deleted(j,tuple(m if k == i else 2 for k in NODES),2)
                          for j in required)])
        for lab in product(*pools):
            if lab in old_types or all(m == 2 for m in lab):
                continue
            old_types.add(lab)
            active = bits(j for j in NODES if deleted(j,lab,2))
            if active.bit_count() >= 2 and active in known:
                wide[lab] = active
    for i in NODES:
        near = [j for j in NODES if old[i][j] == 3]
        if len(near) != 1:
            continue
        j, = near
        for high, neighbor in product((6,7),(2,3,4,5)):
            lab = tuple(high if k == i else neighbor if k == j else 2 for k in NODES)
            free = bits(k for k in NODES if deleted(k,lab,2))
            assert free & ~((1 << i)|(1 << j)) == 0
            if free.bit_count() == 2:
                wide[lab] = free

    cases = defaultdict(list)
    for i in NODES:
        one = 1 << i
        for mask in (one,one<<8,one|(one<<8)):
            cases[mask].append(None)
    counts = Counter()
    for lab,free in wide.items():
        masks = {m:(0 if m == 0 else bits(j for j in NODES if free & (1<<j) and deleted(j,lab,m)))
                 for m in WEIGHT}
        for l,r in product(WEIGHT, repeat=2):
            if l == r == 2:
                continue
            a,b = masks[l], masks[r]
            if (a|b).bit_count() < 2:
                continue
            # In the finite old cube, the previous exact Lanner test
            # contains the paid mask of each compact-compatible end.
            if max(lab) <= 5 and any(mask not in known[free] for m,mask in ((l,a),(r,b)) if m != 2 and mask):
                continue
            assert a & b in (a,b)
            q = cross(lab,lab)
            d = q[0]-S, q[1]-S
            if d[1] <= 0:
                continue
            # Every actual E8 exterior projection has D >= phi > 1.
            d = max(S,d[0]),d[1]
            if d[0] > d[1]:
                continue
            h = lengths(d,WEIGHT[l],WEIGHT[r])
            cases[a|(b<<8)].append(Wall(lab,(l,r),d,h))
            counts["wide_wall_and_end_label_choices"] += 1
    partitions = []

    def complete(left, path):
        if len(path) == 4:
            if not left and all(sum(bool(mask & (ALL<<e)) for mask in path) >= 3 for e in (0,8)):
                # Interchanging both ends gives the same geometric check.
                rev = tuple(sorted(((m & ALL)<<8)|(m>>8) for m in path))
                if tuple(sorted(path)) <= rev:
                    partitions.append(tuple(sorted(path)))
            return
        if not left:
            return
        first = left & -left
        for mask in cases:
            if mask & first and mask & left == mask:
                complete(left ^ mask, (*path,mask))

    complete(FULL, ())
    assert len(set(partitions)) == len(partitions)
    partitions.sort()
    unrestricted = search(cases,partitions,None,cross)
    short = search(cases,partitions,up(13*S,12),cross)
    assert {tuple(sorted(x["partition"])) for x in short["surviving_partitions"]} <= {
           tuple(sorted(x["partition"])) for x in unrestricted["surviving_partitions"]}
    # Known H8 one-endpoint finite pair, exact physical product zero.
    l = (2,2,2,2,5,2,2,2)
    m = (2,2,2,2,2,2,5,2)
    assert len(receipt["h8_one_anchor_controls"]) == 2
    assert all(set(v["closed_axis_masks"].values()) == {30,97,128} for v in receipt["h8_one_anchor_controls"])
    gram = json.loads((ROOT/"data/known_examples/bugaenko_compact_h8.json").read_bytes())["coxeter_relations"]
    assert gram[0][8] == 2
    p,q = cross(l,l),cross(m,m)
    ab = cross(l,m)
    tim = root(times((p[0]-S,p[1]-S),(q[0]-S,q[1]-S)))
    assert ab[0]-tim[1] <= 0 <= ab[1]-tim[0]
    # Repeat the actual excluded two-wall interval to catch a sign error.
    mixed = (2,2,2,2,2,2,4,3)
    def at_zero(labels):
        q = cross(labels,labels)
        return Wall(labels,(2,0),(q[0]-S,q[1]-S),(S,None))
    assert not compatible_pair(at_zero(l),at_zero(mixed),(S,None),cross)
    results = dict(status="EXACT_FOUR_ACTIVE_E8_FACET_NECESSARY_TESTS", source_bindings=before,
                   dyadic_denominator=S, old_label_symbols={"7":"every order at least 7","0":"dotted end"},
                   continued_counts=dict(counts), tracked_spatial_label_arrays=len(wide), mask_partitions_up_to_reversal=len(partitions),
                   unrestricted=unrestricted, cosh_edge_at_most_thirteen_twelfths=short,
                   h8_reference_mutual_product_zero_enclosure=[ab[0]-tim[1],ab[1]-tim[0]],
                   accepted_bounds_changed=False)
    assert pins() == before
    with out.open("x") as stream:
        json.dump(results,stream,indent=2)
        stream.write("\n")
    print(results["status"],len(partitions),"partitions;",len(unrestricted["surviving_partitions"]),"unrestricted;",
          len(short["surviving_partitions"]),"short survivors",flush=True)


if __name__ == "__main__":
    main()
