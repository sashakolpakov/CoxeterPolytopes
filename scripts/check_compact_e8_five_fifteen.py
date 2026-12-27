"""Five active E8 closers at fifteen facets, with named long-tip owners and dotted degrees."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache, lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
import sys

import check_compact_e8_four_closers as four
from check_compact_e8_exterior_cover import ALL, NODES, append_wall, bits
from solve_compact_distance_lp import ROOT, inherited_lock


BASE = "results/compact_e8_four_closers_20261225.json"
LOW_FACETS = "results/compact_e8_fifteen_facets_20261225.json"
DOTTED = "results/compact_fifteen_determinants_20261225.json"
NOTE = "research/global_formulation/compact_e8_five_fifteen.md"
LONG = 1 << 4
PURE_FIVE = (2,2,2,2,5,2,2,2)


def crop(mask):
    return mask & ALL, mask >> 8


def reverse(mask):
    a,b = crop(mask)
    return b | (a << 8)


def partitions(masks):
    by_bit = {1<<i: [m for m in masks if (1<<i) & m] for i in range(16)}
    groups = []

    def hit(left, chosen):
        if len(chosen) == 5:
            seq = tuple(sorted(chosen))
            if not left and seq <= tuple(sorted(map(reverse,seq))) and all(
                    sum(bool(m & (ALL<<e)) for m in seq) >= 3 for e in (0,8)):
                groups.append(seq)
            return
        if not left or left.bit_count() < 5-len(chosen):
            return
        for m in by_bit[left & -left]:
            if left & m == m:
                hit(left ^ m, (*chosen,m))
    hit(four.FULL,())
    assert len(groups) == len(set(groups))
    return sorted(groups)


def labels_at_spherical_deletions(old, core, spherical):
    """Construct the returning wall by extending an already spherical deletion."""
    rows = set()
    for j in NODES:
        keep = tuple(i for i in NODES if i != j)
        cut = core.sub(old,keep)
        word = [2]*7

        def extend(start):
            # Every partial diagram passed down to this call is spherical.
            for missing in (2,3,4,5,6,7):
                rows.add(tuple((*word[:j],missing,*word[j:])))
            for i in range(start,len(keep)):
                for m in (3,4,5,6,7):
                    word[i] = m
                    if spherical(append_wall(cut,tuple(word))):
                        extend(i+1)
                word[i] = 2
        extend(0)
    return rows


def catalogue(old, core, spherical, prior):
    source = labels_at_spherical_deletions(old,core,spherical)
    c = core.inverse(old)
    assert all(q.denominator == 1 and q > 0 for row in c for q in row)
    inv = tuple(tuple(int(q) for q in row) for row in c)
    known = defaultdict(set)
    for row in prior["mask_pairs"]:
        known[row["free"]].add(row["paid"])

    @cache
    def cross(left,right):
        lo = hi = 0
        for i,a in enumerate(left):
            for j,b in enumerate(right):
                if a == 2 or b == 2:
                    continue
                p = four.times(four.WEIGHT[a],four.WEIGHT[b])
                lo += inv[i][j]*p[0]
                hi += inv[i][j]*p[1]
        return lo,hi

    wide = defaultdict(list)
    pure = defaultdict(list)
    raw_wide = set()
    for lab in sorted(source):
        if all(m == 2 for m in lab):
            continue
        gram = append_wall(old,lab)
        cuts = [core.omit(gram,j) for j in NODES]
        free = bits(j for j in NODES if spherical(cuts[j]))
        if free.bit_count() < 2 or free not in known:
            continue
        raw_wide.add(lab)
        masks = {0:0, 2:free}
        for m in (3,4,5,6,7):
            masks[m] = bits(j for j in NODES if free & (1 << j) and spherical(append_wall(cuts[j], (2,)*7+(m,))))
        q = cross(lab,lab)
        d = max(four.S,q[0]-four.S),q[1]-four.S
        if d[0] > d[1]:
            continue
        for a,b in product(masks,repeat=2):
            if a == b == 2:
                continue
            l,r = masks[a],masks[b]
            if (max(lab) <= 5 and any(k and m != 2 and k not in known[free] for k,m in ((l,a),(r,b)))):
                continue
            assert (l & r) in (l,r)
            owns_long = bool((l|r) & LONG)
            if owns_long:
                if lab != PURE_FIVE or not l & r & LONG:
                    continue
                dest = pure
            elif (l|r).bit_count() >= 2:
                dest = wide
            else:
                continue
            h = four.lengths(d,four.WEIGHT[a],four.WEIGHT[b])
            dest[l | (r<<8)].append(four.Wall(lab,(a,b),d,h))
    return wide,pure,cross,raw_wide


def search(groups, options, mode, cross):
    n_long_dots = {"shared_five":0,"shared_dotted":1,"distinct_dotted":2}[mode]
    # Indexed physical graph, endpoint walls at 0,1 and five exteriors at 2..6.
    # The old long-tip wall is 7; no other old incidence is charged unless known.
    reasons = Counter()
    kept = []
    eliminated = []
    examples = []

    @lru_cache(maxsize=150000)
    def pair(u,v,h):
        if not four.compatible_pair(u,v,h,cross):
            return False,False,False
        # An upper bound <= -1 forces a dotted original pair in a compact chamber.
        upper = None
        for e in (0,1):
            a,b = four.height(u,e,h),four.height(v,e,h)
            if a is None or b is None:
                return False,False,False
            if a[1] is not None and b[1] is not None:
                ab = four.add(cross(u.labels,v.labels),four.times(a,b))
                dt = four.root(four.times(four.add(u.d,four.times(a,a)),four.add(v.d,four.times(b,b))))
                estimate = ab[1]-dt[0]
                upper = estimate if upper is None else min(upper,estimate)
        other = v if u.labels == PURE_FIVE else (u if v.labels == PURE_FIVE else None)
        misses = other is not None and (other.labels[4] >= 4 or upper is not None and (
                    upper < -four.S//2 or (other.labels[4] > 2 and upper < 0)))
        return True, upper is not None and upper <= -four.S, misses

    for group in groups:
        order = tuple(sorted(group,key=lambda m:len(options[m])))
        required = [(0,1)]
        if n_long_dots:
            required += [(i+2,7) for i,m in enumerate(order) if (m|reverse(m)) & LONG]
        assert len(required) == 1+n_long_dots

        def choose(index,h,choice,track):
            if index == 5:
                return choice,h
            for w in options[order[index]]:
                if w is None:
                    sol = choose(index+1,h,(*choice,w),track)
                else:
                    joint = four.overlap(w.h,h)
                    if joint is None:
                        reasons["inconsistent_common_length"] += 1
                        continue
                    items = (*track,(index+2,w))
                    if any(four.height(z,e,joint) is None for _,z in items for e in (0,1)):
                        reasons["inconsistent_end_contact"] += 1
                        continue
                    edges = required + [(i,e) for i,z in items for e in (0,1) if z.end[e] == 0]
                    missed_section = 0
                    ok = True
                    for (i,u),(j,v) in combinations(items,2):
                        possible, dotted, misses = pair(u,v,joint)
                        if not possible:
                            reasons["forbidden_mutual_product"] += 1
                            ok = False
                            break
                        if dotted:
                            edges.append((i,j))
                        missed_section += int(misses)
                    if not ok:
                        continue
                    deg = Counter(t for edge in edges for t in edge)
                    invalid = len(edges) > 5 or max(deg.values()) > 2
                    if len(edges) == 5:
                        degree_two = {v for v,d in deg.items() if d == 2}
                        supported = {v for i,j in edges if i in degree_two and j in degree_two for v in (i,j)}
                        invalid |= len(degree_two) < 2 or supported != degree_two
                    if invalid:
                        reasons["forced_dotted_graph"] += 1
                        continue
                    if mode == "shared_five":
                        shared = next((z for _,z in items if z.labels == PURE_FIVE),None)
                        if shared:
                            if missed_section + sum(m >= 4 for m in shared.end) > 1:
                                reasons["two_facets_miss_the_seven_section"] += 1
                                continue
                    sol = choose(index+1,joint,(*choice,w),items)
                if sol is not None:
                    return sol
            return None

        sol = choose(0,(four.S,None),(),())
        if sol is None:
            eliminated.append(group)
        else:
            kept.append(group)
            if len(examples) < 3:
                choice,h = sol
                examples.append(dict(partition_in_wall_order=order,common_h_dyadic=h,
                                     tracked_walls=[four.describe(w) for w in choice]))
    return dict(partitions=len(groups), excluded=len(eliminated), survivors=len(kept),
                excluded_partitions=eliminated, surviving_partitions=kept, examples=examples,
                candidates_pruned=dict(reasons))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    out = (ROOT/parser.parse_args().output).resolve()
    if not out.is_relative_to(ROOT/"results") or out.exists():
        raise ValueError("Use a fresh results path")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_angular_extension as ext
    from research.global_formulation import compact_angular_incidence as incidence
    from research.global_formulation import compact_endpoint_reach as core

    receipts = {p:json.loads((ROOT/p).read_bytes()) for p in (BASE,LOW_FACETS,DOTTED)}
    sources = {p:h for rec in receipts.values() for p,h in rec["source_bindings"].items()}
    sources_to_pin = set(sources) | {*receipts,NOTE,str(Path(__file__).resolve().relative_to(ROOT)),
                                    "research/global_formulation/compact_e8_five_closers.md"}

    def pins():
        return {p:sha256((ROOT/p).read_bytes()).hexdigest() for p in sorted(sources_to_pin)}

    before = pins()
    assert all(before[p] == h for p,h in sources.items())
    assert not receipts[BASE]["unrestricted"]["surviving_partitions"]
    prior = json.loads((ROOT/four.MASKS).read_bytes())
    wide,pure,cross,raw = catalogue(incidence.labels(("E",8)),core,ext.spherical,prior)
    assert len(raw) == receipts[BASE]["tracked_spatial_label_arrays"]
    assert (LONG | (LONG << 8)) in pure
    base = {mask:list(values) for mask,values in wide.items()}
    for j in NODES:
        if j != 4:
            bit = 1 << j
            for mask in (bit,bit<<8,bit|(bit<<8)):
                assert mask not in base
                base[mask] = [None]
    families = {}
    for mode in ("shared_five","shared_dotted","distinct_dotted"):
        options = dict(base)
        if mode == "shared_five":
            options.update(pure)
        elif mode == "shared_dotted":
            options[LONG | (LONG<<8)] = [None]
        else:
            options[LONG] = options[LONG<<8] = [None]
        groups = partitions(options)
        families[mode] = search(groups,options,mode,cross)
        four.height.cache_clear()
    records = dict(status="EXACT_FIVE_ACTIVE_E8_N15_BRANCH_SCREEN", source_bindings=before, dyadic_denominator=four.S,
                   wide_old_label_arrays_reconstructed=len(raw), dyadic_local_determinants_on_all_tracked_walls=True,
                   families=families, accepted_bounds_changed=False)
    assert pins() == before
    with out.open("x") as stream:
        json.dump(records,stream,indent=2)
        stream.write("\n")
    print(records["status"],{mode:(r["partitions"],r["survivors"]) for mode,r in families.items()},flush=True)


if __name__ == "__main__":
    main()
