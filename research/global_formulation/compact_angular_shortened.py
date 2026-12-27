"""Cauchy and product bounds after removing the neighboring angle radii."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import sys

from . import compact_angular_corner_lengths as lengths
from .compact_angular_dual import ceil, root
from .compact_angular_model import join

DESCRIPTION = "research/global_formulation/compact_angular_shortened.md"
SUPPLEMENTS = (*lengths.SUPPLEMENTS, lengths.DESCRIPTION,
               "research/global_formulation/compact_angular_corner_lengths.py",
               "research/global_formulation/compact_angular_unequal.md",
               "research/global_formulation/compact_angular_unequal.py")
FIELDS = ("z", "b", "c", "width")


def product(h, inside):
    """Lower coefficients on z,b,c,width for twice the side product."""
    if not h:
        return -1, 0, 0, 1
    if inside and h < 1:
        return 0, -h, 1/h-h, 0
    return 0, 0, 0, 0


@lru_cache(None)
def cauchy(size, k):
    """Upper costs before subtracting a lower charge on twice the product."""
    assert size in (4, 5) and 0 <= k < 1
    w = Q(size == 5)
    A = (2-root(1-k*k, True))*root((1+w)/(1-k))/2
    p = max(Q(1), (root(1+w)+root(k+w))/root(1+k, True))
    extra = 2*(root(1+k)-1) if size == 4 else Q()
    z = 2-4*A-k*(p-1/p)-extra
    return (z, 3-A, 4, 0), A+k*root(w/(1+k))


def rows(n):
    """Sum each comparison over entire polygons with a fixed retaining count."""
    assert n in (8, 9, 10)
    groups = defaultdict(list)
    for key, l, h in lengths.coshes.intervals(n):
        assert (h == 0) == (key[2] == 0)
        groups[key[0]].append((key, Q(l), Q(h)))
    for size in (4, 5):
        for r, group in sorted(groups.items()):
            seen = set()
            tags = ("cauchy",) if size == 4 else ("cauchy", *range(len(lengths.TANGENTS)))
            for tag in tags:
                for inside in (False, True):
                    row = {}
                    for key, k, h in group:
                        if tag == "cauchy":
                            costs, price = cauchy(size, k)
                        else:
                            costs = (*lengths.prices(size, k, lengths.TANGENTS[tag]), 0)
                            price = root(1/(1+k))/2
                        for field, a, b in zip(FIELDS, costs, product(h, inside), strict=True):
                            coeff = ceil(a-price*b, 10**10)
                            if coeff:
                                row[join("size", field, size, *key)] = coeff
                    signature = tuple(row.items())
                    if signature not in seen:
                        seen.add(signature)
                        yield "ge", join("shortened", size, r, tag, int(inside)), row


def control(fixture):
    return lengths.bulk.evaluate(fixture, (sys.modules[__name__],))
