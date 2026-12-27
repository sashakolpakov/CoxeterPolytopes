"""Two adjacent edge lengths with the neighbor radii removed, in one polygon."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import sys

from . import compact_angular_coshes as coshes, compact_angular_flux_control as bulk
from .compact_angular_dual import ceil, root
from .compact_angular_signs import join

DESCRIPTION = "research/global_formulation/compact_angular_corner_lengths.md"
SUPPLEMENTS = (coshes.DESCRIPTION, *("research/global_formulation/compact_angular_"+f
    for f in ("coshes.py", "disks.md", "endpoint_prices.md", "speed.md", "sizes.md",
              "flux_control.py", "flux_balance.md", "dual.py", "signs.py")))
TANGENTS = tuple(Q(a, 60) for a in (5, 10, 15, 20, 24, 30)) + (None,)


@lru_cache(None)
def prices(size, lower, target):
    """Return upper coefficients on z,b,c. Use the same e on both ends."""
    k = Q(lower)
    assert 0 <= k < 1 and size in (4, 5)
    p = 1+root(2*(k if size == 4 else Q(1))/(1+k))
    # f is the floor on half the sum of the two shortened lengths.
    # sinh(f) >= (p-1/p)/2, including k=0 on a quadrilateral.
    charge = (p-1/p)/2
    t = target if target is not None else max(Q(1, 12), (p-1)/(p+1))
    s = (k+t)/(1+k*t)
    assert 0 < s < 1
    a = ((1+k*k)*s/2-k)/(1-k*k)
    b = ((1+k*k)*(s+1/s)/2-2*k)/(1-k*k)
    assert b >= 0
    return tuple(ceil(x, 10**10) for x in (2*a-charge, a+b, 2*b))


def rows(n):
    assert n in (8, 9, 10)
    keys = defaultdict(list)
    for key, lower, _ in coshes.intervals(n):
        keys[key[0]].append((key, lower))
    for size in (4, 5):
        for r, group in sorted(keys.items()):
            seen = set()
            for idx, target in enumerate(TANGENTS):
                row = {}
                for key, lower in group:
                    coeff = prices(size, lower, target)
                    for field, value in zip(("z", "b", "c"), coeff, strict=True):
                        if value:
                            row[join("size", field, size, *key)] = value
                signature = tuple(row.items())
                if signature not in seen:
                    seen.add(signature)
                    yield "ge", join("corner_lengths", size, r, idx), row


def control(fixture):
    return bulk.evaluate(fixture, (sys.modules[__name__],))
