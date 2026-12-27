"""The two angles of parallelism at a corner, summed with shared side heights."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import sys

from . import compact_angular_coshes as coshes, compact_angular_flux_control as bulk
from . import compact_angular_dual as cert, compact_angular_length as length
from .compact_angular_signs import join

DESCRIPTION = "research/global_formulation/compact_angular_parallelism.md"
SUPPLEMENTS = tuple("research/global_formulation/compact_angular_"+s for s in (
    "corner_lengths.md", "coshes.py", "coshes.md", "length.py", "length.md",
    "flux_control.py", "flux_balance.md", "dual.py", "sizes.md", "signs.py"))
PRICES = (Q(2, 3), Q(5, 6), Q(1))
TANGENTS = (Q(0), Q(1, 6), Q(1, 4), Q(1, 3), Q(5, 12), Q(1, 2), Q(2, 3), Q(4, 5))
GRID = 10**10


@lru_cache(None)
def angular_cap(k, w):
    """Upper endpoint of 2 asin sqrt((1-k)/(1+w))."""
    if k+w == 0:
        return cert.PI1
    return 2*cert.atan(cert.root((1-k)/(k+w), True))[1]


@lru_cache(None)
def tangent(mu, s):
    """Lower coefficients on H^2 and e, with -mu/s on X^2."""
    assert 0 < mu <= 1 and 0 < s < 1
    u = mu*(1-s*s)
    arc = 2*cert.atan(u/(1+cert.root(1-u*u, True)))[0]
    d = length.logs((1+cert.root(1-u*u))/u)[0]
    return arc+mu*s, mu*(d-2*length.atanh(s)), -mu/s


@lru_cache(None)
def prices(size, k, mu, target):
    assert 0 <= k < 1 and size in (4, 5)
    w = k if size == 4 else Q(1)
    if target:
        s = target
    else:
        # Equal side lengths, equal end heights and threshold angle.
        y = cert.root(1+k)*(cert.root(1+w)+cert.root(k+w))/(1-k)
        s = max(Q(1, 12), cert.floor((y-1)/(y+1), 10**6))
    a, d, b = tangent(mu, s)
    d += mu*length.logs((1+k)/(1-k))[0]/2
    full = angular_cap(k, w)
    free = angular_cap(k, Q()) if size == 4 else full
    return tuple(cert.ceil(x, GRID) for x in (
        full-2*a-2*d, free-2*a-d-b, free-2*a-2*b))


def rows(n):
    assert n in (8, 9, 10)
    classes = defaultdict(list)
    for key, lower, _ in coshes.intervals(n):
        classes[key[0]].append((key, Q(lower)))
    for size in (4, 5):
        for r, group in sorted(classes.items()):
            seen = set()
            for a, mu in enumerate(PRICES):
                for i, s in enumerate(TANGENTS):
                    row = {}
                    for key, l in group:
                        coeff = prices(size, l, mu, s)
                        for field, v in zip(("z", "b", "c"), coeff, strict=True):
                            if v:
                                row[join("size", field, size, *key)] = v
                    signature = tuple(row.items())
                    if signature not in seen:
                        seen.add(signature)
                        yield "ge", join("parallelism", size, r, a, i), row


def control(fixture):
    return bulk.evaluate(fixture, (sys.modules[__name__],))
