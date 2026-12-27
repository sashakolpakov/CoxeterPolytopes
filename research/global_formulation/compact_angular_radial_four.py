"""Four-face flux with both radial factors retained up to the polygon."""
from collections import Counter
from fractions import Fraction as Q

from . import compact_angular_weighted_four as wf
from .compact_angular_signs import combine, join

DESCRIPTION = "research/global_formulation/compact_angular_radial_four.md"
SUPPLEMENTS = (wf.DESCRIPTION, *wf.SUPPLEMENTS,
               "research/global_formulation/compact_angular_weighted_four.py",
               "research/global_formulation/compact_angular_divergence.md")


def budgets(r, c):
    """The common energy coefficient and the new second moment debit."""
    B, _ = wf.budgets(r, c)
    return B, B/2


def rows(n):
    """Additional transfer rows only. Retain the original sector comparisons."""
    assert n in (8, 9, 10)
    r = n-2
    costs = wf.heights.cost_table(n)
    price = {U: 1+sum(costs[T] for T in wf.retaining(r-2, U))
             for U in wf.series.indices(r-2)}
    table = {c: (*budgets(r, c), wf.pair.lower(r, c)) for c in range(1, r+1)}
    beta = wf.angles(n)
    factor = wf.am.up(8/wf.am.cert.PI0)
    base = combine((-16, wf.near.count(n, 4, 4)), (-5, wf.near.count(n, 4, 0)),
                   (4, wf.near.count(n, 4, 2)), (1, wf.four.upper(n)))
    polygon = {}
    for S in wf.series.indices(r):
        types = wf.retaining(r, S)
        R = sum((wf.pair.prices(T)[0] for T in types), Q())
        B, D, b = table[len(types)]
        minimum = min(price[U] for U, *_ in wf.div.channels(2, r, S))
        assert R >= b and 1 <= minimum <= 1+sum(costs[T] for T in types)
        polygon[S] = B, D, R-b, minimum

    for cash in (0, 1, 2):
        common = Counter(base)
        for U, minimum in price.items():
            use = (Q(0), Q(1), minimum)[cash]
            wf.put(common, join("div_volume", 4, *U), 16*use)
            wf.put(common, join("div_energy", 4, *U), -4*(minimum-use))
            wf.put(common, join("div_second", 4, *U), 4*(minimum-use))
        for S, (B, D, excess, minimum) in polygon.items():
            use = (Q(0), Q(1), minimum)[cash]
            wf.put(common, join("div_volume", 2, *S), -4*excess)
            wf.put(common, join("div_energy", 2, *S), -factor*use*B)
            wf.put(common, join("div_second", 2, *S), factor*use*D)
        for index, ys in enumerate(wf.SLOPES):
            out = common.copy()
            for key, (lo, hi) in beta.items():
                B, D, b = table[key[0]]
                assert B == 2*D > 0
                for j, y in zip(wf.SIZES, ys, strict=True):
                    assert 0 < y <= 1
                    q = factor*(B*y*y-D*y**4)-4*b
                    t = factor*(B*(1-2*y)-D*(1-4*y**3)/3)+4*b
                    wf.put(out, join("size_z", j, *key), q*(hi if q >= 0 else lo))
                    wf.put(out, join("size_angle", j, *key), t)
            yield "ge", join("radial_four_transfer", cash, index), {
                k: v for k, v in out.items() if v}
