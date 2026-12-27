"""Price a retained branch against its actual supply at the other endpoint."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_rank_prices as prices
from .compact_angular_rank_prices import rx
from .compact_angular_rank_exchange import rp, join, var, combine

DESCRIPTION = "research/global_formulation/compact_angular_branch_prices.md"
SUPPLEMENTS = (prices.DESCRIPTION, *prices.SUPPLEMENTS,
               "research/global_formulation/compact_angular_rank_prices.py")


@lru_cache(None)
def supply(n, R, u, D):
    """An upper bound for the common height times the outside multiplicity."""
    U, _ = u
    offers = rx.slots(n)[R][u]
    L = offers[0][0]
    assert L.count(D[1]) > int(U[1] == D[1])
    orbit = tuple(i for _, i in offers)
    k = len(orbit)
    mass = {var(L, "pair", U, D): k}
    if k == U[1]:
        return combine((1, mass), (-1, {var(L, "retained_forward", U, D): 1}))
    rate, offset = rp.lower(U, orbit)
    return combine((1, mass), (-rate, {var(L, "charge", U, D): 1}),
                   (-offset*rx.contact.floor(n)/rp.RHO, {var(L, "pair_count", U, D): 1}))


def demands(n):
    """For each possible number of required external copies keep the least c."""
    channels = defaultdict(lambda: defaultdict(dict))

    def add(R, t, u, S, c):
        branches = Counter(rp.rev.split(*t))
        for D, count in branches.items():
            if D[1] == 1:
                continue
            k = count-S.count(D)
            assert k >= 0
            costs = channels[R, t, D][u]
            costs[k] = min(c, costs.get(k, c))

    for (R, t, u, S), rates, _, _ in rx.channels(n):
        c = min(rates.values())
        add(R, t, u, S, c)
        if t != u:
            add(R, u, t, S, c)
    return channels


def rows(n):
    assert n in (8, 9, 10)
    for (R, t, D), channels in sorted(demands(n).items()):
        x, y, z = prices.margins(n, R, t)
        for a, b in prices.PRICES:
            costs = {u: {k: Q(a+b, 2)*rx.price(c, 1, 1) if u == t else rx.price(c, a, b)
                         for k, c in choices.items()} for u, choices in channels.items()}
            ceiling = costs.get(t, {}).get(0)
            for level in sorted({v for options in costs.values() for v in options.values()}):
                if level <= 0 or (ceiling is not None and level > ceiling):
                    continue
                terms = []
                changed = False
                for u, by_k in costs.items():
                    base = max(0, level-by_k.get(0, level))
                    slope = max([Q(0)]+[(level-p-base)/k for k, p in by_k.items() if k])
                    if base:
                        assert t != u
                        terms.append((base, prices.margins(n, R, u)[2]))
                    if slope:
                        changed = True
                        terms.append((slope, supply(n, R, u, D)))
                    assert all(base+k*slope+p >= level for k, p in by_k.items())
                if changed:
                    row = combine((a, x), (b, y), (-level, z), *terms)
                    tag = join("branch_price", rp.label(R), *t, D, a, b,
                               level.numerator, level.denominator)
                    yield "ge", tag, row


def control(fixture):
    sample = fixture.example()
    point = rx.contact.pairs.control_point(fixture, sample)
    checks = active = 0
    for kind, label, row in rows(8):
        sign = rx.element_value(row, point, sample[0]).sign()
        assert kind == "ge" and sign >= 0, label
        checks += 1
        active += sign > 0
    assert 0 < active < checks
    return dict(vertices=len(sample[5]), rows=checks, positive=active)
