"""Eliminate the edge exchange table before assembly. No extra variables."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_rank_exchange as rx

DESCRIPTION = "research/global_formulation/compact_angular_rank_prices.md"
SUPPLEMENTS = (rx.DESCRIPTION, *rx.SUPPLEMENTS,
               "research/global_formulation/compact_angular_rank_exchange.py",
               "research/global_formulation/compact_angular_rank_pairs.py",
               "research/global_formulation/compact_angular_rank_parts.py",
               "research/global_formulation/compact_angular_signs.py",
               "research/global_formulation/compact_angular_model.py",
               "research/global_formulation/compact_distances.py")
PRICES = ((1, 1), (1, 4), (4, 1))


@lru_cache(None)
def margins(n, R, t):
    T, _ = t
    marks = rx.slots(n)[R][t]
    x = {rx.name(L, "axis", T, i): 1 for L, i in marks}
    y = {rx.name(L, "reversed", T, i): 1 for L, i in marks}
    assert len(x) == len(y) == len(marks)
    w = rx.combine((len(marks), {rx.name(marks[0][0], "copies", T): 1}), (-1, x))
    return x, y, w


def receivers(n):
    data = defaultdict(dict)
    for (R, t, u, _), length, _, _ in rx.channels(n):
        c = min(length.values())
        lower = min(data[R, t].get(u, c), c)
        data[R, t][u] = data[R, u][t] = lower
    return data


def rows(n):
    assert n in (8, 9, 10)
    for (R, t), possible in sorted(receivers(n).items()):
        x, y, w = margins(n, R, t)
        for a, b in PRICES:
            costs = {u: Q(a+b, 2)*rx.price(c, 1, 1) if u == t else rx.price(c, a, b)
                     for u, c in possible.items()}
            for level in sorted(set(costs.values())):
                if level == 0 or level > costs.get(t, level):
                    continue
                assert level > 0
                terms = [(level-price, margins(n, R, u)[2])
                         for u, price in costs.items() if price < level]
                row = rx.combine((a, x), (b, y), (-level, w), *terms)
                tag = rx.join("retained_price", rx.rp.label(R), *t, a, b,
                              level.numerator, level.denominator)
                yield "ge", tag, row


def control(fixture):
    sample = fixture.example()
    point = rx.rp.control_point(fixture, sample)
    size = positive = 0
    for kind, name, row in rows(8):
        value = rx.element_value(row, point, sample[0]).sign()
        assert kind == "ge" and value >= 0, name
        size += 1
        positive += value > 0
    assert 0 < positive < size
    return dict(vertices=len(sample[5]), rows=size, positive=positive, variables=0)
