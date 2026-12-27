"""Pay for the energy of deleted branches at either location on the far side."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_rank_prices as prices
from . import compact_angular_rank_pairs as pairs
from .compact_angular_rank_prices import rx
from .compact_angular_rank_exchange import rp, join, var, combine

DESCRIPTION = "research/global_formulation/compact_angular_retained_energy.md"
SUPPLEMENTS = (prices.DESCRIPTION, *prices.SUPPLEMENTS,
               "research/global_formulation/compact_angular_rank_prices.py")


@lru_cache(None)
def reserve(n, R, t, D=None):
    """Inner energy for a whole orbit, or the outside energy of type D."""
    T, _ = t
    slots = rx.slots(n)[R][t]
    L = slots[0][0]
    if D is None:
        return combine((len(slots), {rp.name(L, "energy", T): 1}),
                       (-1, prices.margins(n, R, t)[0]))
    assert L.count(D[1]) > int(T[1] == D[1])
    return {var(L, "charge", D, T): len(slots)}


def destinations(n):
    """Map each branch to its possible location after an exchange."""
    cells = defaultdict(dict)

    def add(R, t, u, shared, c):
        A = Counter(rp.rev.split(*t))
        q = cells[R, t]
        if shared:
            q[u, ()] = min(c, q.get((u, ()), c))
        for D in A-Counter(shared):
            q[u, D] = min(c, q.get((u, D), c))

    for (R, t, u, shared), rates, _, _ in rx.channels(n):
        c = min(rates.values())
        add(R, t, u, shared, c)
        if u != t:
            add(R, u, t, shared, c)
    return cells


def rows(n):
    assert n in (8, 9, 10)
    for (R, t), cells in sorted(destinations(n).items()):
        T, _ = t
        if not cells:
            assert T[1] == 1
            continue
        x, y, _ = prices.margins(n, R, t)
        z = reserve(n, R, t)
        for a, b in prices.PRICES:
            cost = {key: (Q(a+b, 2)*rx.price(c, 1, 1) if key[0] == t
                          else rx.price(c, a, b)) for key, c in cells.items()}
            # On a self-channel, use the minimum over both orientations
            # on the full w before restricting to a subset of its energy.
            cap = min((v for (u, _), v in cost.items() if u == t), default=max(cost.values()))
            for level in sorted(set(cost.values())):
                if not 0 < level <= cap:
                    continue
                terms = [(level-p, reserve(n, R, u, D or None))
                         for (u, D), p in cost.items() if p < level]
                if not terms:
                    continue
                row = combine((a, x), (b, y), (-level, z), *terms)
                tag = join("retained_energy", rp.label(R), *t, a, b,
                           level.numerator, level.denominator)
                yield "ge", tag, row


def control(fixture):
    sample = fixture.example()
    point = pairs.control_point(fixture, sample)
    size = positive = active = 0
    for kind, label, row in rows(8):
        sign = rx.element_value(row, point, sample[0]).sign()
        assert kind == "ge" and sign >= 0, label
        size += 1
        positive += sign > 0
        active += any(v < 0 and point[key].sign() for key, v in row.items())
    assert 0 < positive < size and active
    return dict(rows=size, positive=positive, active=active, vertices=len(sample[5]), variables=0)
