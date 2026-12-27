"""An edge inequality marked by a separate component at the source."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_rank_prices as prices
from .compact_angular_rank_prices import rx
from .compact_angular_rank_exchange import rp, join, var
from . import compact_angular_rank_pairs as pairs
from .compact_angular_model import down, up

DESCRIPTION = "research/global_formulation/compact_angular_outside_prices.md"
SUPPLEMENTS = (prices.DESCRIPTION, *prices.SUPPLEMENTS,
               "research/global_formulation/compact_angular_rank_prices.py")


@lru_cache(None)
def base(c, a, b):
    assert c >= 1 and a > 0 and b > 0
    return down(a*b*(c*c-1)/(a+b*c*c))


@lru_cache(None)
def needed(c, a, b, level):
    """Compensation per unit of opposite squared height."""
    assert 0 <= level <= a
    s = c*c-1
    fee = up(max(Q(0), (level*(a+b*c*c)-a*b*s)/(a+b+(a-level)*s)))
    assert 0 <= fee <= level
    assert (level-fee)*(a-fee+(b+fee)*c*c) <= (a-fee)*(b+fee)*s
    return fee


def routes(n):
    """Opposite slots by source slot and type D marked outside its component."""
    slots = rx.slots(n)
    types = defaultdict(set)
    for family in rp.scope(n, False).values():
        for D in family:
            types[D[1]].add(D)
    # A route records the opposite slot, and either zero for an untouched
    # component or the number of available absorbed copies.
    out = defaultdict(dict)

    def visit(R, t, u, S, loose, c):
        for r in loose:
            for D in types[r]:
                q = out[R, t, D]
                q[u, 0] = min(c, q.get((u, 0), c))
        for D, k in (Counter(rp.rev.split(*u))-Counter(S)).items():
            q = out[R, t, D]
            q[u, k] = min(c, q.get((u, k), c))

    for (R, t, u, S), rates, _, loose in rx.channels(n):
        c = min(rates.values())
        visit(R, t, u, S, loose, c)
        if t != u:
            visit(R, u, t, S, loose, c)

    sources = defaultdict(dict)
    for R, here in slots.items():
        for t, occurrences in here.items():
            L, T = occurrences[0][0], t[0]
            for r in Counter(L)-Counter([T[1]]):
                for D in types[r]:
                    q = out[R, t, D]
                    assert q, (R, t, D)
                    sources[L, T, D][R, t] = q
    return sources


def rows(n):
    assert n in (8, 9, 10)
    slots = rx.slots(n)
    for (L, T, D), table in sorted(routes(n).items()):
        assert sum(len(slots[R][t]) for R, t in table) == T[1]
        mass = var(L, "pair", T, D)
        x = var(L, "retained_forward", T, D)
        y = var(L, "retained_reverse", T, D)
        for a, b in prices.PRICES:
            seen = set()
            for fraction in (0, Q(1, 8), Q(1, 4), Q(1, 2), Q(3, 4)):
                row = Counter({x: a, y: b})
                fees = Counter()
                for (R, t), choices in table.items():
                    floor = base(min(choices.values()), a, b)
                    cap = min((base(c, a, b) for (u, k), c in choices.items()
                               if u == t and not k), default=Q(a))
                    level = min(cap, max(floor, a*fraction))
                    row[mass] -= level*len(slots[R][t])
                    for (u, k), c in choices.items():
                        dest = slots[R][u]
                        J, U = dest[0][0], u[0]
                        if k:
                            col = rp.name(J, "copies", U)
                        else:
                            assert J.count(D[1]) > int(D[1] == U[1])
                            col = var(J, "pair", U, D)
                        # Count each reverse slot only once for this source.
                        rate = (k or 1)*needed(c, a, b, level)
                        fees[R, u, col] = max(fees[R, u, col], rate)
                for (R, u, col), fee in fees.items():
                    row[col] += len(slots[R][u])*fee
                if row[mass] >= 0:
                    continue
                q = {key: v for key, v in row.items() if v}
                signature = tuple(sorted(q.items()))
                if signature not in seen:
                    seen.add(signature)
                    label = join("outside_price", rp.label(L), T, D, a, b, len(seen))
                    yield "ge", label, q


def control(fixture):
    sample = fixture.example()
    F = sample[0]
    point = pairs.control_point(fixture, sample)
    size = positive = observed = 0
    for kind, label, row in rows(8):
        val = rx.element_value(row, point, F).sign()
        assert kind == "ge" and val >= 0, label
        size += 1
        positive += val > 0
        observed += any(point[key].sign() and v < 0 for key, v in row.items())
    assert 0 < observed < size and 0 < positive < size
    return dict(vertices=len(sample[5]), rows=size, positive=positive,
                observed_sources=observed, variables=0)
