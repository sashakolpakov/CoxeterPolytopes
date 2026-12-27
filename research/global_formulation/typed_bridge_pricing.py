"""Project typed source and destination budgets for broken white-triple flags.

Fix r and a threshold h=3 or 5 from the proved tagged families. A physical
edge has a unique deleted native node at its finite source. When the host
has rank r and its deletion gives two pieces e=(X,Y), the maximum number of
tagged faces at that source along the edge is w(e). There are exactly
sum_T m_e(T) V_T - M_e finite--finite source stubs of type e, where M_e
counts the actual mixed-edge deletions in the same roles. Choose an
arbitrary subset L of typed pairs. For e outside L pay the entire w(e)
from this exact source supply. For e in L charge broken flags at finite
destinations, preserving X,Y as types and ranks. The rank-three affine
exception still costs one mixed edge, independently of these prices.

For each e choose its larger part X, with the family label breaking ties.
If X is cut out of the destination's active component, Y either occurs in
the remaining deletion or is a spectator permitted by its available rank.
The exact two-piece internal deletion X,Y restores the tag, so it consumes
no broken capacity. If X is a spectator, the remaining forest must present
an admissible Y after deleting one node. All admissible partners have the
same rank y=r-1-rank(X). With two intact admissible components of rank y
one may charge all available nodes; with exactly one charge the nodes
outside it. With none, a complete rank knapsack bounds the number of
single-node deletions yielding such a component. The total is an upper
bound even when different charges use the same destination occupation.

The price search tries several source-inventory cutoffs. Each selection
uses at most one threshold per host rank and a single residual-corner
budget. Its exact linear row is global for every actual polytope in
dimension 57. Add it only if the supplied exact parent point violates it.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb

from . import conic, cusp_height_pricing, mixed_edge_forest_transport as transport
from . import shared_mixed_edges as mixed, three_white_transport as rank_three
from .moments import Program


N = mixed.N
BANK = "typed_bridge_pricing"
SOURCES = tuple(sorted(set((*rank_three.SOURCES, *cusp_height_pricing.SOURCES,
    "research/global_formulation/typed_bridge_pricing.py"))))


@cache
def _profiles():
    return {key: tuple(transport._profiles(key, False)) for key in mixed._types(False)}


def _pair(parts):
    return tuple(sorted(parts, key=lambda t: (t[1], t[0]), reverse=True))


def _weight(pair, h):
    x, y = (t[1] for t in pair)
    return max(0, x - 2*h) + max(0, y - 2*h) if min(x, y) >= h else 0


def _sources(finite, unit, r, h, point):
    counts = Counter()
    for key, slot in finite.items():
        if key[1] != r:
            continue
        for i, (parts, copies) in enumerate(_profiles()[key]):
            if len(parts) != 2:
                continue
            pair = _pair(parts)
            if _weight(pair, h):
                mixed_mass = F(point[transport._name(False, key, i)])
                available = unit * copies * F(point[slot]) - mixed_mass
                if available < 0:
                    raise ValueError("Negative physical finite--finite source inventory")
                counts[pair] += available
    return counts


@cache
def _spectators(d, partners):
    if not partners:
        return 0
    y = partners[0][1]
    if any(t[1] != y for t in partners):
        raise ValueError("Typed partners of inconsistent rank")
    if d < y:
        return 0
    if d >= 2*y:
        return d
    permitted = set(partners)
    capacities = [0] * (d + 1)
    for key, profiles in _profiles().items():
        size = key[1]
        if size <= d and key not in permitted:
            count = sum(m for parts, m in profiles if not permitted.isdisjoint(parts))
            capacities[size] = max(capacities[size], count)
    best = [0] * (d + 1)
    for total in range(1, d + 1):
        best[total] = max(best[total-size] + capacities[size] for size in range(1, total+1))
    return max(d-y, best[d])


def _destination(key, partner_map, h):
    size = key[1]
    total = 0
    for parts, copies in _profiles()[key]:
        maximum = 0
        for i, x in enumerate(parts):
            partners = partner_map.get(x, ())
            if not partners:
                continue
            y = partners[0]
            if y[1] <= N - size or (len(parts) > 2 and
                    any(t in partners for j, t in enumerate(parts) if j != i)):
                maximum = max(maximum, _weight((x, y), h))
        total += copies * maximum
    partners = partner_map.get(key, ())
    if partners:
        total += _weight((key, partners[0]), h) * _spectators(N-size, partners)
    return total


def _net(finite, unit, r, h, keep):
    if r not in rank_three.RANKS or h not in (3, 5) or (h == 5 and r < 17):
        raise ValueError("Unproved host rank and threshold combination")
    complete = {_pair(parts) for key in finite if key[1] == r
                for parts, _ in _profiles()[key] if len(parts) == 2 and _weight(_pair(parts), h)}
    if not keep <= complete:
        raise ValueError("Unknown native source split")
    grouped = defaultdict(set)
    for x, y in keep:
        grouped[x].add(y)
    partner_map = {x: tuple(sorted(ys)) for x, ys in grouped.items()}
    net = {}
    for key, slot in finite.items():
        size = key[1]
        capacity = _destination(key, partner_map, h)
        demand = comb(r - 3*h, 2) if size == r else 0
        if size == r:
            for i, (parts, copies) in enumerate(_profiles()[key]):
                if len(parts) != 2:
                    continue
                pair = _pair(parts)
                w = _weight(pair, h)
                # Mixed stubs cost w even if they cannot carry a finite
                # transition. Combining with w(V-mixed) cancels that
                # coordinate for rejected finite-to-finite types.
                if pair not in keep:
                    capacity += copies * w
                mixed_cost = F(3, 2)*w if pair in keep else F(0)
                if h == 3 and key[0] == "A" and min(t[1] for t in parts) >= 5:
                    mixed_cost += 1
                if mixed_cost:
                    net[transport._name(False, key, i)] = -mixed_cost
        coefficient = demand - F(3, 2)*capacity
        if coefficient:
            net[slot] = unit * coefficient
    return net


def _freeze_choice(r, h, keep):
    return dict(rank=r, threshold=h, destination_pairs=tuple(sorted(keep)))


def _unpack_choice(choice):
    pairs = frozenset(tuple(tuple(t) for t in pair) for pair in choice["destination_pairs"])
    return choice["rank"], choice["threshold"], pairs


def _select(parent, point):
    finite, _, scale, _ = mixed._populations(parent)
    unit = scale / N**3
    chosen = []
    for r in rank_three.RANKS:
        if not any(point[v] for t, v in finite.items() if t[1] == r):
            continue
        best_value, pick = F(0), None
        for h in ((3, 5) if r >= 17 else (3,)):
            sources = _sources(finite, unit, r, h, point)
            peak = max(sources.values(), default=F(0))
            candidates = [frozenset(sources), frozenset(e for e, v in sources.items() if v)]
            if peak:
                candidates.extend(frozenset(e for e, v in sources.items() if v >= peak/divisor)
                                  for divisor in (16, 4, 1))
            for keep in dict.fromkeys(candidates):
                net = _net(finite, unit, r, h, keep)
                value = conic.value(net, point)
                if value > best_value:
                    best_value, pick = value, _freeze_choice(r, h, keep)
        if pick is not None:
            chosen.append(pick)
    return chosen


def _record(parent, point, selections):
    finite, _, scale, _ = mixed._populations(parent)
    row = conic.form(large_faces=5, extra_sides=1, residual_ideal_corner=-1,
                     residual_right_corner=-1)
    ranks = set()
    for choice in selections:
        r, h, keep = _unpack_choice(choice)
        if r in ranks:
            raise ValueError("A physical host rank spent the residual budget twice")
        ranks.add(r)
        if conic.plain(_freeze_choice(r, h, keep)) != conic.plain(choice):
            raise ValueError("Noncanonical source/destination partition")
        row = conic.plus(row, conic.times(-1, _net(finite, scale/N**3, r, h, keep)))
    slack = conic.value(row, point)
    row_id = BANK + "_" + conic.digest_bytes(conic.canonical(row))[:16]
    separating = bool(selections) and slack < 0
    details = dict(selections=selections, source_slack=slack, row_id=row_id, n=N,
                   source_point_sha256=conic.digest_bytes(conic.canonical(point)),
                   status="EXACT_TYPED_BRIDGE_SEPARATION" if separating else "NO_SEPARATION_FOUND",
                   added_variables=0, added_scalar_rows=int(separating))
    return ({row_id: row} if separating else {}), details


def extend(parent, point):
    point = cusp_height_pricing._checked_point(parent, point)
    rows, details = _record(parent, point, _select(parent, point))
    if not rows:
        return parent, details
    p = Program()
    for name, row in rows.items():
        p.ge(name, row)
    key = next(iter(rows))
    if key in parent["metadata"]:
        raise ValueError("Repeated pricing row excludes a checked feasible point")
    return conic.model(parent["variables"], [*parent["blocks"], *p.blocks], parent["equations"],
                       dict(parent["metadata"], **{key: details})), details


def verify_pricing(parent, point, details):
    # Decode just the retained prices; no optimization or cutoff selection.
    exact = cusp_height_pricing._checked_point(parent, point)
    _, expected = _record(parent, exact, details["selections"])
    if conic.plain(expected) != conic.plain(details):
        raise ValueError("Exact source/destination projection failed independent replay")
    return dict(exact_original_source=True, disjoint_ranks=True, typed_row_reconstructed=True)


def local_checks():
    # A13 sources have only A splits. A B8 spectator at a destination
    # with two A4 partners and a remaining A41 has 49 deletion slots
    # for B8+A4 (each node outside B8). The B8+A4 source supply is zero.
    # For threshold 3 this phantom contributes exactly 98 destination
    # flags unless the source inventory is imposed.
    a8, b8, a4 = ("A", 8), ("B", 8), ("A", 4)
    if _destination(b8, {b8: (a4,)}, 3) != 98 or _destination(b8, {a8: (a4,)}, 3) != 0:
        raise ValueError("Typed source pricing did not remove a phantom destination")
    a13_pairs = {_pair(parts) for parts, _ in _profiles()["A", 13] if len(parts) == 2}
    if (a8, a4) not in a13_pairs or (b8, a4) in a13_pairs:
        raise ValueError("The toy source does not separate typed pairs")
    # A full active restoration is excluded even though both parts occur;
    # no spectator can fit at size 57.
    if _destination(("A", 57), {("A", 40): (("A", 16),)}, 3):
        raise ValueError("A full native restoration was counted as a broken tag")
    return dict(zero_source_removes_exactly_98_phantom_flags=True, full_restoration_protected=True)
