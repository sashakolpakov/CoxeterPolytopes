"""Rank-three white-component tags with an exceptional mixed-edge allowance.

The lift and the two projected Gram case splits are proved in
three_white_components.md. Any fixed white triple persisting around a small
face in a connected spherical host of rank r>=13 forces a quadrilateral
whose corners inject into finite--ideal edges. At the finite endpoint the
active A_r component deletes to two paths of ranks at least five. Spectator
whites are orthogonal to the affine cycles and contain their common cusp.
All other tags use the boundary proof of tagged_bridge_transport, taking
the minimum white rank to be three. A physical finite vertex corner has
only one active host rank. For any selection of host ranks one may therefore
choose threshold three or five separately at each rank and use the same
residual acute-corner budget. The optional point selects one such inequality.
"""
from fractions import Fraction as F
from math import comb

from . import conic, mixed_edge_forest_transport as transport
from . import shared_mixed_edges as mixed, tagged_bridge_transport as tagged
from .moments import Program


N = mixed.N
RANKS = tuple(range(13, N + 1))
BANK = "three_white_transport"
SOURCES = tuple(sorted(set((*tagged.SOURCES,
    "research/global_formulation/three_white_components.md",
    "research/global_formulation/three_white_transport.py"))))


def _weight(x, y):
    if min(x, y) < 3:
        return 0
    return max(0, x - 6) + max(0, y - 6)


def _active(rank, size, parts):
    candidates = [0]
    for i, x in enumerate(parts):
        y = rank - 1 - x
        if y < 3 or x < y:
            continue
        others = parts[:i] + parts[i + 1:]
        if y <= N - size or (len(others) > 1 and y in others):
            candidates.append(_weight(x, y))
    return max(candidates)


def _spectator(rank, size):
    y = rank - 1 - size
    if 3 <= y <= size:
        return _weight(size, y) * tagged._spectator_count(N - size, y)
    return 0


def _exceptional(key, parts):
    # Deleting a node of an A path has only path components. The charged
    # corner's two marks are recovered from this edge at distance two.
    return key[0] == "A" and len(parts) == 2 and min(parts) >= 5


def _rank_net(finite, unit, rank):
    net = {}
    for key, profiles in tagged._profiles().items():
        size = key[1]
        demand = comb(rank - 9, 2) if size == rank else 0
        active = sum(m * _active(rank, size, parts) for parts, m in profiles)
        net_value = demand - F(3, 2) * (active + _spectator(rank, size))
        if net_value:
            net[finite[key]] = unit * net_value
        if size == rank:
            for i, (parts, _) in enumerate(profiles):
                if len(parts) == 2:
                    allowance = F(3, 2) * _weight(*parts) + int(_exceptional(key, parts))
                    if allowance:
                        net[transport._name(False, key, i)] = -allowance
    return net


def extend(parent, point=None):
    if BANK in parent["metadata"]:
        raise ValueError("Repeated rank-three white transport")
    finite, _, scale, _ = mixed._populations(parent)
    unit = scale / N**3
    nets = {(r, 3): _rank_net(finite, unit, r) for r in RANKS}
    residual = conic.form(large_faces=5, extra_sides=1, residual_ideal_corner=-1,
                          residual_right_corner=-1)
    selections = [((r, 3),) for r in RANKS]
    selections.append(tuple((r, 3) for r in RANKS))
    if point is not None:
        nets.update({(r, 5): tagged._rank_net(finite, unit, r) for r in tagged.RANKS})
        selected = []
        for r in RANKS:
            choices = [(key, sum(c * F(point.get(v, 0)) for v, c in nets[key].items()))
                       for key in ((r, 3), (r, 5)) if key in nets]
            key, value = max(choices, key=lambda kv: kv[1])
            if value > 0:
                selected.append(key)
        if selected and tuple(selected) not in selections:
            selections.append(tuple(selected))
    p = Program()
    for selection in selections:
        row = conic.plus(residual, *(conic.times(-1, nets[key]) for key in selection))
        label = "_".join(f"{r}w{h}" for r, h in selection)
        p.ge("three_white_boundary_" + label, row)
    details = dict(host_ranks=RANKS, selections=selections, minimum_white_rank=3,
                   exceptional_mixed_edge_multiplicity=1, added_variables=0,
                   added_scalar_rows=len(p.blocks))
    return conic.model(parent["variables"], [*parent["blocks"], *p.blocks], parent["equations"],
                       dict(parent["metadata"], **{BANK: details})), details


def _direct_budget(forest, rank):
    # Read all possible simultaneous X,Y pairs from a literal shared edge.
    # For two internal parts that are the whole deletion the tag persists.
    total = 0
    for index, key in enumerate(forest):
        outside = tuple(t[1] for j, t in enumerate(forest) if j != index)
        for parts, copies in tagged._profiles()[key]:
            nodes = parts + outside
            allowed = [_weight(x, nodes[k]) for j, x in enumerate(nodes) for k in range(j)
                       if x + nodes[k] == rank - 1 and not (len(parts) == 2 and j < 2)]
            total += copies * max([0, *allowed])
    return total


def local_checks():
    profiles = tagged._profiles()
    for r in RANKS:
        for kind in ("A", "B", "D"):
            edge_flags = sum(m * _weight(*parts) for parts, m in profiles[kind, r]
                             if len(parts) == 2)
            if edge_flags != 2 * comb(r - 9, 2):
                raise ValueError("Native rank-three double count lost retained walls")
        # An A_r mixed edge with omitted index i determines marks i-2,i+2.
        # Removing those leaves an A3 middle and the two outer ranks >=3.
        marked = {(i - 2, i + 2) for i in range(r) if min(i, r - i - 1) >= 5}
        charged = sum(m for parts, m in profiles["A", r] if _exceptional(("A", r), parts))
        if len(marked) != charged or any(min(a, r - b - 1) < 3 for a, b in marked):
            raise ValueError("Exceptional mixed-edge multiplicity failed")
        if F(1, 4) + F(1, r - 7) >= F(3, 7) or r - 8 < 5:
            raise ValueError("Three-type Gram strictness fails at a retained host rank")
    forests = ([("D", 57)], [("A", 13), ("A", 3), ("B", 41)],
               [("D", 13), ("A", 3), ("A", 3), ("D", 38)],
               [("D", 4), ("A", 13), ("A", 13), ("B", 27)], [("A", 19)] * 3)
    for forest in forests:
        if sum(size for _, size in forest) != N:
            raise ValueError("Incomplete finite endpoint fixture")
        for r in RANKS:
            priced = sum(_spectator(r, size) + sum(m * _active(r, size, parts)
                         for parts, m in profiles[kind, size]) for kind, size in forest)
            if priced < _direct_budget(forest, r):
                raise ValueError("Tagged boundary budget missed a literal edge split")
    return dict(host_ranks=RANKS, three_type_strictness=True, exact_native_double_count=True,
                exceptional_injection_every_rank=True, checked_destination_forests=len(forests))
