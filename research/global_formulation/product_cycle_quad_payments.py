"""Injectively match restricted ideal quad corners to finite corner payments.

A quadrilateral carrying a restricted long-cycle corner has at least two
finite corners. With one such source choose any adjacent finite vertex.
Two such sources use distinct adjacent finite vertices: for two adjacent
ideals each has a different unique finite neighbor; for opposite ideals
choose a matching along the square. Choices are local to each face, so
no actual finite corner of a quadrilateral is charged more than once.

At the finite end of a chosen edge, let y be the deleted wall and P the
designated A_r path, b the retained mark at the finite corner. If P was a
whole component, y and b are in different components and the finite corner
is right. Otherwise y and b are in the same spherical component C. Its
three nonnegative finite classes have weights W, K-W and 1-K, where W is
the parent's literal finite same-component weight, and K is the indicator
of diagram distance <=9 or |C|<=17. Each ideal paid/unpaid weight is
multiplied by these class weights. Along a fixed finite edge/path, every
node b gives at most one two-face. The cycle distance of b to its missing
mark is one plus its minimum distance to either endpoint of P. Enumerate
all restricted b to obtain class-specific finite supplies in each rank.

Globally the four available finite margins are right corners, the original
ordinary finite feature phi1, coarse finite payment minus phi1, and finite
acute corners minus coarse finite payment. The right margin has zero
ordinary and coarse weights because the marks lie in different factors.
The phi1 margin uses every contextual atom's baseline from data.atoms().
The source's phi3 (cross-factor feature) is separate. Distinct matched
finite corners contribute at most their own class weight across all ideal
ranks and both ideal payment modes. All formulas work for arbitrary finite
forests and spectator cusp factors; this instance covers every rank 9..56.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache

from . import coarse_face_capacity as coarse, conic, cycle_finite_endpoints as ends, data
from . import product_cycle_quadrilaterals as quads, shared_mixed_edges, supporting_counts
from .moments import Program


N = 57
BANK = "product_cycle_quad_finite_payments"
MODES = ("restricted_paid", "restricted_unpaid")
CLASSES = ("right", "ordinary", "coarse_only", "uncovered")
SOURCES = (*quads.SOURCES, "research/global_formulation/coarse_face_capacity.py",
           "research/global_formulation/product_cycle_quad_payments.py")


def _paths(graph, y):
    """Each disjoint large A path ordered from an endpoint."""
    remaining = set(range(len(graph)))-{y}
    while remaining:
        first = remaining.pop()
        stack, nodes = [first], {first}
        while stack:
            following = remaining.intersection(graph[stack.pop()])
            nodes.update(following)
            remaining.difference_update(following)
            stack.extend(following)
        if len(nodes) < 9 or supporting_counts.family(graph,nodes) != "A":
            continue
        start = next(j for j in nodes if len(nodes.intersection(graph[j])) == 1)
        ordered = [start]
        while len(ordered) < len(nodes):
            current = ordered[-1]
            previous = ordered[-2] if len(ordered) >= 2 else None
            ordered.append(next(j for j in graph[current] if j in nodes and j != previous))
        yield ordered


@cache
def _inside_tables():
    literal = data.literal_module()
    cycle = {r: {k: F(literal.affine_weight("A", r+1, 0, k))
                 for k in range(2, (r+1)//2+1)} for r in ends.RANKS}
    tables = {}
    for kind, size in shared_mixed_edges._types(False):
        graph = supporting_counts.labelled_graph(kind,size)
        counts = Counter()
        for y in range(size):
            distances = coarse._distances(graph, y)
            for path in _paths(graph, y):
                r = len(path)
                for j,b in enumerate(path, start=1):
                    k = min(j,r+1-j)
                    if k == 1 or (r,k) == (11,2):
                        continue
                    w = cycle[r][k]
                    ordinary = F(literal.finite_same_weight((kind,size), y, b))
                    K = int(size <= 17 or distances[b] <= 9)
                    if not 0 <= ordinary <= K:
                        raise ValueError("The finite literal payment exceeds coarse coverage")
                    for mode, ideal_weight in zip(MODES, (w,1-w), strict=True):
                        for cls, f in zip(CLASSES[1:], (ordinary,K-ordinary,1-K), strict=True):
                            if ideal_weight and f:
                                counts[r,mode,cls] += ideal_weight*f
        tables[kind,size] = counts
    return tables


def finite_forms(parent):
    """Per rank, ideal mode and finite class, before allocation to faces."""
    finite, _, sf, _ = shared_mixed_edges._populations(parent)
    endpoints = ends.row_forms(parent)
    literal = data.literal_module()
    forms = {}
    for r in ends.RANKS:
        weights = quads._corner_counts(r,literal)
        for mode in MODES:
            forms[r,mode] = {cls:{} for cls in CLASSES}
            forms[r,mode]["right"] = conic.times(2*weights[mode], endpoints[r]["outside"])
    for key, counts in _inside_tables().items():
        slot = finite[key]
        for (r,mode,cls), c in counts.items():
            forms[r,mode][cls][slot] = sf*c/N**3
    return forms


def _global_capacities():
    phi = conic.plus(*(conic.form(**{f"quad_atom{j}":v[1]})
                       for j,v in enumerate(data.atoms()) if v[1]))
    coarse_paid = conic.form(coarse_paid_quad_finite=1)
    return dict(right=conic.form(quad_right_corner=1), ordinary=phi,
                coarse_only=conic.plus(coarse_paid, conic.times(-1, phi)),
                uncovered=conic.form(quadrilaterals=4, quad_ideal_corner=-1,
                                     quad_right_corner=-1, coarse_paid_quad_finite=-1))


def extend(parent):
    meta = parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"]) != (N,N):
        raise ValueError("Expected the dimension-57 populations")
    if quads.BANK not in meta["moment_coordinates"] or BANK in meta["moment_coordinates"]:
        raise ValueError("Expected the long-cycle quadrilateral groups")
    supplies = finite_forms(parent)
    p, added = Program(), []
    assignments = {cls: [] for cls in CLASSES}
    for (r,mode), forms in supplies.items():
        prefix = f"long_cycle_{r}_quad_{mode}"
        q = conic.form(**{prefix:1})
        supported = [cls for cls in CLASSES if forms[cls]]
        if not supported:
            p.ge(prefix+"_no_finite_supply",conic.times(-1,q))
            continue
        allocated = []
        for cls in supported[:-1]:
            variable = prefix+"_matched_"+cls
            added.append(variable)
            use = conic.form(**{variable:1})
            allocated.append(use)
            p.ge(variable+"_nonnegative",use)
            p.ge(variable+"_endpoint_supply",conic.plus(forms[cls], conic.times(-1,use)))
            assignments[cls].append(use)
        cls = supported[-1]
        use = conic.plus(q, conic.times(-1, conic.plus(*allocated)))
        p.ge(prefix+"_remainder_nonnegative",use)
        p.ge(prefix+"_remainder_endpoint_supply",conic.plus(forms[cls],conic.times(-1,use)))
        assignments[cls].append(use)
    for cls, available in _global_capacities().items():
        p.ge("long_cycle_quad_matched_"+cls+"_finite_margin",
             conic.plus(available,conic.times(-1,conic.plus(*assignments[cls]))))
    details = dict(rank_range=[min(ends.RANKS),max(ends.RANKS)], classes=list(CLASSES),
                   ideal_modes=list(MODES), finite_class_weights="right, W, K-W, 1-K",
                   matching="injective in the actual finite corners of each quadrilateral",
                   unsupported_classes_eliminated=True, last_allocation_implicit=True,
                   added_variables=len(added), added_scalar_rows=len(p.blocks),
                   proof="research/global_formulation/product_cycle_quad_payments.py")
    metadata = dict(meta, moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in added]},
                    measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
                    product_cycle_quad_finite_payments=details)
    return conic.model([*parent["variables"],*added], [*parent["blocks"],*p.blocks],
                       parent["equations"],metadata), details


def local_checks():
    literal = data.literal_module()
    if any(not 0 <= row[1] <= 1 for row in data.atoms()):
        raise ValueError("Invalid finite ordinary atom baselines")
    tables = _inside_tables()
    weights = {r: quads._corner_counts(r,literal) for r in ends.RANKS}
    inspected = 0
    for key, histogram in tables.items():
        inside = ends._connected_census(*key)
        for r in ends.RANKS:
            multiplicity = inside[r,3]+inside[r,4]
            ideal = weights[r]
            for mode in MODES:
                subtotal = sum(histogram[r,mode,cls] for cls in CLASSES[1:])
                if subtotal != 2*ideal[mode]*multiplicity:
                    raise ValueError("A finite inside class lost an oriented cycle mark")
                inspected += 1
    # In A57 each of the two endpoint deletions leaves an A56 path. Of the
    # restricted paid marks at distances 2..5 in the cycle, four per end
    # lie within finite path distance nine. In the unpaid range 6..51 the
    # four positions 6..9 do so. The remaining positions are uncovered.
    for mode, ordinary, uncovered in ((MODES[0],8,8),(MODES[1],8,84)):
        got = [tables["A",57][56,mode,cls] for cls in CLASSES[1:]]
        if got != [ordinary,0,uncovered]:
            raise ValueError("The A57 endpoint capacity or finite distance scale changed")

    stub = shared_mixed_edges._fixture()
    names = [*stub["variables"], "quadrilaterals", "quad_right_corner", "coarse_paid_quad_finite",
             *(f"quad_atom{j}" for j in range(26)),
             *(f"long_cycle_{r}_quad_{mode}" for r in ends.RANKS for mode in MODES)]
    old = stub["metadata"]
    parent = conic.model(names, [], (), dict(old, moment_coordinates={
        **old["moment_coordinates"], quads.BANK:[]}))
    child, details = extend(parent)
    caps = finite_forms(parent)
    point = dict.fromkeys(child["variables"], F(0))
    finite, _, _, _ = shared_mixed_edges._populations(parent)
    for slot in finite.values():
        point[slot] = N
    amounts = Counter()
    for (r,mode), forms in caps.items():
        prefix = f"long_cycle_{r}_quad_{mode}"
        supported = [cls for cls in CLASSES if forms[cls]]
        for cls in supported:
            matched = conic.value(forms[cls],point)/2
            point[prefix] += matched
            if cls != supported[-1]:
                point[prefix+"_matched_"+cls] = matched
            amounts[cls] += matched
    if min(amounts.get(cls,0) for cls in CLASSES) <= 0:
        raise ValueError("The interface fixture must exercise every finite class")
    # Put the entire matched ordinary margin into an existing half-baseline
    # contextual atom, making omission of contextual baselines detectable.
    if data.atoms()[12][1] != F(1,2):
        raise ValueError("The contextual finite ordinary baseline changed")
    point["quad_atom12"] = 2*amounts["ordinary"]
    point["quad_right_corner"] = amounts["right"]
    point["coarse_paid_quad_finite"] = amounts["ordinary"]+amounts["coarse_only"]
    point["quadrilaterals"] = sum(amounts.values())/4
    for block in child["blocks"]:
        if conic.value(block["entries"][0][0], point) < 0:
            raise ValueError("A finite-payment arithmetic allocation violates "+block["name"])
    for cls, row in _global_capacities().items():
        if conic.value(row, point) != amounts[cls]:
            raise ValueError("A finite payment pool has incorrect normalization")
    return dict(all_type_rank_mode_marginals_checked=inspected,
                complete_finite_types=len(finite), all_path_ranks=len(ends.RANKS),
                A57_leaf_payment_controls_checked=True, full_contextual_phi1_replayed=True,
                arithmetic_matching_fixture_is_not_a_geometric_realization=True,
                added_variables=details["added_variables"], added_scalar_rows=details["added_scalar_rows"])
