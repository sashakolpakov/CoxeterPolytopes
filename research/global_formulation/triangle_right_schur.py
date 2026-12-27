"""Contact restrictions at both ends of a side in a right triangle.

Let a,b mark an ideal corner in its varying affine factor T; x is the
opposite sidewall. If the corner of x and a is right, the projected
Gram entry g_ax - g_aW G_W^-1 g_Wx is zero. Both terms have the same
nonpositive sign after subtraction. The inverse of the spherical Gram
is strictly positive on each connected component. Thus x is orthogonal
to a and to every white in its component in T-b. Additional white walls
can only impose further restrictions. At least one node of T must still
contact x and pass both PSD deletion tests from triangle_schur_capacity.
Allow both choices of the right corner.

Each triangle has at most one right corner. The triangles without one
contain at most 3(T-R) ideal corners in total, where R counts the right
corners. Allocate that common allowance to the paid, unpaid, or combined
ideal incidence. Each real right triangle satisfies all three inequalities.
"""
from fractions import Fraction as F
from itertools import combinations
from . import conic, data, triangle_schur_capacity as triangle

SOURCES = (*triangle.SOURCES, "research/global_formulation/triangle_schur_capacity.py")


def forbidden(graph, root, deleted):
    seen = {root}
    stack = [root]
    while stack:
        for neighbor in graph[stack.pop()]:
            if neighbor != deleted and neighbor not in seen:
                seen.add(neighbor)
                stack.append(neighbor)
    return sum(1 << j for j in seen)


def eligible(graph, masks, i, j):
    candidates = masks[i] & masks[j]
    if not candidates:
        return False
    return bool(candidates & ~(forbidden(graph, i, j) & forbidden(graph, j, i)))


def local_checks():
    count = 0
    for rank in range(2, 57):
        order = rank + 1
        graph = data.graph("A", rank, True)
        masks = triangle.contacts("A", rank)
        for i, j in combinations(range(order), 2):
            k = j - i
            # Each deleted cycle is connected. Only the other mark survives.
            assert eligible(graph, masks, i, j) == (k*(order-k) <= 2*order)
            count += 1
    return dict(affine_cycle_pairs_checked=count, long_cycle_maximum_mark_distance=2)


def extend(parent):
    meta = parent["metadata"]
    n = meta["threshold"]
    if n != 57 or n != meta["upper_dimension"]:
        raise ValueError("Expected the complete dimension-57 rank lift")
    ideal = "projected_ideal_vertices"
    scale = F(meta["measure_mass_scales"][ideal]) / n
    slots = {tuple(m): name for m, name in meta["moment_coordinates"][ideal]}
    literal = data.literal_module()
    banks = {"paid": {}, "unpaid": {}, "total": {}}
    counts = {}
    for kind, rank in triangle.coefficients():
        variable = (slots[(f"u_{kind}{rank}",)] if rank < data.AFFINE_MINIMUM
                    else f"cusp_rank_{kind}{rank}")
        graph = data.graph(kind, rank, True)
        masks = triangle.contacts(kind, rank)
        paid = unpaid = F(0)
        for i, j in combinations(range(rank + 1), 2):
            if eligible(graph, masks, i, j):
                w = literal.affine_weight(kind, rank + 1, i, j)
                paid += w
                unpaid += 1 - w
        counts[f"{kind}{rank}"] = [paid, unpaid]
        for key, value in (("paid", paid), ("unpaid", unpaid), ("total", paid+unpaid)):
            if value:
                banks[key][variable] = scale*value/(rank+1)
    banks["paid"]["triangle_atom2"] = -1
    banks["unpaid"].update(triangle_atom2=1, triangle_ideal_corner=-1)
    banks["total"]["triangle_ideal_corner"] = -1
    rows = []
    for key, row in banks.items():
        row.update(triangles=3, triangle_right_corner=-3)
        if not row.keys() <= set(parent["variables"]):
            raise ValueError("Missing a shared triangle or cusp coordinate")
        rows.append(dict(name="triangle_right_shared_contact_"+key,
                         entries=[[conic.times(F(1) / max(map(abs, row.values())), row)]]))
    child = conic.model(parent["variables"], [*parent["blocks"], *rows], parent["equations"], meta)
    return child, dict(eligible_weight_sums=counts, added_rows=3,
                       nonright_triangle_allowance="3*(triangles-triangle_right_corner)")
