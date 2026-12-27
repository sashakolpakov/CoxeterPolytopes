"""Closed-face capacities for connected spherical finite vertices.

Color a finite vertex C if its entire diagram is connected. Color every
other vertex U. At rank n >= 9 the C types are A_n,B_n,D_n. Every C corner
is acute: the two deleted walls are joined by a path in this tree, and
projection off the white walls therefore has strictly negative off-diagonal
entry. Each C vertex has binom(n,2) corners.

A C--U edge either terminates at a cusp, or its U endpoint is finite. In
the latter case deleting the edge node at its C endpoint leaves a component
of rank at least floor((n-1)/2): a path splits into at most two parts,
and deleting the D fork leaves a part of rank n-3. At the U endpoint this
same component is contained in a spherical component of rank < n. Charging
at most n edges per occurrence of such a large component gives an upper
bound E on the number of C--U edges. All counts are divided by f_2.

In a quadrilateral denote the number of right corners, C corners and
C--U sides by r,c,b. Then r+3c/4 <= 3+3b/8: use r<=3 when c=0, r=0
when c=4, and r<=4-c and b>=2 otherwise. In a mixed-color triangle
the number of C corners is at most its boundary-side count. The number
of all-C triangles is at most the sum of the full-rank corner capacities
in finite_triangle_completions. Residual C corners are bounded by all
residual finite acute corners. Charging the boundary edges in triangles
and quadrilaterals together uses at most (n-1)E flags.

For the second cut call a C corner deep if deleting its two marked nodes
leaves precisely three white components, each of rank at least five. This
is a property of the common supporting diagram of its face. A deep corner
cannot lie on an all-C triangle or quadrilateral, for the following reason.

Every corner on such an all-C face restores the same three white components
to a full connected A,B,D tree. Both restored nodes have degree two and
are nonadjacent: deleting a D fork leaves at least one isolated fork leaf
even after the other deletion; excluding the fork, any leaf or adjacent
pair would leave fewer than three components. A surviving D fork remains
trivalent, since deleting its stem neighbor would leave a white piece of
order three. A B double bond stays terminal and white since removing its
inner node would leave an isolated white node. Thus every pair is a pair
of cuts along the native path (A or B) or long stem (D). Each marked node
bridges two distinct white components by simple bonds. Consecutive bridges
share just one component, an A-path met at opposite tips. B or D can occur
only as an end component, met at the tip opposite the double bond or fork.
The ordered three surviving sizes sum to n-2 and are at least five; each
such ordered composition gives exactly one marked pair. The count per
native tree for n>=17 is therefore binom(n-15,2).

Normalize native simple roots to squared length 2 and simple bonds to -1.
At an A_r tip put p=1/(r+1). Its inverse diagonal is 1-p and its entry
to the other tip is p. At the admissible tip of B_r or D_r the inverse
diagonal is 1 (by the terminal principal cofactor). Projection off the
whites therefore gives each bridge squared length alpha equal to the
sum of its incident A-component p's, at most 1/3. Consecutive bridges
have projected product -p on their shared A component, with p<=1/6.

On a triangle the bridges must be the three distinct two-element subsets
of the three white components. All components are shared and hence A;
the projected Gram is the weighted graph Laplacian with weights p, which
is positive semidefinite. Actual triangle normals span the Lorentz plane's
ambient three-space, and their Gram is indefinite.

On a quadrilateral the whites plus either opposite pair must be indefinite
(manuscripts/finite_volume57_consolidated.tex, Lemma 'Opposite sides and
minimal cores'). Their projected product has magnitude greater than the
geometric mean of their positive squared lengths. If the raw bridge pair
has a nonzero native product its magnitude is at least 1, and projection
only increases the magnitude. If the bridges meet a common white tip, the
inverse diagonal contributes at least 5/6. In every other case the only
contributions are p's from common A components with opposite tips; their
sum is at most each bridge's alpha, contradicting strict indefiniteness.
Thus both opposite products are <= -5/6. The sums of opposite projected
normals have squared lengths <= 2/3-2(5/6)=-1; their mutual product is
in [-4/6,0]. Their 2x2 Gram has positive determinant (>=1-4/9) and
negative diagonal, violating ambient Lorentz index one.

A deep corner on a triangle or quadrilateral must consequently occur on
a mixed-color face, with at most three C corners for at least two boundary
sides. Each residual deep corner uses one residual finite acute corner.
This proves the second row with the same all-edge multiplicity bound.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

from . import conic, finite_triangle_completions as triangle, mixed_edge_forest_transport as transport
from . import shared_mixed_edges as mixed, supporting_counts
from .moments import Program


N = mixed.N
BANK = "finite_quad_core_capacity"
SOURCES = tuple(sorted(set((*triangle.SOURCES, *transport.SOURCES,
    "research/global_formulation/finite_quad_core_capacity.py",
    "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/supporting_counts.py",
    "manuscripts/finite_volume57_consolidated.tex"))))


def _deep_count(n):
    return comb(n-15, 2) if n >= 17 else 0


def row_forms(parent):
    finite, _, scale, _ = mixed._populations(parent)
    n = N
    unit = scale/n**3
    connected, triangle_cost = {}, {}
    boundary = {transport.MASS: F(1)}
    for (kind, rank), slot in finite.items():
        if rank == n:
            connected[slot] = unit
            weights = triangle._weights(supporting_counts.labelled_graph(kind, rank))
            triangle_cost[slot] = unit * sum(weights.values(), F(0))
        elif (n-1)//2 <= rank:
            boundary[slot] = n * unit
    residual = conic.form(large_faces=5, extra_sides=1, residual_ideal_corner=-1,
                          residual_right_corner=-1)
    flags = conic.times(n-1, boundary)
    right = conic.plus(conic.form(quadrilaterals=3, quad_right_corner=-1),
                       conic.times(-F(3, 4)*comb(n, 2), connected),
                       conic.times(F(9, 4), triangle_cost),
                       conic.times(F(3, 4), residual), conic.times(F(3, 4), flags))
    deep = conic.plus(residual, conic.times(F(3, 2), flags),
                      conic.times(-_deep_count(n), connected))
    return {"connected_quad_right_and_boundary": right, "connected_deep_face_boundary": deep}


def extend(parent):
    meta = parent["metadata"]
    if BANK in meta:
        raise ValueError("Repeated connected quadrilateral core capacity")
    rows = row_forms(parent)
    program = Program()
    for name, row in rows.items():
        program.ge(name, row)
    details = dict(ambient_rank=N, minimum_white_rank=5, deep_pairs_per_connected_type=_deep_count(N),
                   edge_boundary_finite_min_rank=(N-1)//2, added_variables=0,
                   added_scalar_rows=len(rows))
    return conic.model(parent["variables"], [*parent["blocks"], *program.blocks], parent["equations"],
                       dict(meta, **{BANK: details})), details


def _parts(graph, deleted):
    remaining = set(range(len(graph))).difference(deleted)
    sizes = []
    while remaining:
        stack = [remaining.pop()]
        size = 0
        while stack:
            node = stack.pop()
            size += 1
            for neighbor in graph[node]:
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    stack.append(neighbor)
        sizes.append(size)
    return sizes


def local_checks():
    for n in (9, 16, 17, 18, N):
        for kind in ("A", "B", "D"):
            graph = supporting_counts.labelled_graph(kind, n)
            if min(max(_parts(graph, [i])) for i in range(n)) < (n-1)//2:
                raise ValueError("A spherical endpoint deletion lost its large survivor")
            count = 0
            for pair in combinations(range(n), 2):
                parts = _parts(graph, pair)
                if len(parts) == 3 and min(parts) >= 5:
                    count += 1
            if count != _deep_count(n):
                raise ValueError("The deep pair formula disagrees with the native tree")
    for size in (3, 4):
        for word in product((0, 1), repeat=size):
            c = sum(word)
            b = sum(a != word[(i+1) % size] for i, a in enumerate(word))
            if 0 < c < size and c > F(3, 2)*b:
                raise ValueError("A mixed small-face word exceeded its deep-corner capacity")
            if size == 4 and min(3, 4-c)+F(3, 4)*c > 3+F(3, 8)*b:
                raise ValueError("A quadrilateral word exceeded its right-corner capacity")
    stub = mixed._fixture()
    names = [transport.MASS, "large_faces", "extra_sides", "residual_right_corner",
             "quadrilaterals", "quad_right_corner"]
    fixture = conic.model([*stub["variables"], *names], [], (), stub["metadata"])
    child, _ = extend(fixture)
    finite, _, scale, _ = mixed._populations(fixture)
    rows = row_forms(fixture)
    point = dict.fromkeys(fixture["variables"], F(0))
    point[finite["D", N]] = F(1, 1420)*N**3/scale
    point.update(large_faces=F(161, 6816), quadrilaterals=F(15107, 17040),
                 quad_right_corner=F(4565, 2272))
    gaps = {name: conic.value(row, point) for name, row in rows.items()}
    if len(child["blocks"]) != 2 or max(gaps.values()) >= 0:
        raise ValueError("A saved projected population lost its strict separation")
    return dict(native_deletion_ranks=[9, 16, 17, 18, N], connected_types=["A","B","D"],
                deep_pairs_per_tree=_deep_count(N), mixed_face_words=True,
                prior_projection_upper_slacks=gaps, residual_right_set_to_zero_in_projection=True)
