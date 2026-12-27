"""Uniform quadrilateral obstruction at long cycles in arbitrary product cusps.

Let a,b be the marked walls of an affine cycle T of order m>=10, with
shorter cyclic distance k. At an ideal neighbor, the edge component T-a
or T-b is an A_(m-1) path. The affine deletion classification shows that
it comes from its own affine cycle. Both sidewalls there belong to the
same varying factor, so the added wall closes this path in place of the
deleted mark. Thus cycle order and mark distance propagate to the ideal
neighbor. Spectator factors are unrestricted.

Suppose both quadrilateral neighbors are ideal. Write x opposite a, y
opposite b. On all supporting whites the native Gram columns of x and y
match those of a and b respectively. In particular, x,y are orthogonal
to every spectator white. After projection off the spherical whites, the
square-two cycle Laplacian reduces on a,b to [[L,-L],[-L,L]], where
L=1/k+1/(m-k), by linear harmonic interpolation along the two paths.
All four projected norms squared equal L. Each opposite product is at
most L-2, by nonpositivity of the native product. Each adjacent product
has magnitude at most L by corner positivity. On the sums a'+x', b'+y',
both diagonal entries are <=4L-4, and the cross term has magnitude <=4L.
When k>=3, L<1/2, giving two negative directions, which is impossible.

For k=2, the native product of a,b is zero and the cross correction of
their white columns is L. Hence the projected product of x,y is at most
-L and must equal -L by corner positivity. All four adjacent products
now equal -L. The differences a'-x' and b'-y' have strictly positive
squares, are mutually orthogonal, and are orthogonal to both sums. The
sums thus span at most one dimension in the Lorentz three-space. Their
Gram determinant is zero, giving (2-2L+s)(2-2L+t)=4L^2 for native opposite
contact magnitudes s,t. Here 1/2<L<=5/8. Exactly one of s,t is nonzero:
two positive contacts have size >=1 each, giving too large a product,
and two zeros give too small a product. The nonzero contact is 8/(m-4).
For m=10,11 this lies strictly between 1 and sqrt(2), impossible for a
native Coxeter contact in square-two normalization. For m>=13 it is
strictly below 1. Only the case m=12,k=2 survives this necessary test.

Call k>=2 except (m,k)=(12,2) restricted. If a quadrilateral with such
an ideal corner had three or four ideal corners, the restricted state
would propagate along their contiguous chain to one with two ideal
neighbors. Therefore this quad has >=2 finite corners. Its restricted
corners are at most its finite corner count.

Assign each restricted quad corner to one finite neighbor. A restricted
triangle corner has two finite neighbors, since the two-ideal long-cycle
triangles have adjacent marks. Charge both for such triangles. Fix a
finite endpoint, edge and designated spherical A_(m-1) path in its
support. At the opposite cusp this determines the cycle and its deleted
mark a. Each b gives only one two-face at this edge in the varying
factor, since it gives one adjacent edge in the product-of-simplices link.
A triangle and quad cannot reuse b. Weighted directed charges are bounded
by the corresponding per-mark literal paid/unpaid totals. The LP splits
the same rank populations across triangle, quadrilateral, and residual
faces. The displayed proof works for all m>=10 in every ambient dimension;
the finite input uses the complete rank range 9..56 in dimension 57.
"""
from fractions import Fraction as F
from itertools import product

from . import conic, cycle_finite_endpoints as ends, data
from . import product_cycle_triangles as triangles, shared_mixed_edges
from .moments import Program


N = 57
BANK = "long_cycle_quadrilateral_counts"
SOURCES = (*triangles.SOURCES, "research/global_formulation/product_cycle_triangles.py",
           "research/global_formulation/product_cycle_quadrilaterals.py")
MODES = ("direct", "exceptional_two", "restricted_paid", "restricted_unpaid")


def _corner_counts(rank, literal):
    m = rank+1
    totals = dict.fromkeys(MODES, F(0))
    for j in range(1, m):
        k = min(j, m-j)
        paid = F(literal.affine_weight("A", m, 0, j))
        if not 0 <= paid <= 1:
            raise ValueError("Invalid native cycle weight")
        if k == 1 or (m, k) == (12, 2):
            if paid != 1:
                raise ValueError("An unrestricted cycle mark must be fully paid")
            totals["direct" if k == 1 else "exceptional_two"] += F(1, 2)
        else:
            totals["restricted_paid"] += paid/2
            totals["restricted_unpaid"] += (1-paid)/2
    return totals


def extend(parent):
    meta = parent["metadata"]
    if (meta.get("threshold"), meta.get("upper_dimension")) != (N, N):
        raise ValueError("Expected the fixed dimension-57 rank model")
    if triangles.BANK not in meta["moment_coordinates"] or BANK in meta["moment_coordinates"]:
        raise ValueError("Expected the registered cycle triangle occupancies")
    _, ideal, _, scale = shared_mixed_edges._populations(parent)
    endpoint = ends.row_forms(parent)
    literal = data.literal_module()
    program, added = Program(), []
    diff = triangles.difference
    pools = {side: {mode: [] for mode in MODES} for side in ("quad", "residual")}

    def nonnegative(name):
        added.append(name)
        row = conic.form(**{name: 1})
        program.ge(name+"_nonnegative", row)
        return row

    for r in ends.RANKS:
        prefix = f"long_cycle_{r}_"
        single = conic.form(**{prefix+"one_ideal_no_right": 1, prefix+"one_ideal_one_right": 1})
        single_direct = conic.form(**{prefix+"one_ideal_direct_mark": 1})
        t2 = nonnegative(prefix+"triangle_exceptional_two") if r == 11 else {}
        triangle_count = dict(direct=conic.plus(single_direct, conic.form(**{prefix+"two_ideal": 2})),
                              exceptional_two=t2, restricted_paid=diff(diff(single,single_direct),t2),
                              restricted_unpaid={})
        if t2:
            program.ge(prefix+"triangle_restricted_paid_nonnegative", triangle_count["restricted_paid"])
        counts = _corner_counts(r, literal)
        factor = conic.form(**{ideal["A", r]: scale/N})
        finite_ends = conic.plus(endpoint[r]["inside"], endpoint[r]["outside"])
        for mode, total in counts.items():
            if not total:
                if triangle_count[mode]:
                    raise ValueError("A triangle class consumes a nonexistent cycle class")
                continue
            q = nonnegative(prefix+"quad_"+mode)
            residual = diff(diff(conic.times(total, factor), triangle_count[mode]), q)
            program.ge(prefix+"residual_"+mode+"_nonnegative", residual)
            pools["quad"][mode].append(q)
            pools["residual"][mode].append(residual)
            if mode in ("restricted_paid", "restricted_unpaid"):
                # The census total is half the oriented budget per fixed mark.
                demand = conic.plus(q, conic.times(2, triangle_count[mode]))
                program.ge(prefix+"shared_finite_edge_"+mode,
                           diff(conic.times(2*total, finite_ends), demand))

    totals = {side: {mode: conic.plus(*forms) for mode, forms in group.items()}
              for side, group in pools.items()}
    for side, group in totals.items():
        direct = conic.form(**{side+"_ideal_direct": 1})
        paid = conic.form(**{side+"_atom2": 1})
        corners = conic.form(**{side+"_ideal_corner": 1})
        for key, available, demand in (
                ("direct", direct, group["direct"]),
                ("paid_nondirect", diff(paid, direct),
                 conic.plus(group["exceptional_two"], group["restricted_paid"])),
                ("unpaid", diff(corners, paid), group["restricted_unpaid"])):
            program.ge("cycle_quad_split_"+side+"_"+key, diff(available, demand))
    restricted = conic.plus(totals["quad"]["restricted_paid"], totals["quad"]["restricted_unpaid"])
    finite_corners = conic.form(quadrilaterals=4, quad_ideal_corner=-1)
    program.ge("restricted_cycle_quadrilateral_finite_corners", diff(finite_corners, restricted))
    details = dict(rank_range=[9,N-1], all_spectator_components_allowed=True,
                   distance_rule="k>=2 except (cycle order, distance)=(12,2)",
                   added_variables=len(added), added_scalar_rows=len(program.blocks),
                   face_pools=["quad","residual"], corner_modes=list(MODES),
                   triangle_and_quadrilateral_marks_share_finite_endpoint_budgets=True,
                   proof="research/global_formulation/product_cycle_quadrilaterals.py")
    updated = dict(meta, moment_coordinates={**meta["moment_coordinates"], BANK:[[[v],v] for v in added]},
                   measure_mass_scales={**meta["measure_mass_scales"], BANK:1},
                   product_cycle_quadrilaterals=details)
    return conic.model([*parent["variables"], *added], [*parent["blocks"], *program.blocks],
                       parent["equations"], updated), details


def local_checks():
    harmonic, restrictions = 0, 0
    for r in ends.RANKS:
        m = r+1
        for k in range(1, m//2+1):
            L = F(1,k)+F(1,m-k)
            # Dirichlet extension of h(0)=1, h(k)=0 on the cycle.
            h = [1-F(j,k) if j <= k else F(j-k,m-k) for j in range(m)]
            for j in range(m):
                flux = 2*h[j]-h[(j-1)%m]-h[(j+1)%m]
                expected = L if j == 0 else -L if j == k else F(0)
                if flux != expected:
                    raise ValueError("The Schur conductance disagrees with the full cycle Gram")
                harmonic += 1
            if k >= 3:
                if not (4*L-4 < 0 and (4*L-4)**2 > (4*L)**2):
                    raise ValueError("The adverse two-sum Gram must have two negative eigenvalues")
                restrictions += 1
            if k == 2:
                base = 2-2*L
                nonzero = F(8,m-4)
                if not (base**2 < 4*L*L < (base+1)**2 and base*(base+nonzero) == 4*L*L):
                    raise ValueError("The one-positive-contact calculation failed")
                if not ((1 < nonzero and nonzero**2 < 2) if m < 12 else
                        (nonzero == 1 if m == 12 else 0 < nonzero < 1)):
                    raise ValueError("The Coxeter angle gap or surviving order 12 changed")
                restrictions += int(m != 12)

    admissible = 0
    for quad in product(("finite", "other_ideal", "restricted"), repeat=4):
        legal = True
        for j, state in enumerate(quad):
            if state == "restricted":
                neighbors = (quad[j-1],quad[(j+1)%4])
                # Propagation to any ideal neighbor and the common-white Gram test.
                if "other_ideal" in neighbors or "finite" not in neighbors:
                    legal = False
        if legal:
            admissible += 1
            if quad.count("restricted") > quad.count("finite"):
                raise ValueError("Charged quadrilateral has insufficient finite corners")

    # Arithmetic interface fixture, with genuine occupancies of all four modes
    # and nonempty residual pools. It claims no realizability as a polytope.
    stub = shared_mixed_edges._fixture()
    names = [*stub["variables"], "quadrilaterals"]
    for side in ("quad","residual"):
        names.extend([side+"_ideal_direct", side+"_atom2"])
    for r in ends.RANKS:
        names += [f"long_cycle_{r}_"+key for key in (
            "one_ideal_no_right","one_ideal_one_right","one_ideal_direct_mark","two_ideal")]
    meta = dict(stub["metadata"])
    meta["moment_coordinates"] = {**meta["moment_coordinates"], triangles.BANK: []}
    parent = conic.model(names, [], (), meta)
    child, details = extend(parent)
    finite, ideal, _, _ = shared_mixed_edges._populations(parent)
    point = dict.fromkeys(child["variables"], F(0))
    literal = data.literal_module()
    bank = dict(direct=F(0), exceptional_two=F(0), restricted_paid=F(0), restricted_unpaid=F(0))
    for r in ends.RANKS:
        prefix = f"long_cycle_{r}_"
        point[ideal["A", r]] = 1
        point[finite["A", r+1]] = N*2
        point[prefix+"one_ideal_no_right"] = F(1,2)
        point[prefix+"one_ideal_direct_mark"] = F(1,4)
        t2 = F(1,8) if r == 11 else F(0)
        if t2:
            point[prefix+"triangle_exceptional_two"] = t2
        t = dict(direct=F(1,4), exceptional_two=t2,
                 restricted_paid=F(1,4)-t2, restricted_unpaid=F(0))
        counts = _corner_counts(r, literal)
        d,w,u = triangles.cycle_payments(r, literal)
        if (counts["direct"], counts["exceptional_two"]+counts["restricted_paid"],
                counts["restricted_unpaid"]) != (d,w,u):
            raise ValueError("The quad partition does not reconcile with triangle units")
        for mode, c in counts.items():
            if c:
                q = (c-t[mode])/2
                point[prefix+"quad_"+mode] = q
                bank[mode] += q
    paid = bank["direct"]+bank["exceptional_two"]+bank["restricted_paid"]
    ideal_mass = paid+bank["restricted_unpaid"]
    for side in ("quad","residual"):
        point[side+"_ideal_direct"] = bank["direct"]
        point[side+"_atom2"] = paid
        point[side+"_ideal_corner"] = ideal_mass
    point["quadrilaterals"] = (ideal_mass+bank["restricted_paid"]+bank["restricted_unpaid"])/4
    for block in child["blocks"]:
        if conic.value(block["entries"][0][0], point) < 0:
            raise ValueError("Incomplete product-cycle quadrilateral lift in arithmetic fixture: "+block["name"])
    if (details["added_variables"] != 146 or len(child["variables"]) != len(parent["variables"])+146
            or child["equations"] != parent["equations"]):
        raise ValueError("The fixed rank/product quadrilateral interface changed")
    return dict(harmonic_laplacian_entries_checked=harmonic,
                forbidden_order_distance_pairs=restrictions,
                admissible_quad_state_patterns=admissible,
                full_spherical_and_affine_types_present=True, residual_pools_exercised=True,
                unit_fixture_added_variables=details["added_variables"],
                unit_fixture_scalar_rows=details["added_scalar_rows"])
