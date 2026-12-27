"""Face-size counts coupled to two complete vertex populations."""
from fractions import Fraction as F
from itertools import chain
from . import conic, data, incidence, model
from .moments import Program
from .projected_vertices import add_vertices


def total(forms):
    return conic.plus(*forms)


def difference(left, right):
    return conic.plus(left, conic.times(-1, right))


def build():
    n = 57
    p = Program()
    finite, ideal = add_vertices(p, n)
    coordinates = {}

    def count(name):
        coordinates[name] = conic.form(**{name: 1})
        p.ge(name + "_nonnegative", coordinates[name])
        return coordinates[name]

    counts = {k: count("count_" + k) for k in incidence.VARIABLES if k not in incidence.PORTS}
    f3, f4, large, over = (count(k) for k in ("triangles", "quadrilaterals", "large_faces", "extra_sides"))
    p.eq("all_two_faces", difference(counts["f2"], total((f3, f4, large))))
    p.eq("normalize_two_faces", difference(counts["f2"], conic.form(1)))
    face_counts = {"triangle": f3, "quad": f4, "residual": large}
    atoms = data.atoms()
    banks = {}
    for group, sides in (("triangle", 3), ("quad", 4), ("residual", 5)):
        faces = face_counts[group]
        corners = conic.times(sides, faces)
        if group == "residual":
            corners = conic.plus(corners, over)
        z = [count(f"{group}_atom{j}") for j in range(26)]
        bank = {k: count(f"{group}_{k}") for k in
                ("ideal_corner", "right_corner", "angle_square", "ideal_direct", "finite_direct")}
        banks[group] = dict(bank, z=z)
        p.eq(group + "_all_corner_atoms", difference(total(z), corners))
        i, r, angle = (bank[k] for k in ("ideal_corner", "right_corner", "angle_square"))
        finite_connected = difference(corners, conic.plus(i, r))
        p.ge(group + "_connected_atom_capacity", difference(finite_connected,
             total(z[j] for j in model.GROUPS["finite_connected"])))
        p.ge(group + "_right_atom_capacity", difference(r, total(z[j] for j in model.GROUPS["finite_cross"])))
        p.ge(group + "_ideal_atom_capacity", difference(i, z[2]))
        if group != "residual":
            p.ge(group + "_right_angle_capacity", difference(conic.times(1 if sides == 3 else 3, faces), r))
        p.ge(group + "_ideal_direct_capacity", difference(i, bank["ideal_direct"]))
        p.ge(group + "_finite_direct_capacity", difference(finite_connected, bank["finite_direct"]))
        p.ge(group + "_finite_direct_charge", difference(z[1], bank["finite_direct"]))
        p.ge(group + "_angle_upper", difference(difference(corners, r), angle))
        t2 = F(1, n*n)
        p.ge(group + "_angle_lower", difference(angle, total((i, conic.times(t2, finite_connected),
             conic.times(F(1, 4)-t2, bank["finite_direct"])))))
    tri = banks["triangle"]["z"]
    p.ge("uniform_two_unit_triangle_cover", difference(conic.plus(tri[1], tri[2]), conic.times(2, f3)))
    for j in range(26):
        name = f"phi{j}"
        feature = total(conic.times(a[j], b["z"][k]) for k, a in enumerate(atoms) if a[j]
                        for b in banks.values())
        p.eq(f"feature_marginal_{name}_potential0", difference(conic.plus(finite[name], ideal[name]), feature))
    for name in ("ideal_corner", "right_corner", "angle_square"):
        p.eq("feature_marginal_" + name, difference(conic.plus(finite[name], ideal[name]),
                                                     total(b[name] for b in banks.values())))
    for name, vertex in (("finite_direct", finite), ("ideal_direct", ideal)):
        p.eq(name + "_diagram_edge_count", difference(vertex["direct"], total(b[name] for b in banks.values())))
    p.ge("pooled_ideal_direct_charge", total(difference(b["z"][2], b["ideal_direct"]) for b in banks.values()))
    p.eq("all_edge_endpoints", difference(conic.times(2, counts["f1"]),
                                          conic.plus(finite["edge_endpoints"], ideal["edge_endpoints"])))
    for k in incidence.PORTS:
        counts[k] = conic.plus(finite[k], ideal[k])
    for row in incidence.polynomial_rows("odd"):
        terms = []
        for k, coeff in row["coefficients"].items():
            terms.append(conic.times(sum(c*n**j for j,c in enumerate(coeff)), counts[k]))
        (p.eq if row["sense"] == "=" else p.ge)("global_" + row["name"], total(terms))
    excess = total((conic.times(2, f3), f4, conic.times(-1, over),
                    conic.times(-1, finite["allowance"]), conic.times(-1, ideal["allowance"])))
    quad = difference(banks["quad"]["z"][2], banks["quad"]["ideal_direct"])
    registry = {m.name: [[list(k), v] for k, v in m.moments.items()] for m in p.measures}
    registry["master_counts"] = [[[k], k] for k in coordinates]
    metadata = dict(threshold=n, upper_dimension=n, parity="odd", intrinsic_feature_coordinates=26,
        actual_polytope_lift="research/global_formulation/projected_master.md",
        selected_vertex_or_face_diagram_lists_used=False, spherical_and_affine_rank_parameters_unbounded=True,
        all_measures_are_necessary_moments_not_realizability_assertions=True,
        equality_labels=p.labels, equality_positive_divisors=p.equality_scales, moment_coordinates=registry,
        measure_mass_scales={**{m.name:m.mass_scale for m in p.measures}, "master_counts": 1},
        projection_scope="scalar local vertex supports and face counts grouped by number of sides",
        independent_source_review_complete=False)
    names = list(chain.from_iterable(m.moments.values() for m in p.measures)) + list(coordinates)
    baseline = conic.model(names, list(p.blocks), p.equations, metadata)
    p.ge("ideal_quadrilateral_direct_charge", quad)
    cut = conic.model(names, p.blocks, p.equations, metadata)
    if len(cut["blocks"]) != 1 + len(baseline["blocks"]):
        raise ValueError("Expected exactly one extra quadrilateral row")
    return baseline, cut, excess, quad
