"""Shared-edge capacities for ideal corners of right triangles, dimension57.

Direct an ideal corner of a right triangle to its unique right (finite)
neighbor. The intervening edge has spherical rank56 diagram E. If both
possible endpoint deletions of the varying affine factor have a component
of rank >=h, E does too. More precisely, test each orientation with the
common-contact/right-corner test and retain a small-side allowance only
if an eligible orientation has no such large component in that factor.
Other cusp factors can only make an edge larger, so this is conservative.

At a finite vertex, deleting node c in a spherical component of rank r(c)
gives exactly57-r(c) right corners among that edge's incident two-faces.
For h>=29 there is at most one component T of rank r>=h. Outside deletions
contribute at most(57-r)*56 right flags. Inside deletions contribute
(57-r)*N_h(T), where N_h counts deletions retaining a component of rank>=h.
The resulting additive bound vanishes for connected rank57 diagrams.

Every ideal corner on a right triangle is either in the ideal small-side
capacity or consumes a finite large-edge right flag. At most3(T-R) ideal
corners occur on triangles without a right angle. This gives all28 rows
h=29..56, using COMPLETE finite/affine populations and no selected forests.

A further common-edge row treats the uniform family of simple affine-A
cusps of full rank n-1, n>=10, at its fixed57 instance. Their edge diagram
is connected A56. A finite right neighbor must have an isolated A1 extra
node. Its one mixed edge admits at most four triangles: the remaining
corner's inverse test is d(57-d)/57<=2, hence cyclic distance<=2. All other
corners of that cusp occur on nonright triangles or nontriangular faces.

All counts use the parent's common extensive normalization. Geometry is
proved by common original walls, spherical components and affine kernels;
there is no assumption that a higher-dimensional face is itself Coxeter.
No scientific work runs on import. The coordinator owns all checks.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path

from . import conic, data, triangle_schur_capacity as triangle
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
N = 57
FINITE, IDEAL = "projected_finite_vertices", "projected_ideal_vertices"
THRESHOLDS = tuple(range(29, 57))
SOURCES = (
    "research/global_formulation/shared_mixed_edges.py",
    "research/global_formulation/triangle_schur_capacity.py",
    "research/global_formulation/triangle_right_schur.py",
    "research/global_formulation/finite_rank_packing.py",
    "research/global_formulation/cusp_rank_lift.py",
    "research/global_formulation/supporting_counts.py",
    "research/global_formulation/data.py", "research/global_formulation/conic.py",
    "research/global_formulation/moments.py",
    "manuscripts/finite_volume57_consolidated.tex", data.LITERAL,
)


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _types(affine):
    fixed = data.affine_types() if affine else data.finite_types()
    long = ((kind, rank) for kind in (("A", "B", "C", "D") if affine else ("A", "B", "D"))
            for rank in range(data.AFFINE_MINIMUM if affine else data.FINITE_TAIL[kind][0], N if affine else N+1))
    return tuple(sorted(set(fixed) | set(long)))


def _deletions(graph):
    """Every spherical deletion: largest component and component-node masks."""
    answer = []
    for deleted in range(len(graph)):
        remaining, masks, maximum = set(range(len(graph)))-{deleted}, {}, 0
        while remaining:
            root = remaining.pop()
            component, stack = {root}, [root]
            while stack:
                for neighbor in graph[stack.pop()]:
                    if neighbor in remaining:
                        remaining.remove(neighbor)
                        component.add(neighbor)
                        stack.append(neighbor)
            mask = sum(1 << j for j in component)
            for j in component:
                masks[j] = mask
            maximum = max(maximum, len(component))
        answer.append((maximum, masks))
    return answer


@cache
def coefficients():
    """Complete connected-type coefficients, computed only when requested."""
    finite, ideal = {}, {}
    for kind, rank in _types(False):
        deletion = _deletions(data.graph(kind, rank))
        finite[kind, rank] = {h: (N-rank)*(N-1+sum(size >= h for size, _ in deletion))
                             if rank >= h else 0 for h in THRESHOLDS}
    for kind, rank in _types(True):
        graph = data.graph(kind, rank, True)
        deletion, masks = _deletions(graph), triangle.contacts(kind, rank)
        histogram = Counter()
        for i, j in combinations(range(rank+1), 2):
            candidates = masks[i] & masks[j]
            if not candidates:
                continue
            sizes = []
            if candidates & ~deletion[j][1][i]:
                sizes.append(deletion[j][0])
            if candidates & ~deletion[i][1][j]:
                sizes.append(deletion[i][0])
            if sizes:
                histogram[min(sizes)] += 1
        ideal[kind, rank] = {h: sum(count for size, count in histogram.items() if size < h)
                            for h in THRESHOLDS}
    return finite, ideal


def _populations(parent):
    meta, names = parent["metadata"], set(parent["variables"])
    if (meta.get("threshold"), meta.get("upper_dimension"), meta.get("parity")) != (N, N, "odd"):
        raise ValueError("The shared mixed-edge family has fixed dimension57 scope")
    packing = meta.get("finite_rank_packing", {})
    if packing.get("n") != N:
        raise ValueError("Attach complete finite rank packing before mixed-edge capacities")
    finite = {(item["family"], item["rank"]): item["variable"]
              for item in packing["complete_type_count_coordinates"]}
    if (set(finite) != set(_types(False))
            or len(finite) != len(packing["complete_type_count_coordinates"])):
        raise ValueError("The finite type-count family is incomplete or repeated")
    lift = meta.get("cusp_rank_lift", {})
    if (lift.get("n"), lift.get("minimum_rank"), lift.get("maximum_rank")) != (N, 25, 56):
        raise ValueError("Attach the complete affine rank lift before mixed-edge capacities")
    slots = {tuple(m): slot for m, slot in meta["moment_coordinates"][IDEAL]}
    ideal = {(kind, rank): slots[(f"u_{kind}{rank}",)] for kind, rank in data.affine_types()}
    for item in lift["weights"]:
        key = item["family"], item["rank"]
        if key in ideal:
            raise ValueError("An affine type-count coordinate is repeated")
        ideal[key] = item["variable"]
    if set(ideal) != set(_types(True)):
        raise ValueError("The affine type/rank family is incomplete")
    finite_scale = F(meta["measure_mass_scales"][FINITE])
    ideal_scale = F(meta["measure_mass_scales"][IDEAL])
    if (finite_scale <= 0 or ideal_scale <= 0
            or F(packing["shared_mass_scale"]) != finite_scale
            or F(lift["shared_mass_scale"]) != ideal_scale):
        raise ValueError("A shared population integration unit differs")
    if not (set(finite.values()) | set(ideal.values())) <= names:
        raise ValueError("A shared population coordinate is undeclared")
    return finite, ideal, finite_scale, ideal_scale


def row_forms(parent):
    """Original-unit scalar rows and their two complete capacity tables."""
    finite, ideal, finite_scale, ideal_scale = _populations(parent)
    fc, ic = coefficients()
    rows, capacities = {}, {}
    for h in THRESHOLDS:
        f = {slot: finite_scale*F(fc[kind, rank][h], N**3)
             for (kind, rank), slot in finite.items() if fc[kind, rank][h]}
        i = {slot: ideal_scale*F(ic[kind, rank][h], N*(rank+1))
             for (kind, rank), slot in ideal.items() if ic[kind, rank][h]}
        rows[f"shared_mixed_large_edge_rank{h}"] = conic.plus(f, i, conic.form(triangles=3,
            triangle_right_corner=-3, triangle_ideal_corner=-1))
        capacities[h] = dict(finite_large_edge_flags=f, ideal_small_side_corners=i)
    rows["shared_mixed_full_rank_A_cusp"] = conic.form(**{
        "quad_ideal_corner": 1, "residual_ideal_corner": 1,
        "triangles": 3, "triangle_right_corner": -3,
        finite["A", 1]: 4*finite_scale/F(N**3),
        ideal["A", N-1]: -ideal_scale*F(N-1, 2*N),
    })
    if any(not set(row) <= set(parent["variables"]) for row in rows.values()):
        raise ValueError("A shared mixed-edge face coordinate is undeclared")
    return rows, capacities


def extend(parent):
    """Retain the parent literally and append every threshold plus A-row."""
    before = _bindings()
    if "shared_mixed_edges" in parent["metadata"]:
        raise ValueError("The shared mixed-edge family is already attached")
    if before[data.LITERAL] != data.LITERAL_SHA256:
        raise ValueError("The retained intrinsic source hash differs")
    rows, capacities = row_forms(parent)
    p = Program()
    for label, row in rows.items():
        p.ge(label, row)
    details = dict(dimension=N, thresholds=list(THRESHOLDS),
        added_coordinates=0, added_scalar_rows=len(p.blocks), original_unit_rows=rows,
        capacity_forms=capacities, all_finite_and_affine_types_and_ranks_present=True,
        ideal_pair_orientations_share_original_walls=True,
        small_ideal_side_requires_an_eligible_right_orientation=True,
        finite_factor_bound="(57-r)*(56+N_h(T)), with at most one r>=h component",
        finite_population_units="scale_F/57^3 times raw count/n",
        ideal_pair_units="scale_I/[57*(r+1)] times raw count/n",
        full_rank_A_family="simple affine-A cusps for all n>=10, fixed57 instance",
        actual_polytope_lift="module derivation: common endpoint diagrams and original wall identities",
        all_original_rows_and_coordinates_literally_retained=True,
        source_bindings=before, independent_source_review_complete=False,
        accepted_bounds_changed=False)
    child = conic.model(parent["variables"], [*parent["blocks"], *p.blocks], parent["equations"],
        dict(parent["metadata"], shared_mixed_edges=details))
    if (child["variables"] != parent["variables"] or child["equations"] != parent["equations"]
            or child["blocks"][:len(parent["blocks"])] != parent["blocks"]):
        raise ValueError("The mixed-edge family changed an original row or coordinate")
    if _bindings() != before:
        raise ValueError("A source changed while extending mixed-edge capacities")
    return child, details


def _fixture():
    """Complete coordinate/unit fixture, not a geometrically feasible model."""
    names, finite, ideal, slots = [], [], [], []
    fixed_ideal = set(data.affine_types())
    for affine, entries in ((False, finite), (True, ideal)):
        for kind, rank in _types(affine):
            variable = f"fixture_{'I' if affine else 'F'}_{kind}{rank}"
            names.append(variable)
            entries.append(dict(family=kind, rank=rank, variable=variable))
            if affine and (kind, rank) in fixed_ideal:
                slots.append([[f"u_{kind}{rank}"], variable])
    names += ["triangles", "triangle_right_corner", "triangle_ideal_corner",
              "quad_ideal_corner", "residual_ideal_corner"]
    return conic.model(names, [], (), dict(threshold=N, upper_dimension=N, parity="odd",
        moment_coordinates={IDEAL: slots}, measure_mass_scales={FINITE: N*N, IDEAL: N},
        finite_rank_packing=dict(n=N, shared_mass_scale=N*N, complete_type_count_coordinates=finite),
        cusp_rank_lift=dict(n=N, minimum_rank=25, maximum_rank=56, shared_mass_scale=N,
            weights=[item for item in ideal if item["rank"] >= 25]),
        scope="arithmetic shared-edge coefficient/unit fixture, not a global model"))


def _population_fixture(parent, finite_components, ideal_components):
    if sum(r for _, r in finite_components) != N or sum(r for _, r in ideal_components) != N-1:
        raise ValueError("A mixed-edge fixture lacks full vertex/link rank")
    finite, ideal, _, _ = _populations(parent)
    point = dict.fromkeys(parent["variables"], F(0))
    V = prod(r+1 for _, r in ideal_components)
    for item, count in Counter(finite_components).items():
        point[finite[item]] = N*count
    for item, count in Counter(ideal_components).items():
        point[ideal[item]] = V*count
    point["residual_ideal_corner"] = F(V*(N-1), 2)
    rows, capacities = row_forms(parent)
    fc, ic = coefficients()
    for h in THRESHOLDS:
        expected_finite = sum(fc[item][h] for item in finite_components)
        expected_ideal = sum((F(V*ic[kind, rank][h], rank+1)
                              for kind, rank in ideal_components), F(0))
        if (conic.value(capacities[h]["finite_large_edge_flags"], point) != expected_finite
                or conic.value(capacities[h]["ideal_small_side_corners"], point) != expected_ideal):
            raise ValueError("A mixed-edge capacity changed n^4 or V*n^2 units")
    if any(conic.value(row, point) < 0 for row in rows.values()):
        raise ValueError("The residual-only arithmetic allocation violates a shared row")
    return dict(finite_components=len(finite_components), ideal_factors=len(ideal_components),
        product_link_vertices=str(V), finite_raw_count_unit=N, ideal_raw_count_unit=str(V),
        residual_only_allocation_is_not_an_actual_face_census=True)


def local_checks():
    """Exact complete-type/deletion/unit regressions under the caller's lock."""
    before = _bindings()
    fc, ic = coefficients()
    finite_checks, cycle_checks = 0, 0
    for (kind, rank), values in fc.items():
        for h in THRESHOLDS:
            if rank < h or rank == N:
                expected = 0
            else:
                if kind not in ("A", "B", "D"):
                    raise ValueError("An unexpected exceptional large spherical family")
                retained_deletions = 2*(rank-h)+int(kind == "D" and rank == h+1)
                expected = (N-rank)*(N-1+retained_deletions)
            if values[h] != expected:
                raise ValueError("A complete finite deletion coefficient failed its closed formula")
            finite_checks += 1
    for rank in range(1, N):
        order = rank+1
        allowed = sum((j-i)*(order-j+i) <= 2*order
                      for i, j in combinations(range(order), 2))
        for h in THRESHOLDS:
            if ic["A", rank][h] != (allowed if rank < h else 0):
                raise ValueError("A complete affine-A right orientation/deletion count failed")
            cycle_checks += 1
        if order >= 10 and allowed != 2*order:
            raise ValueError("A long cycle admits more than four eligible marks per node")
    if set(fc) != set(_types(False)) or set(ic) != set(_types(True)):
        raise ValueError("A connected-type capacity family is incomplete")
    parent = _fixture()
    extended, details = extend(parent)
    cases = (
        ([("A", 56), ("A", 1)], [("A", 56)]),
        ([("B", 55), ("A", 2)], [("B", 56)]),
        ([("D", 30), ("D", 27)], [("C", 25), ("D", 31)]),
        ([("D", 28), ("D", 28), ("A", 1)], [("C", 28), ("D", 28)]),
        ([("D", 57)], [("A", 56)]),
    )
    units = [_population_fixture(parent, f, i) for f, i in cases]
    finite, ideal, _, _ = _populations(parent)
    sharp = dict.fromkeys(parent["variables"], F(0))
    sharp.update(triangles=4, triangle_right_corner=4, triangle_ideal_corner=4,
                 residual_ideal_corner=1592)
    sharp[finite["A", 56]], sharp[finite["A", 1]], sharp[ideal["A", 56]] = N, N, N
    rows, _ = row_forms(parent)
    if conic.value(rows["shared_mixed_full_rank_A_cusp"], sharp) != 0:
        raise ValueError("The sharp four-triangle common-edge fixture changed units")
    if any(conic.value(row, sharp) < 0 for row in rows.values()):
        raise ValueError("The sharp common-edge fixture violates a generic capacity")
    if (details["added_scalar_rows"] != 29 or len(extended["blocks"]) != 29
            or extended["variables"] != parent["variables"] or extended["equations"] != parent["equations"]):
        raise ValueError("The complete shared-edge interface changed")
    if _bindings() != before:
        raise ValueError("A source changed during shared mixed-edge local checks")
    return dict(status="SHARED_MIXED_EDGE_LOCAL_CHECKS_PASSED", dimension=N,
        complete_finite_types=len(fc), complete_affine_types=len(ic),
        finite_closed_deletion_coefficients_checked=finite_checks,
        affine_cycle_orientation_coefficients_checked=cycle_checks,
        thresholds=list(THRESHOLDS), added_scalar_rows=29, added_coordinates=0,
        connected_rank57_finite_right_capacity_zero=True,
        mixed_population_units=units, sharp_A56_edge_triangle_count=4,
        all_parent_rows_and_coordinates_retained=True,
        arithmetic_fixtures_are_not_global_realizability_claims=True,
        source_bindings=before, accepted_bounds_changed=False)
