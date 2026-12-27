"""Uniform coarse face payment, projected into six occupation totals.

The rule pays one for marks at graph distance at most nine, or for two
marks in the same whole component of order at most seventeen. At a cusp
the component is the varying affine factor. The manuscript's complete
local routing theorem gives two on every triangle and one on every quad;
its local statement allows arbitrary supporting whites and has no ambient
rank premise. The later dimension ranges concern vertex-budget comparison.

This module uses that source theorem as a geometric premise, rather than
deducing it from the component counts checked here. At dimension57 the
complete affine rank lift supplies EVERY long A/B/C/D rank25..56. Six new
extensive variables allocate the exact finite/ideal coarse capacities over
triangle, quadrilateral and residual corners. The old26 features remain.
No import-time execution, solver call, realizability or bound claim occurs.
"""
from collections import Counter, deque
from fractions import Fraction as F
from hashlib import sha256
from math import comb, prod
from pathlib import Path

from . import conic, data
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
FINITE_MEASURE = "projected_finite_vertices"
IDEAL_MEASURE = "projected_ideal_vertices"
REGISTRY = "coarse_face_paid_counts"
GROUPS = ("triangle", "quad", "residual")
FINITE_PAID_ATOMS = (1, *range(4, 18))
SOURCES = (
    "research/global_formulation/coarse_face_capacity.py",
    "research/global_formulation/projected_master.py",
    "research/global_formulation/projected_vertices.py",
    "research/global_formulation/cusp_rank_lift.py",
    "research/global_formulation/data.py",
    "research/global_formulation/conic.py",
    "research/global_formulation/moments.py", data.LITERAL,
    "manuscripts/finite_volume57_consolidated.tex",
)


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _distances(graph, root):
    distances, queue = {root: 0}, deque([root])
    while queue:
        vertex = queue.popleft()
        for neighbor in graph[vertex]:
            if neighbor not in distances:
                distances[neighbor] = distances[vertex]+1
                queue.append(neighbor)
    if len(distances) != len(graph):
        raise ValueError("A coarse component graph is disconnected")
    return distances


def paid_pairs(kind, rank, affine=False):
    """Exact complete connected-component count for the distance-nine rule."""
    graph = data.graph(kind, rank, affine)
    if len(graph) <= 17:
        return comb(len(graph), 2)
    return sum(distance <= 9 for i in range(len(graph))
               for j, distance in _distances(graph, i).items() if i < j)


def _long_affine_pairs(kind, rank):
    order = rank+1
    return 9*order-{"A": 0, "B": 44, "C": 45, "D": 43}[kind]


def _first(parent, measure, name):
    metadata = parent["metadata"]
    slots = {tuple(m): slot for m, slot in metadata["moment_coordinates"][measure]}
    slot = slots[(name,)]
    if slot not in parent["variables"]:
        raise ValueError("A coarse-capacity population moment is missing")
    scale = F(metadata["measure_mass_scales"][measure])
    if scale <= 0:
        raise ValueError("A coarse-capacity population unit is not positive")
    return conic.form(**{slot: scale})


def _capacity_forms(parent):
    n, finite, ideal = 57, {}, {}
    for kind, rank in data.finite_types():
        finite = conic.plus(finite, conic.times(F(paid_pairs(kind, rank), n**3),
            _first(parent, FINITE_MEASURE, f"u_{kind}{rank}")))
    for kind, offset in (("A", 45), ("B", 45), ("D", 44)):
        finite = conic.plus(finite,
            conic.times(F(9, n**3), _first(parent, FINITE_MEASURE, f"tail_{kind}_rank")),
            conic.times(F(-offset, n**3), _first(parent, FINITE_MEASURE, f"tail_{kind}_count")))
    for kind, rank in data.affine_types():
        ideal = conic.plus(ideal, conic.times(F(paid_pairs(kind, rank, True), n*(rank+1)),
            _first(parent, IDEAL_MEASURE, f"u_{kind}{rank}")))
    metadata = parent["metadata"]
    lift = metadata["cusp_rank_lift"]
    if (lift["n"], lift["minimum_rank"], lift["maximum_rank"]) != (57, 25, 56):
        raise ValueError("The complete dimension57 rank lift is required")
    weights = lift["weights"]
    expected = {(kind, rank) for kind in ("A", "B", "C", "D") for rank in range(25, 57)}
    if len(weights) != 128 or {(w["family"], w["rank"]) for w in weights} != expected:
        raise ValueError("The rank lift does not cover every affine family/rank")
    scale = F(metadata["measure_mass_scales"][IDEAL_MEASURE])
    if F(lift["shared_mass_scale"]) != scale:
        raise ValueError("Coarse affine capacities changed the bin integration unit")
    for entry in weights:
        kind, rank, slot = entry["family"], entry["rank"], entry["variable"]
        if slot not in parent["variables"]:
            raise ValueError("An affine rank-bin coordinate is missing")
        ideal = conic.plus(ideal, conic.form(**{slot:
            scale*F(_long_affine_pairs(kind, rank), n*(rank+1))}))
    return finite, ideal


def extend(parent):
    """Return a literal parent extension and the uniform coarse-rule record."""
    before, old = _bindings(), parent["metadata"]
    if (old.get("threshold"), old.get("upper_dimension"), old.get("parity")) != (57, 57, "odd"):
        raise ValueError("The coarse-capacity extension is specified at dimension57")
    if REGISTRY in old["moment_coordinates"] or "coarse_face_capacity" in old:
        raise ValueError("The coarse-capacity family is already registered")
    finite_capacity, ideal_capacity = _capacity_forms(parent)
    p, additions, registry, by_kind = Program(), [], [], {"finite": [], "ideal": []}
    names = set(parent["variables"])

    def original(name):
        if name not in names:
            raise ValueError("The projected face interface is missing "+name)
        return conic.form(**{name: 1})

    for group in GROUPS:
        face_name, sides = {"triangle": ("triangles", 3), "quad": ("quadrilaterals", 4),
                            "residual": ("large_faces", 5)}[group]
        corners = conic.times(sides, original(face_name))
        if group == "residual":
            corners = conic.plus(corners, original("extra_sides"))
        ideal = original(group+"_ideal_corner")
        right = original(group+"_right_corner")
        paid = {}
        for kind in ("finite", "ideal"):
            name = f"coarse_paid_{group}_{kind}"
            if name in names:
                raise ValueError("A coarse-paid coordinate collides with its parent")
            additions.append(name)
            registry.append([[group+"_"+kind], name])
            paid[kind] = conic.form(**{name: 1})
            by_kind[kind].append(paid[kind])
            p.ge(name+"_nonnegative", paid[kind])
        finite_known = conic.plus(*(original(f"{group}_atom{j}") for j in FINITE_PAID_ATOMS))
        p.ge(group+"_coarse_finite_feature_consumption", conic.plus(paid["finite"], conic.times(-1, finite_known)))
        p.ge(group+"_coarse_ideal_feature_consumption", conic.plus(paid["ideal"], conic.times(-1, original(group+"_atom2"))))
        p.ge(group+"_coarse_finite_corner_capacity", conic.plus(corners, conic.times(-1, ideal),
            conic.times(-1, right), conic.times(-1, paid["finite"])))
        p.ge(group+"_coarse_ideal_corner_capacity", conic.plus(ideal, conic.times(-1, paid["ideal"])))
        if group != "residual":
            p.ge(group+"_coarse_face_payment", conic.plus(paid["finite"], paid["ideal"],
                conic.times(-2 if group == "triangle" else -1, original(face_name))))
    for kind, capacity in (("finite", finite_capacity), ("ideal", ideal_capacity)):
        p.eq("coarse_"+kind+"_vertex_face_marginal",
             conic.plus(*by_kind[kind], conic.times(-1, capacity)))
    old_labels, old_scales = list(old["equality_labels"]), list(old["equality_positive_divisors"])
    if len(old_labels) != len(parent["equations"]) or len(old_scales) != len(old_labels):
        raise ValueError("The parent equality registry is incomplete")
    details = dict(n=57, distance_threshold=9, whole_component_order_threshold=17,
        finite_capacity=finite_capacity, ideal_capacity=ideal_capacity,
        new_coordinates=additions, finite_consumed_atoms=list(FINITE_PAID_ATOMS),
        ideal_consumed_atoms=[2], atom18_deliberately_not_consumed=True,
        complete_long_affine_family_ranks="A/B/C/D, every integer25..56",
        finite_long_counts={"A": "9r-45", "B": "9r-45", "D": "9r-44"},
        affine_long_counts={"A": "9(r+1)", "B": "9(r+1)-44", "C": "9(r+1)-45", "D": "9(r+1)-43"},
        added_scalar_rows=len(p.blocks), added_equalities=len(p.equations),
        geometric_local_theorem_is_an_explicit_source_premise=True,
        geometric_local_theorem_source="manuscripts/finite_volume57_consolidated.tex, elementary families / core-routing theorem",
        source_bindings=before, all_original_rows_and_coordinates_retained=True,
        accepted_bounds_changed=False, independent_source_review_complete=False)
    metadata = dict(old, moment_coordinates={**old["moment_coordinates"], REGISTRY: registry},
        measure_mass_scales={**old["measure_mass_scales"], REGISTRY: 1},
        equality_labels=[*old_labels, *p.labels], equality_positive_divisors=[*old_scales, *p.equality_scales],
        coarse_face_capacity=details)
    extended = conic.model([*parent["variables"], *additions], [*parent["blocks"], *p.blocks],
        [*parent["equations"], *p.equations], metadata)
    if (extended["variables"][:len(parent["variables"])] != parent["variables"]
            or extended["blocks"][:len(parent["blocks"])] != parent["blocks"]
            or extended["equations"][:len(parent["equations"])] != parent["equations"]):
        raise ValueError("The coarse family changed an original row or coordinate")
    if _bindings() != before:
        raise ValueError("A bound source changed while extending the coarse family")
    return extended, details


def _fixture():
    """An arithmetic interface fixture, with no geometric LP claim."""
    from .cusp_rank_lift import extend as lift_ranks
    names, registries = [], {FINITE_MEASURE: [], IDEAL_MEASURE: []}
    for affine, measure, types in ((False, FINITE_MEASURE, data.finite_types()),
                                   (True, IDEAL_MEASURE, data.affine_types())):
        local = [f"u_{kind}{rank}" for kind, rank in types]
        for kind in (("A", "B", "C", "D") if affine else ("A", "B", "D")):
            local += [f"tail_{kind}_{suffix}" for suffix in
                      (("count", "rank", "square", "cube", "reciprocal") if affine else ("count", "rank"))]
        for variable in local:
            slot = ("fixture_I_" if affine else "fixture_F_")+variable
            names.append(slot)
            registries[measure].append([[variable], slot])
    names += ["triangles", "quadrilaterals", "large_faces", "extra_sides"]
    for group in GROUPS:
        names += [group+"_ideal_corner", group+"_right_corner"]
        names += [f"{group}_atom{j}" for j in range(26)]
    parent = conic.model(names, [], (), dict(threshold=57, upper_dimension=57, parity="odd",
        equality_labels=[], equality_positive_divisors=[], moment_coordinates=registries,
        measure_mass_scales={FINITE_MEASURE: 57**2, IDEAL_MEASURE: 57},
        scope="arithmetic population/interface fixture, not a claimed polytope"))
    lifted, _ = lift_ranks(parent)
    extended, details = extend(lifted)
    return extended, details


def _fixture_population(problem, finite_components, ideal_components):
    n = 57
    if sum(r for _, r in finite_components) != n or sum(r for _, r in ideal_components) != n-1:
        raise ValueError("Coarse fixtures require full vertex/link ranks")
    V = prod(r+1 for _, r in ideal_components)
    point = dict.fromkeys(problem["variables"], F(0))
    for affine, components in ((False, finite_components), (True, ideal_components)):
        fixed = set(data.affine_types() if affine else data.finite_types())
        prefix, factor = ("fixture_I_", V) if affine else ("fixture_F_", n)
        for (kind, rank), count in Counter(components).items():
            if (kind, rank) in fixed:
                point[prefix+f"u_{kind}{rank}"] += factor*count
            else:
                point[prefix+f"tail_{kind}_count"] += factor*count
                point[prefix+f"tail_{kind}_rank"] += factor*count*rank
                if affine:
                    point[prefix+f"tail_{kind}_square"] += F(factor*count*rank*rank, n)
                    point[prefix+f"tail_{kind}_cube"] += F(factor*count*rank**3, n*n)
                    point[prefix+f"tail_{kind}_reciprocal"] += F(factor*count, rank+1)
                    point[f"cusp_rank_{kind}{rank}"] += factor*count
    finite_paid = F(sum(paid_pairs(kind, rank) for kind, rank in finite_components))
    ideal_paid = sum((F(V*paid_pairs(kind, rank, True), rank+1)
                      for kind, rank in ideal_components), F(0))
    finite_corners, ideal_corners = F(comb(n, 2)), F(V*(n-1), 2)
    # Residual-only allocation tests units, not an actual face census.
    point.update(large_faces=(finite_corners+ideal_corners)/5,
        residual_ideal_corner=ideal_corners, residual_atom0=finite_corners+ideal_corners,
        coarse_paid_residual_finite=finite_paid, coarse_paid_residual_ideal=ideal_paid)
    details = problem["metadata"]["coarse_face_capacity"]
    if (conic.value(details["finite_capacity"], point) != finite_paid
            or conic.value(details["ideal_capacity"], point) != ideal_paid):
        raise ValueError("Coarse finite n^4 or ideal V*n^2 integration units failed")
    if any(conic.value(row, point) for row in problem["equations"]):
        raise ValueError("Coarse fixture violates a population identity")
    if any(conic.value(block["entries"][0][0], point) < 0 for block in problem["blocks"]):
        raise ValueError("Coarse fixture violates an allocation inequality")
    return dict(finite_paid=str(finite_paid), ideal_paid=str(ideal_paid),
        finite_column_units=str(n**4), ideal_column_units=str(V*n*n),
        no_actual_face_census_claimed=True)


def local_checks():
    """Exact counting, feature dominance and interface regression checks.

    The caller supplies the scientific watchdog. These checks authenticate
    the routing theorem's source; they do not reprove its geometric coverage.
    """
    before = _bindings()
    if before[data.LITERAL] != data.LITERAL_SHA256:
        raise ValueError("The retained literal table hash differs")
    source = data.literal_module()
    fixed, literal_pairs = {"finite": 0, "ideal": 0}, {"finite": 0, "ideal": 0}
    long_finite, long_affine = 0, 0

    def check_type(kind, rank, affine):
        graph = data.graph(kind, rank, affine)
        order, total = len(graph), 0
        for i in range(order):
            for j, distance in _distances(graph, i).items():
                if i >= j:
                    continue
                paid = int(order <= 17 or distance <= 9)
                weight = (source.affine_weight(kind, order, i, j) if affine else
                          source.finite_same_weight((kind, rank), i, j))
                if not 0 <= weight <= paid:
                    raise ValueError("A literal ordinary feature exceeds the coarse payment")
                total += paid
                literal_pairs["ideal" if affine else "finite"] += 1
        if total != paid_pairs(kind, rank, affine) or total > 9*order:
            raise ValueError("A connected coarse count or linear cap failed")
        return total

    for affine, types in ((False, data.finite_types()), (True, data.affine_types())):
        for kind, rank in types:
            check_type(kind, rank, affine)
            fixed["ideal" if affine else "finite"] += 1
    for kind, (minimum, _) in data.FINITE_TAIL.items():
        for rank in range(minimum, 58):
            if check_type(kind, rank, False) != 9*rank-(44 if kind == "D" else 45):
                raise ValueError("A complete finite tail count failed")
            long_finite += 1
    for kind in ("A", "B", "C", "D"):
        for rank in range(25, 57):
            if check_type(kind, rank, True) != _long_affine_pairs(kind, rank):
                raise ValueError("A complete affine rank-bin count failed")
            long_affine += 1
    # A contextual corner contributes exactly one corresponding intrinsic
    # atom: its ordinary entry equals that atom's .0/.5/1 baseline. Each
    # of these complete marked components has order <=17 and is fully paid.
    marked_pairs = ((0, 12), (0, 13), (0, 13), (1, 14), (1, 13), (1, 14),
                    (1, 12), (3, 14), (0, 14), (0, 15), (0, 12), (0, 13), (0, 11), (0, 12))
    for component, baseline, pair in zip(data.SAME_TYPES[:14], data.SAME_BASELINES[:14], marked_pairs, strict=True):
        if component[1] > 17 or source.finite_same_weight(component, *pair) != baseline:
            raise ValueError("Contextual atom consumption does not match its ordinary baseline")
    if FINITE_PAID_ATOMS != (1, *range(4, 18)):
        raise ValueError("The nonconsumed D28 atom must remain excluded")
    problem, details = _fixture()
    mixed_cases = (
        ([("A", 1)]*57, [("A", 1)]*56),
        ([("D", 17), ("D", 17), ("D", 23)], [("A", 25), ("B", 31)]),
        ([("B", 21), ("D", 22), ("A", 14)], [("C", 25), ("D", 25), ("E", 6)]),
        ([("D", 28), ("A", 29)], [("D", 30), ("E", 8), ("E", 7), ("E", 6), ("F", 4), ("A", 1)]),
    )
    units = [_fixture_population(problem, f, i) for f, i in mixed_cases]
    if details["added_scalar_rows"] != 20 or details["added_equalities"] != 2:
        raise ValueError("The six-total allocation interface changed")
    if _bindings() != before:
        raise ValueError("A bound source changed during coarse local checks")
    return dict(status="COARSE_FACE_CAPACITY_LOCAL_CHECKS_PASSED", dimension=57,
        complete_fixed_types_checked=fixed, complete_finite_tail_ranks_checked=long_finite,
        complete_affine_rank_bins_checked=long_affine, literal_pair_dominance_checks=literal_pairs,
        contextual_finite_atom_roles_checked=14, coarse_totals_added=6,
        scalar_rows_added=20, equality_rows_added=2, mixed_population_unit_checks=units,
        original_rows_and_coordinates_literally_retained=True,
        geometric_local_theorem_remains_a_source_premise=True,
        source_bindings=before, accepted_bounds_changed=False)
