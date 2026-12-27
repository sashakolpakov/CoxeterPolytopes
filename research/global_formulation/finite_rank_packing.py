"""Complete rank57 spherical-forest population packing by reflected DAG flow.

Introduce EVERY long A/B/D rank through57, excluding explicit D28 from
the long D bins.  A bin has the parent's raw integrated count/n units.
Its coefficients in count/rank/square/cube are 1,r,r^2/n,r^3/n^2.

Use ALL arcs q -> q+r, 0<=q<q+r<=57.  Every typed rank57 forest, in
any order, gives a path.  Give it the parent's raw vertex mass/n and
average with the reversed path.  Reflection sends (q,r) to (57-q-r,r).
One variable stores the SUM of flows in this orbit; each oriented flow
is that variable/orbit_size.  There are exactly841 orbits.  The total
occupation of rank r is the sum of its orbit variables.  Match this
to all fixed type counters and complete long bins of rank r.
Conservation is antisymmetric under reflection, so states0..28 suffice;
the source flow is raw finite-vertex mass/57.

Conversely, unfolding gives a nonnegative acyclic source-to-sink flow,
hence a mixture of rank57 paths.  At each rank distribute types in
their marginal proportions.  This realizes the entire first-moment
type-count projection by integer forests.  It does not assert that
the parent's higher moments or any hyperbolic polytope are realized.
No selected diagram list is used.  The scope is fixed n=57.

For h(q)=q%2, odd-rank occupation minus source flow equals twice the
nonnegative odd-to-even arc flow modulo the conservation/occupation
equations.  local_checks verifies this affine identity and an all-even
fractional counterexample.  It also checks every complete type/rank
direction, reversal, canonical D28 placement, all four moment units
and literal parent retention.  The coordinator owns its execution;
no scientific work is performed on import.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from . import conic, data
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
N = 57
FINITE = "projected_finite_vertices"
BINS, PATHS = "finite_rank_bins", "finite_rank_paths"
FAMILIES = ("A", "B", "D")
SUFFIXES = ("count", "rank", "square", "cube")
SOURCES = ("research/global_formulation/finite_rank_packing.py",
    "research/global_formulation/data.py", "research/global_formulation/conic.py",
    "research/global_formulation/moments.py", "research/global_formulation/polynomial.py")


def _add(row, name, coefficient):
    value = row.get(name, F(0))+F(coefficient)
    if value:
        row[name] = value
    else:
        row.pop(name, None)


def _coefficients(rank):
    return dict(count=F(1), rank=F(rank), square=F(rank*rank, N), cube=F(rank**3, N*N))


def extend(parent):
    """Return a literal parent extension and the complete rank-flow schema."""
    old = parent["metadata"]
    if (old.get("threshold"), old.get("upper_dimension"), old.get("parity")) != (N, N, "odd"):
        raise ValueError("The finite packing family has fixed dimension57 scope")
    if ("finite_rank_packing" in old or BINS in old["moment_coordinates"]
            or PATHS in old["moment_coordinates"]):
        raise ValueError("The finite rank-packing family is already attached")
    slots = {tuple(m): slot for m, slot in old["moment_coordinates"][FINITE]}
    scale = F(old["measure_mass_scales"][FINITE])
    names, mass = set(parent["variables"]), slots[()]
    if scale <= 0 or mass not in names:
        raise ValueError("The original finite vertex mass/unit is invalid")
    p, additions, bin_registry, path_registry = Program(), [], [], []
    bins, populations = [], []
    for kind, rank in data.finite_types():
        variable = slots[(f"u_{kind}{rank}",)]
        if variable not in names:
            raise ValueError("A complete fixed spherical type count is missing")
        populations.append(dict(family=kind, rank=rank, variable=variable, source="original fixed type"))
    for kind in FAMILIES:
        family = []
        for rank in range(data.FINITE_TAIL[kind][0], N+1):
            if kind == "D" and rank == 28:
                continue
            variable = f"finite_rank_{kind}{rank}"
            if variable in names:
                raise ValueError("A finite rank bin collides with its parent")
            entry = dict(family=kind, rank=rank, variable=variable, coefficients=_coefficients(rank))
            bins.append(entry); family.append(entry); additions.append(variable)
            populations.append(dict(family=kind, rank=rank, variable=variable, source="complete long rank bin"))
            bin_registry.append([[f"weight_{kind}{rank}"], variable])
            p.ge(variable+"_nonnegative", conic.form(**{variable: 1}))
        for suffix in SUFFIXES:
            original = slots[(f"tail_{kind}_{suffix}",)]
            if original not in names:
                raise ValueError("An original finite tail moment is absent")
            p.eq(f"complete_finite_rank_{kind}_{suffix}", conic.plus(
                conic.form(**{original: 1}), *(conic.form(**{
                    entry["variable"]: -entry["coefficients"][suffix]}) for entry in family)))

    arcs, balances = [], [{} for _ in range(N+1)]
    rank_arcs = {rank: {} for rank in range(1, N+1)}
    for rank in range(1, N+1):
        for start in range((N-rank)//2+1):
            reflected = N-start-rank
            members = (start,) if start == reflected else (start, reflected)
            variable = f"finite_rank_arc_{start}_{rank}"
            if variable in names:
                raise ValueError("A reflected flow coordinate collides with its parent")
            entry = dict(variable=variable, rank=rank, start=start,
                         reflected_start=reflected, orbit_size=len(members))
            arcs.append(entry); additions.append(variable)
            path_registry.append([[f"arc_{start}_{rank}"], variable])
            p.ge(variable+"_nonnegative", conic.form(**{variable: 1}))
            rank_arcs[rank][variable] = F(1)
            for q in members:
                _add(balances[q], variable, F(1, len(members)))
                _add(balances[q+rank], variable, -F(1, len(members)))
    _add(balances[0], mass, -F(1, N))
    _add(balances[N], mass, F(1, N))
    occupation = {}
    for rank in range(1, N+1):
        population = conic.plus(*(conic.form(**{item["variable"]: 1})
                                  for item in populations if item["rank"] == rank))
        occupation[rank] = conic.plus(rank_arcs[rank], conic.times(-1, population))
        p.eq(f"finite_rank_occupation_{rank}", occupation[rank])
    representatives = tuple(range((N+1)//2))
    for q in representatives:
        if balances[N-q] != conic.times(-1, balances[q]):
            raise ValueError("Reflected conservation is not antisymmetric")
        p.eq(f"finite_rank_path_conservation_{q}", balances[q])
    if (len(bins), len(arcs), len(p.equations)) != (109, 841, 98):
        raise ValueError("The complete109-bin/841-arc/98-equation interface changed")

    odd = conic.plus(*(conic.form(**{item["variable"]: 1}) for item in populations if item["rank"] % 2))
    odd_inequality = conic.plus(odd, conic.form(**{mass: -F(1, N)}))
    slack = {}
    for entry in arcs:
        members = ((entry["start"],) if entry["orbit_size"] == 1
                   else (entry["start"], entry["reflected_start"]))
        coefficient = sum((int(entry["rank"] % 2)-((q+entry["rank"]) % 2-q % 2)
                           for q in members), F(0))/entry["orbit_size"]
        if coefficient < 0:
            raise ValueError("The parity path slack must be nonnegative")
        _add(slack, entry["variable"], coefficient)
    identity = conic.plus(odd_inequality, conic.times(-1, slack),
        *(occupation[rank] for rank in range(1, N+1) if rank % 2),
        *(conic.times(2*(q % 2)-1, balances[q]) for q in representatives))
    if identity:
        raise ValueError("The exact odd-rank packing identity failed")

    old_labels, old_scales = list(old["equality_labels"]), list(old["equality_positive_divisors"])
    if len(old_labels) != len(parent["equations"]) or len(old_scales) != len(old_labels):
        raise ValueError("The original labelled equality system is incomplete")
    details = dict(n=N, parent_finite_measure=FINITE, shared_mass_scale=scale,
        parent_mass_slot=mass, bin_measure=BINS, path_measure=PATHS,
        bin_units="parent raw integrated count/n", source_flow_units="parent raw vertex mass/n",
        arc_units="sum of raw count/n oriented flows in a reflection orbit",
        complete_rank_bins=bins, complete_type_count_coordinates=populations, arcs=arcs,
        independent_conservation_states=list(representatives),
        reflected_conservation_equations_eliminated=True, canonical_D28_uses_original_fixed_counter=True,
        added_coordinates=len(additions), added_equalities=len(p.equations),
        added_nonnegative_rows=len(p.blocks), exact_integer_type_count_projection=True,
        odd_rank_population_inequality=odd_inequality, nonnegative_parity_arc_slack=slack,
        parity_affine_identity_verified=True, higher_moment_or_geometric_realization_asserted=False,
        actual_polytope_lift="research/global_formulation/finite_rank_packing.py module derivation")
    metadata = dict(old,
        moment_coordinates={**old["moment_coordinates"], BINS: bin_registry, PATHS: path_registry},
        measure_mass_scales={**old["measure_mass_scales"], BINS: scale, PATHS: scale},
        equality_labels=[*old_labels, *p.labels], equality_positive_divisors=[*old_scales, *p.equality_scales],
        finite_rank_packing=details)
    extended = conic.model([*parent["variables"], *additions], [*parent["blocks"], *p.blocks],
        [*parent["equations"], *p.equations], metadata)
    if (extended["variables"][:len(parent["variables"])] != parent["variables"]
            or extended["blocks"][:len(parent["blocks"])] != parent["blocks"]
            or extended["equations"][:len(parent["equations"])] != parent["equations"]):
        raise ValueError("The rank-path lift changed an original row or coordinate")
    return extended, details


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _fixture_parent():
    names, registry = ["fixture_finite_mass"], [[[], "fixture_finite_mass"]]
    rank = {"fixture_finite_mass": F(-1)}
    for kind, r in data.finite_types():
        variable = f"fixture_u_{kind}{r}"
        names.append(variable); registry.append([[f"u_{kind}{r}"], variable]); rank[variable] = F(r)
    for kind in FAMILIES:
        for suffix in SUFFIXES:
            variable = f"fixture_tail_{kind}_{suffix}"
            names.append(variable); registry.append([[f"tail_{kind}_{suffix}"], variable])
            if suffix == "rank":
                rank[variable] = F(1)
    p = Program()
    p.ge("fixture_finite_mass_nonnegative", conic.form(fixture_finite_mass=1))
    p.eq("fixture_whole_finite_rank", rank)
    return conic.model(names, p.blocks, p.equations, dict(threshold=N, upper_dimension=N,
        parity="odd", equality_labels=p.labels, equality_positive_divisors=p.equality_scales,
        moment_coordinates={FINITE: registry}, measure_mass_scales={FINITE: N*N},
        scope="arithmetic finite type-count and reflected-path fixture only"))


def _population(parent, extended, details, components):
    if sum(rank for _, rank in components) != N:
        raise ValueError("A finite forest fixture must have rank57")
    fixed = set(data.finite_types())
    point = dict.fromkeys(extended["variables"], F(0)); point["fixture_finite_mass"] = F(1)
    for (kind, rank), count in Counter(components).items():
        if (kind, rank) in fixed:
            point[f"fixture_u_{kind}{rank}"] += F(count, N)
        else:
            if (kind not in FAMILIES or not data.FINITE_TAIL[kind][0] <= rank <= N
                    or (kind == "D" and rank == 28)):
                raise ValueError("A finite type is outside the complete canonical alphabet")
            point[f"finite_rank_{kind}{rank}"] += F(count, N)
            point[f"fixture_tail_{kind}_count"] += F(count, N)
            point[f"fixture_tail_{kind}_rank"] += F(count*rank, N)
            point[f"fixture_tail_{kind}_square"] += F(count*rank*rank, N*N)
            point[f"fixture_tail_{kind}_cube"] += F(count*rank**3, N**3)
    used = 0
    for _, rank in components:
        start = min(used, N-used-rank)
        point[f"finite_rank_arc_{start}_{rank}"] += F(1, N)
        used += rank
    if any(conic.value(row, point) for row in extended["equations"]):
        raise ValueError("An integer forest fails exact packing or moment reconstruction")
    if any(conic.value(block["entries"][0][0], point) < 0 for block in extended["blocks"]):
        raise ValueError("An integer forest fails nonnegative path lifting")
    odd = sum(count for (kind, rank), count in Counter(components).items() if rank % 2)
    if conic.value(details["odd_rank_population_inequality"], point) != F(odd-1, N):
        raise ValueError("The integer parity units are wrong")
    scale = F(details["shared_mass_scale"])
    for kind in FAMILIES:
        for suffix in SUFFIXES:
            actual = sum((entry["coefficients"][suffix]*point[entry["variable"]]
                for entry in details["complete_rank_bins"] if entry["family"] == kind), F(0))
            if scale*actual != scale*point[f"fixture_tail_{kind}_{suffix}"]:
                raise ValueError("A count/rank/square/cube integration unit changed")
    return dict(components=len(components), odd_rank_components=odd, rank=N)


def local_checks():
    """Complete rank directions, reflected parity identity and exact units."""
    before = _bindings()
    parent = _fixture_parent(); extended, details = extend(parent)
    directions = 0
    for item in details["complete_type_count_coordinates"]:
        _population(parent, extended, details,
                    [(item["family"], item["rank"])]+[("A", 1)]*(N-item["rank"]))
        directions += 1
    cases = (
        [("A", 1)]*N, [("D", 16), ("D", 16), ("D", 25)],
        [("D", 28), ("D", 28), ("A", 1)], [("B", 21), ("D", 22), ("A", 14)],
        [("D", 28), ("A", 29)], [("D", 16), ("D", 28), ("D", 13)],
        [("E", 8), ("E", 7), ("E", 6), ("F", 4), ("H", 4),
         ("H", 3), ("I", 2), ("D", 4), ("B", 2), ("A", 17)],
    )
    mixed = [_population(parent, extended, details, components) for components in cases]
    fake = dict.fromkeys(extended["variables"], F(0))
    fake["fixture_finite_mass"] = F(1); fake["fixture_u_D16"] = F(1, 16)
    if any(conic.value(row, fake) for row in parent["equations"]):
        raise ValueError("The fractional all-even fixture must satisfy aggregate rank57")
    parity_slack = conic.value(details["odd_rank_population_inequality"], fake)
    if parity_slack != -F(1, N):
        raise ValueError("The exact all-even parity separator failed")
    old, new = parent["metadata"], extended["metadata"]
    if any(new["moment_coordinates"][name] != registry for name, registry in old["moment_coordinates"].items()):
        raise ValueError("A parent moment registry changed")
    if any(new["measure_mass_scales"][name] != old["measure_mass_scales"][FINITE]
           for name in (FINITE, BINS, PATHS)):
        raise ValueError("The reflected path lift changed raw finite-vertex units")
    if _bindings() != before:
        raise ValueError("A source changed during finite rank-packing regressions")
    return dict(status="COMPLETE_FINITE_RANK_PACKING_LOCAL_CHECKS_PASSED",
        complete_type_rank_directions_checked=directions, long_rank_bins=109,
        reflected_arc_orbits=841, independent_conservation_equations=29,
        added_coordinates=950, added_equalities=98, all_even_fractional_population_rejected=True,
        exact_parity_separator_slack=str(parity_slack), parity_identity_verified_over_all_arcs=True,
        D28_fixed_counter_excluded_from_long_D=True, mixed_integer_forest_regressions=mixed,
        original_registry_rows_and_coordinates_retained=True, source_bindings=before,
        accepted_bounds_changed=False,
        scope="complete integer rank/type count projection and four moment units; no geometric realization")
