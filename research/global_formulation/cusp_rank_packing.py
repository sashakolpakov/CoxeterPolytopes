"""Exact rank56 product-cusp count projection by reflected rank paths.

The parent already has EVERY short/exceptional affine type and EVERY
long A/B/C/D rank25..56, in count/n units with n=57.  Introduce no new
rank bins.  Use ALL arcs q -> q+r in the DAG 0<=q<q+r<=56.  A complete
product cusp gives a path, with mass equal to its parent's raw ideal
vertex mass/57.  Average with the reversed path.  The reflected arc is
(56-q-r,r); one variable is the SUM of flows in this reflection orbit,
and an oriented member has flow variable/orbit_size.  There are812
orbits, including28 self-reflected arcs.

For every r, match total rank-r arc occupation to ALL existing affine
factor counts of rank r.  Conservation at q is the negative of that at
56-q.  The self-reflected state28 balance is identically zero; retain
only states0..27, with source raw ideal mass/57.  The measure denominator
is57, NOT56.  Unfolding and acyclic flow decomposition give a mixture of
complete rank56 paths.  Conditional assignment of types at each rank
realizes the exact first-moment factor-count projection.  Higher moments
and geometric realizability are not asserted by this count projection.

Every partition containing rank55 must also contain rank1.  An exact
network certificate uses edge cost c_1=1,c_55=-1, all other c_r=0, and
potential h(1)=1,h(55)=-1,h(q)=0 otherwise.  On EVERY arc, c_r>=h(q+r)-h(q).
Both endpoint potentials vanish.  Hence rank1_count-rank55_count is a
sum of nonnegative arc slacks modulo occupation/conservation equations.
extend() verifies that affine identity exactly, and local_checks() tests
a fractional rank55 population satisfying aggregate rank but violating
this necessary inequality.  All original rows/registries/scales remain.

This is a complete integer rank/type family at fixed dimension57, not
a selected diagram list or an infinite-tail reduction.  Every hypothetical
polytope lifts by counting its actual complete affine product factors.
Scientific checks run only when explicitly called by the coordinator.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from . import conic, cusp_rank_lift, data
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
N, R = 57, 56
IDEAL, PATHS = "projected_ideal_vertices", "cusp_rank_paths"
FAMILIES = ("A", "B", "C", "D")
SUFFIXES = ("count", "rank", "square", "cube", "reciprocal")
SOURCES = ("research/global_formulation/cusp_rank_packing.py",
    "research/global_formulation/cusp_rank_lift.py", "research/global_formulation/data.py",
    "research/global_formulation/conic.py", "research/global_formulation/moments.py",
    "research/global_formulation/polynomial.py")


def _add(row, variable, coefficient):
    value = row.get(variable, F(0))+F(coefficient)
    if value:
        row[variable] = value
    else:
        row.pop(variable, None)


def _population_coordinates(parent):
    meta = parent["metadata"]
    if (meta.get("threshold"), meta.get("upper_dimension"), meta.get("parity")) != (N, N, "odd"):
        raise ValueError("The cusp packing family has fixed dimension57 scope")
    lift = meta.get("cusp_rank_lift", {})
    if (lift.get("n"), lift.get("minimum_rank"), lift.get("maximum_rank")) != (N, 25, R):
        raise ValueError("First attach the COMPLETE affine rank lift")
    slots = {tuple(m): variable for m, variable in meta["moment_coordinates"][IDEAL]}
    scale = F(meta["measure_mass_scales"][IDEAL])
    if scale <= 0 or F(lift["shared_mass_scale"]) != scale:
        raise ValueError("The original ideal and rank-bin units differ")
    records = [dict(family=kind, rank=rank, variable=slots[(f"u_{kind}{rank}",)],
                    source="original complete short/exceptional affine type")
               for kind, rank in data.affine_types()]
    seen = set()
    for item in lift["weights"]:
        kind, rank = item["family"], item["rank"]
        if (kind not in FAMILIES or type(rank) is not int or not 25 <= rank <= R
                or (kind, rank) in seen):
            raise ValueError("A long affine family/rank is invalid or repeated")
        expected = cusp_rank_lift.coefficients(rank, N)
        if any(F(item["coefficients"][suffix]) != expected[suffix] for suffix in SUFFIXES):
            raise ValueError("A complete affine rank-bin count has wrong units")
        seen.add((kind, rank))
        records.append(dict(family=kind, rank=rank, variable=item["variable"],
                            source="complete existing long affine rank bin"))
    if seen != {(kind, rank) for kind in FAMILIES for rank in range(25, R+1)}:
        raise ValueError("At least one complete affine rank bin is missing")
    mass, names = slots[()], set(parent["variables"])
    if mass not in names or not {item["variable"] for item in records} <= names:
        raise ValueError("An original ideal mass or type count is undeclared")
    return records, mass, scale


def extend(parent):
    """Add812 reflected arc coordinates and84 equations; keep every parent row."""
    old = parent["metadata"]
    if "cusp_rank_packing" in old or PATHS in old["moment_coordinates"]:
        raise ValueError("The complete cusp rank-packing family is already attached")
    populations, mass, scale = _population_coordinates(parent)
    names = set(parent["variables"])
    p, arcs, registry, additions = Program(), [], [], []
    balances = [{} for _ in range(R+1)]
    rank_arcs = {rank: {} for rank in range(1, R+1)}
    for rank in range(1, R+1):
        for start in range((R-rank)//2+1):
            reflected = R-start-rank
            members = (start,) if start == reflected else (start, reflected)
            variable = f"cusp_rank_arc_{start}_{rank}"
            if variable in names:
                raise ValueError("A reflected cusp-flow coordinate collides with its parent")
            entry = dict(variable=variable, rank=rank, start=start,
                         reflected_start=reflected, orbit_size=len(members))
            arcs.append(entry); additions.append(variable)
            registry.append([[f"arc_{start}_{rank}"], variable])
            p.ge(variable+"_nonnegative", conic.form(**{variable: 1}))
            rank_arcs[rank][variable] = F(1)
            for q in members:
                _add(balances[q], variable, F(1, len(members)))
                _add(balances[q+rank], variable, -F(1, len(members)))
    _add(balances[0], mass, -F(1, N))
    _add(balances[R], mass, F(1, N))
    occupation = {}
    for rank in range(1, R+1):
        population = conic.plus(*(conic.form(**{item["variable"]: 1})
                                  for item in populations if item["rank"] == rank))
        occupation[rank] = conic.plus(rank_arcs[rank], conic.times(-1, population))
        p.eq(f"complete_cusp_rank_occupation_{rank}", occupation[rank])
    for q in range(R//2+1):
        if balances[R-q] != conic.times(-1, balances[q]):
            raise ValueError("Reflected cusp conservation is not antisymmetric")
    if balances[R//2]:
        raise ValueError("The self-reflected state28 balance must vanish identically")
    representatives = tuple(range(R//2))
    for q in representatives:
        p.eq(f"complete_cusp_path_conservation_{q}", balances[q])
    if (len(arcs), sum(a["orbit_size"] == 1 for a in arcs), len(p.equations)) != (812, 28, 84):
        raise ValueError("The complete812-orbit/28-fixed-arc/84-equation interface changed")

    def potential(q):
        return int(q == 1)-int(q == R-1)

    rank1 = conic.plus(*(conic.form(**{item["variable"]: 1})
                        for item in populations if item["rank"] == 1))
    rank55 = conic.plus(*(conic.form(**{item["variable"]: 1})
                         for item in populations if item["rank"] == R-1))
    packing_inequality = conic.plus(rank1, conic.times(-1, rank55))
    slack = {}
    for entry in arcs:
        members = ((entry["start"],) if entry["orbit_size"] == 1
                   else (entry["start"], entry["reflected_start"]))
        cost = int(entry["rank"] == 1)-int(entry["rank"] == R-1)
        coefficient = sum((cost-potential(q+entry["rank"])+potential(q)
                           for q in members), F(0))/entry["orbit_size"]
        if coefficient < 0:
            raise ValueError("The complete rank55 network-potential slack must be nonnegative")
        _add(slack, entry["variable"], coefficient)
    identity = conic.plus(packing_inequality, conic.times(-1, slack), occupation[1],
        conic.times(-1, occupation[R-1]), *(conic.times(2*potential(q), balances[q])
                                             for q in representatives))
    if identity:
        raise ValueError("The exact rank55-requires-rank1 network certificate failed")
    labels, divisors = list(old["equality_labels"]), list(old["equality_positive_divisors"])
    if len(labels) != len(parent["equations"]) or len(divisors) != len(labels):
        raise ValueError("The original equality/scale registry is incomplete")
    details = dict(n=N, total_factor_rank=R, parent_ideal_measure=IDEAL,
        parent_mass_slot=mass, path_measure=PATHS, shared_mass_scale=scale,
        source_flow_units="parent raw ideal vertex mass/57",
        arc_units="sum of raw count/57 oriented flows in a reflection orbit",
        complete_type_count_coordinates=populations, arcs=arcs,
        independent_conservation_states=list(representatives),
        self_reflected_state=28, middle_balance_identically_zero=True,
        unfolded_arc_count=R*(R+1)//2, reflected_arc_orbits=812, self_reflected_arcs=28,
        added_coordinates=len(additions), added_equalities=len(p.equations), added_nonnegative_rows=len(p.blocks),
        no_new_rank_bins=True, exact_integer_factor_count_projection=True,
        rank1_minus_rank55_inequality=packing_inequality,
        nonnegative_network_certificate_slack=slack, complete_network_certificate_verified=True,
        higher_moment_or_geometric_realizability_asserted=False,
        actual_polytope_lift="research/global_formulation/cusp_rank_packing.py module derivation")
    metadata = dict(old,
        moment_coordinates={**old["moment_coordinates"], PATHS: registry},
        measure_mass_scales={**old["measure_mass_scales"], PATHS: scale},
        equality_labels=[*labels, *p.labels], equality_positive_divisors=[*divisors, *p.equality_scales],
        cusp_rank_packing=details)
    child = conic.model([*parent["variables"], *additions], [*parent["blocks"], *p.blocks],
        [*parent["equations"], *p.equations], metadata)
    if (child["variables"][:len(parent["variables"])] != parent["variables"]
            or child["blocks"][:len(parent["blocks"])] != parent["blocks"]
            or child["equations"][:len(parent["equations"])] != parent["equations"]):
        raise ValueError("Cusp rank packing changed an original row or coordinate")
    return child, details


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _fixture_parent():
    names, registry = ["fixture_ideal_mass"], [[[], "fixture_ideal_mass"]]
    rank = {"fixture_ideal_mass": -F(R, N)}
    p = Program()
    p.ge("fixture_ideal_mass_nonnegative", conic.form(fixture_ideal_mass=1))
    for kind, r in data.affine_types():
        variable = f"fixture_u_{kind}{r}"
        names.append(variable); registry.append([[f"u_{kind}{r}"], variable]); rank[variable] = F(r)
        p.ge(variable+"_nonnegative", conic.form(**{variable: 1}))
    for kind in FAMILIES:
        for suffix in SUFFIXES:
            variable = f"fixture_tail_{kind}_{suffix}"
            names.append(variable); registry.append([[f"tail_{kind}_{suffix}"], variable])
            if suffix == "rank":
                rank[variable] = F(1)
    p.eq("fixture_total_cusp_rank", rank)
    parent = conic.model(names, p.blocks, p.equations, dict(threshold=N, upper_dimension=N,
        parity="odd", equality_labels=p.labels, equality_positive_divisors=p.equality_scales,
        moment_coordinates={IDEAL: registry}, measure_mass_scales={IDEAL: N},
        scope="arithmetic complete cusp rank-path fixture, not a geometric model"))
    return cusp_rank_lift.extend(parent)[0]


def _set_factor(point, kind, rank, count):
    if (kind, rank) in set(data.affine_types()):
        point[f"fixture_u_{kind}{rank}"] += F(count, N)
    else:
        point[f"cusp_rank_{kind}{rank}"] += F(count, N)
        point[f"fixture_tail_{kind}_count"] += F(count, N)
        point[f"fixture_tail_{kind}_rank"] += F(count*rank, N)
        point[f"fixture_tail_{kind}_square"] += F(count*rank*rank, N*N)
        point[f"fixture_tail_{kind}_cube"] += F(count*rank**3, N**3)
        point[f"fixture_tail_{kind}_reciprocal"] += F(count, N*(rank+1))


def _population(parent, child, details, components):
    if sum(rank for _, rank in components) != R:
        raise ValueError("A complete cusp fixture must have total rank56")
    point = dict.fromkeys(child["variables"], F(0)); point["fixture_ideal_mass"] = F(1)
    for (kind, rank), count in Counter(components).items():
        _set_factor(point, kind, rank, count)
    used = 0
    for _, rank in components:
        start = min(used, R-used-rank)
        point[f"cusp_rank_arc_{start}_{rank}"] += F(1, N)
        used += rank
    if any(conic.value(row, point) for row in child["equations"]):
        raise ValueError("An integer product link violates cusp packing or moment units")
    if any(conic.value(block["entries"][0][0], point) < 0 for block in child["blocks"]):
        raise ValueError("An integer product link violates path nonnegativity")
    odd = sum(rank % 2 for _, rank in components)
    if odd % 2:
        raise ValueError("A rank56 partition has an odd number of odd-rank parts")
    expected = F(sum(rank == 1 for _, rank in components)-sum(rank == R-1 for _, rank in components), N)
    if conic.value(details["rank1_minus_rank55_inequality"], point) != expected or expected < 0:
        raise ValueError("Rank55 does not receive its required rank1 companion")
    scale = F(details["shared_mass_scale"])
    source = sum((F(1, entry["orbit_size"])*point[entry["variable"]]
                  for entry in details["arcs"] if entry["start"] == 0), F(0))
    if scale*source != scale*point["fixture_ideal_mass"]/N:
        raise ValueError("The cusp source flow used56 instead of ambient denominator57")
    return dict(factors=len(components), odd_rank_factors=odd,
        rank55_companion_slack=str(expected), total_rank=R)


def local_checks():
    """Complete rank directions, rank55 obstruction, reflection and all units."""
    before = _bindings()
    parent = _fixture_parent(); child, details = extend(parent)
    directions = 0
    for item in details["complete_type_count_coordinates"]:
        _population(parent, child, details,
                    [(item["family"], item["rank"])]+[("A", 1)]*(R-item["rank"]))
        directions += 1
    cases = (
        [("A", 56)], [("A", 55), ("A", 1)], [("B", 55), ("A", 1)],
        [("C", 25), ("D", 31)], [("C", 25), ("D", 25), ("E", 6)],
        [("D", 28), ("C", 28)], [("A", 27), ("A", 29)],
        [("A", 28), ("A", 28)], [("A", 14), ("A", 28), ("A", 14)],
        [("D", 30), ("E", 8), ("E", 7), ("E", 6), ("F", 4), ("A", 1)],
        [("A", 1)]*56, [("C", 2)]*28,
    )
    mixed = [_population(parent, child, details, components) for components in cases]
    fake = dict.fromkeys(child["variables"], F(0)); fake["fixture_ideal_mass"] = F(1)
    _set_factor(fake, "A", 55, F(R, R-1))
    if any(conic.value(row, fake) for row in parent["equations"]):
        raise ValueError("The fractional rank55 fixture must pass aggregate rank and old bin ties")
    if any(conic.value(block["entries"][0][0], fake) < 0 for block in parent["blocks"]):
        raise ValueError("The fractional rank55 fixture must pass the arithmetic parent cones")
    slack = conic.value(details["rank1_minus_rank55_inequality"], fake)
    if slack != -F(R, N*(R-1)):
        raise ValueError("The rank55-without-rank1 separator has the wrong units")
    old, new = parent["metadata"], child["metadata"]
    if any(new["moment_coordinates"][name] != registry for name, registry in old["moment_coordinates"].items()):
        raise ValueError("A parent moment registry changed")
    if (new["measure_mass_scales"][IDEAL] != old["measure_mass_scales"][IDEAL]
            or new["measure_mass_scales"][PATHS] != old["measure_mass_scales"][IDEAL]):
        raise ValueError("The cusp path lift changed the common ideal integration scale")
    if _bindings() != before:
        raise ValueError("A source changed during complete cusp packing checks")
    return dict(status="COMPLETE_CUSP_RANK_PACKING_LOCAL_CHECKS_PASSED",
        complete_type_rank_directions_checked=directions, reflected_arc_orbits=812,
        self_reflected_arcs=28, independent_conservation_states=list(range(28)),
        middle_state28_balance_identically_zero=True, added_coordinates=812, added_equalities=84,
        no_new_rank_bins=True, source_denominator=57, even_total_rank_parity_checked=True,
        complete_rank55_network_certificate_verified=True,
        fractional_rank55_without_rank1_rejected=True, exact_separator_slack=str(slack),
        mixed_integer_product_regressions=mixed, source_bindings=before,
        original_rows_registries_scales_and_coordinates_retained=True, accepted_bounds_changed=False,
        scope="complete integer cusp rank/type-count projection; no global geometric realization")
