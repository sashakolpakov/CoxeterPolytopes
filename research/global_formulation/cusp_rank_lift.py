"""Complete fixed-dimension rank occupation lift for long affine factors.

Every complete cusp in dimension57 has total affine-factor rank56.  A long
factor in the parent's A/B/C/D families has integer rank25<=r<=56.  For
EACH such family and EVERY such rank introduce its count divided by n,
integrated against the SAME ideal-vertex population and expressed in the
same raw moment units.  The five reconstructed state statistics are

    count      = sum_r w_r,
    rank       = sum_r r*w_r,
    square     = sum_r (r*r/n)*w_r,
    cube       = sum_r (r*r*r/(n*n))*w_r,
    reciprocal = sum_r w_r/(r+1).

The factor n in the square and n^2 in the cube are mandatory: the parent
state coordinates are respectively sum(r^2/n^2) and sum(r^3/n^3), whereas
w_r counts factors divided by n.  The common positive measure mass_scale
cancels from these identities.  All weights are nonnegative.

This is a complete occupation lift over a finite rank interval, not a list
of selected cusp diagrams.  Every actual product cusp supplies the count
of every factor rank.  Its short/exceptional factors and every original
feature, incidence, moment and constraint remain in the parent unchanged.
The extension does not assert that arbitrary rank-bin populations can be
assembled into individual rank56 cusps; it only imposes these necessary
first-moment identities.  Its scope is fixed n=57, not an infinite tail.

Source-bound arithmetic regressions are available through local_checks().
They must be executed by the coordinating scientific watchdog, not import
side effects.  This module performs no scientific work on import.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from . import conic, data
from .moments import Program


ROOT = Path(__file__).resolve().parents[2]
FAMILIES = ("A", "B", "C", "D")
SUFFIXES = ("count", "rank", "square", "cube", "reciprocal")
IDEAL_MEASURE = "projected_ideal_vertices"
BIN_MEASURE = "cusp_rank_bins"
SOURCES = (
    "research/global_formulation/cusp_rank_lift.py",
    "research/global_formulation/conic.py",
    "research/global_formulation/data.py",
    "research/global_formulation/moments.py",
    "research/global_formulation/polynomial.py",
)


def coefficients(rank, n):
    """Parent state first moments per unit of count/n at this rank."""
    return dict(count=F(1), rank=F(rank), square=F(rank*rank, n),
                cube=F(rank**3, n*n), reciprocal=F(1, rank+1))


def extend(parent):
    """Return a literal parent extension and its complete rank-bin schema."""
    old = parent["metadata"]
    if (old.get("threshold"), old.get("upper_dimension"), old.get("parity")) != (57, 57, "odd"):
        raise ValueError("The complete cusp-rank lift is specified at dimension57")
    n, minimum, maximum = 57, data.AFFINE_MINIMUM, 56
    if minimum != 25:
        raise ValueError("The retained parent long-factor threshold must be25")
    if BIN_MEASURE in old["moment_coordinates"] or "cusp_rank_lift" in old:
        raise ValueError("The complete rank-bin lift has already been registered")
    slots = {tuple(m): slot for m, slot in old["moment_coordinates"][IDEAL_MEASURE]}
    scale = F(old["measure_mass_scales"][IDEAL_MEASURE])
    if scale <= 0:
        raise ValueError("The parent ideal integration scale must be positive")
    parent_names = set(parent["variables"])
    p, weights, registry = Program(), [], []
    by_family = {}
    for kind in FAMILIES:
        by_family[kind] = []
        for rank in range(minimum, maximum+1):
            variable = f"cusp_rank_{kind}{rank}"
            if variable in parent_names:
                raise ValueError("A rank-bin variable collides with an original coordinate")
            values = coefficients(rank, n)
            entry = dict(family=kind, rank=rank, variable=variable, coefficients=values)
            weights.append(entry)
            by_family[kind].append(entry)
            registry.append([[f"weight_{kind}{rank}"], variable])
            p.ge(variable+"_nonnegative", conic.form(**{variable: 1}))
        for suffix in SUFFIXES:
            original = slots[(f"tail_{kind}_{suffix}",)]
            if original not in parent_names:
                raise ValueError("A parent moment is absent from its declared registry")
            equation = conic.plus(conic.form(**{original: 1}), *(
                conic.form(**{entry["variable"]: -entry["coefficients"][suffix]})
                for entry in by_family[kind]))
            p.eq(f"complete_cusp_rank_{kind}_{suffix}", equation)
    if len(weights) != 128 or len(p.equations) != 20 or len(p.blocks) != 128:
        raise ValueError("Expected all128 rank bins and all20 reconstruction identities")
    old_labels = list(old.get("equality_labels", []))
    old_scales = list(old.get("equality_positive_divisors", []))
    if len(old_labels) != len(parent["equations"]) or len(old_scales) != len(old_labels):
        raise ValueError("Preserve a fully labelled/scaled parent equality system")
    details = dict(n=n, minimum_rank=minimum, maximum_rank=maximum,
        parent_ideal_measure=IDEAL_MEASURE, bin_measure=BIN_MEASURE,
        shared_mass_scale=scale, weight_units="parent raw integrated count/n",
        weights=weights, added_nonnegative_coordinates=len(weights),
        added_equalities=len(p.equations), all_original_coordinates_and_rows_retained=True,
        complete_family_scope="each of A/B/C/D at EVERY integer rank25..56",
        individual_cusp_rank_partition_realizability_asserted=False,
        actual_polytope_lift="research/global_formulation/cusp_rank_lift.py")
    metadata = dict(old,
        moment_coordinates={**old["moment_coordinates"], BIN_MEASURE: registry},
        measure_mass_scales={**old["measure_mass_scales"], BIN_MEASURE: scale},
        equality_labels=[*old_labels, *p.labels],
        equality_positive_divisors=[*old_scales, *p.equality_scales],
        cusp_rank_lift=details)
    extended = conic.model([*parent["variables"], *(entry["variable"] for entry in weights)],
        [*parent["blocks"], *p.blocks], [*parent["equations"], *p.equations], metadata)
    if (extended["variables"][:len(parent["variables"])] != parent["variables"]
            or extended["blocks"][:len(parent["blocks"])] != parent["blocks"]
            or extended["equations"][:len(parent["equations"])] != parent["equations"]):
        raise ValueError("The complete rank lift changed an original row or coordinate")
    return extended, details


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _fixture_parent():
    """An arithmetic schema fixture, not a claimed geometric LP."""
    names, registry = ["fixture_ideal_mass"], [[[], "fixture_ideal_mass"]]
    for kind in FAMILIES:
        for suffix in SUFFIXES:
            name = f"fixture_{kind}_{suffix}"
            names.append(name)
            registry.append([[f"tail_{kind}_{suffix}"], name])
    return conic.model(names, [dict(name="fixture_ideal_mass_nonnegative",
        entries=[[conic.form(fixture_ideal_mass=1)]])], (), dict(threshold=57,
        upper_dimension=57, parity="odd", scope="arithmetic rank-normalization fixture only",
        equality_labels=[], equality_positive_divisors=[],
        moment_coordinates={IDEAL_MEASURE: registry}, measure_mass_scales={IDEAL_MEASURE: 57}))


def _check_population(parent, lifted, details, components):
    """Evaluate an actual rank population in raw moment units with mass1."""
    n = details["n"]
    if sum(rank for _, rank in components) != n-1:
        raise ValueError("A complete cusp-population fixture must have total rank56")
    short = set(data.affine_types())
    point = dict.fromkeys(lifted["variables"], F(0))
    point["fixture_ideal_mass"] = F(1)
    bins = Counter()
    for kind, rank in components:
        if (kind, rank) in short:
            continue
        if kind not in FAMILIES or not details["minimum_rank"] <= rank <= details["maximum_rank"]:
            raise ValueError("An affine factor is outside the complete fixture schema")
        bins[kind, rank] += 1
    # Construct old values from their definitions independently of the
    # reconstruction-coefficient helper used by extend().
    for (kind, rank), count in bins.items():
        point[f"fixture_{kind}_count"] += F(count, n)
        point[f"fixture_{kind}_rank"] += F(count*rank, n)
        point[f"fixture_{kind}_square"] += F(count*rank*rank, n*n)
        point[f"fixture_{kind}_cube"] += F(count*rank**3, n**3)
        point[f"fixture_{kind}_reciprocal"] += F(count, n*(rank+1))
        point[f"cusp_rank_{kind}{rank}"] = F(count, n)
    if any(conic.value(row, point) for row in lifted["equations"]):
        raise ValueError("The complete rank population fails an exact reconstruction identity")
    if any(conic.value(block["entries"][0][0], point) < 0 for block in lifted["blocks"]):
        raise ValueError("The complete rank population fails nonnegativity")
    # Multiplication by the shared scale gives the SAME integrated moments
    # before and after the lift; none of the five columns uses a new unit.
    scale = F(details["shared_mass_scale"])
    old_slots = {tuple(m): slot for m, slot in parent["metadata"]["moment_coordinates"][IDEAL_MEASURE]}
    for kind in FAMILIES:
        for suffix in SUFFIXES:
            rhs = sum((entry["coefficients"][suffix]*point[entry["variable"]]
                       for entry in details["weights"] if entry["family"] == kind), F(0))
            if scale*point[old_slots[(f"tail_{kind}_{suffix}",)]] != scale*rhs:
                raise ValueError("A shared integrated first moment changed its unit")
    return dict(complete_cusp_rank=56, long_factor_bins=len(bins),
        short_and_exceptional_factor_count=sum(count for (kind, rank), count in Counter(components).items()
                                               if (kind, rank) in short))


def local_checks():
    """Source-bound exact regressions; caller owns the scientific watchdog."""
    before = _bindings()
    parent = _fixture_parent()
    lifted, details = extend(parent)
    directions = 0
    for kind in FAMILIES:
        for rank in range(details["minimum_rank"], details["maximum_rank"]+1):
            _check_population(parent, lifted, details,
                              [(kind, rank)]+[("A", 1)]*(56-rank))
            directions += 1
    cases = (
        [("D", 56)],
        [("A", 25), ("B", 31)],
        [("C", 25), ("D", 25), ("E", 6)],
        [("B", 25), ("C", 25)]+[("A", 1)]*6,
        [("A", 1)]*56,
        [("D", 30), ("E", 8), ("E", 7), ("E", 6), ("F", 4), ("A", 1)],
    )
    mixed = [_check_population(parent, lifted, details, components) for components in cases]
    old = parent["metadata"]
    new = lifted["metadata"]
    if (new["moment_coordinates"][IDEAL_MEASURE] != old["moment_coordinates"][IDEAL_MEASURE]
            or new["measure_mass_scales"][IDEAL_MEASURE] != old["measure_mass_scales"][IDEAL_MEASURE]
            or new["measure_mass_scales"][BIN_MEASURE] != old["measure_mass_scales"][IDEAL_MEASURE]):
        raise ValueError("The old registry or the common measure scale changed")
    if _bindings() != before:
        raise ValueError("A source changed during the complete-rank lift regressions")
    return dict(status="COMPLETE_CUSP_RANK_LIFT_LOCAL_CHECKS_PASSED",
        all_family_rank_directions_checked=directions, endpoints_checked_in_every_family=True,
        added_nonnegative_coordinates=128, reconstruction_identities=20,
        mixed_complete_population_regressions=mixed, original_registry_unchanged=True,
        original_rows_and_coordinates_literally_retained=True,
        source_bindings=before, accepted_bounds_changed=False,
        regression_scope="exact rank occupation, all five column units and literal retention; no global solve")
