"""Exact weighted conditioning covers for all rank56 cusp products.

For every factor r, H=E|sum X_ri|<=h_r=E|X_r+X_(56-r)|. Nonnegative
weights satisfying min_{sum r_i=56}sum w_ri>=1 give H<=sum w_ri*h_ri.
The complete cover family has a small LP: d0=0,d56=1,0<=w,d<=1,
dq<=d(q-r)+wr for ALL r<=q<=56. Telescoping proves coverage. Conversely
cap any cover at w=1: each changed term alone pays1. At nonnegative
observed counts this cannot increase pricing cost. Its shortest-path d
values lie in[0,1] (a single factor of any rank is available), with d56=1.
Thus this LP prices the ENTIRE nonnegative weighted conditioning family.

Optimization only proposes weights. An independent exact integer-knapsack
certificate proves the resulting row for EVERY rank partition. It is not
an adaptive random-sum DP or exact general product-height pricing. No work
runs on import. The caller owns all scientific launches and registration.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from . import conic, projected_lp_solver
from .cusp_height_support import (
    N, R, _factor_slots, knapsack_support, two_uniform_height, verify_knapsack_support,
)
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ("research/global_formulation/cusp_height_pricing.py",
    "research/global_formulation/cusp_height_support.py", "research/global_formulation/cusp_rank_lift.py",
    "research/global_formulation/projected_lp_solver.py", "research/global_formulation/conic.py",
    "research/global_formulation/data.py", "research/global_formulation/moments.py")


def _digest(value):
    return conic.digest_bytes(conic.canonical(value))


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _checked_point(parent, point):
    if set(point) != set(parent["variables"]) or any(isinstance(v, float) for v in point.values()):
        raise ValueError("Supply a complete previously verified EXACT parent point")
    exact = {name: F(value) for name, value in point.items()}
    conic.check_point(parent, exact)
    return exact


def _observations(parent, point):
    factors, mass, height, scale = _factor_slots(parent)
    observed = {r: F(0) for r in range(1, R+1)}
    for item in factors:
        value = point[item["variable"]]
        if value < 0:
            raise ValueError("A complete factor count is negative")
        observed[item["rank"]] += value
    if point[height] < 0 or point[mass] < 0:
        raise ValueError("The ideal height/mass is negative")
    return factors, mass, height, scale, observed


def _cover_model(parent_sha, point_sha, observed):
    weights = {r: f"cover_weight_{r}" for r in range(1, R+1)}
    distances = {q: f"cover_distance_{q}" for q in range(R+1)}
    p = Program()
    variables = [*weights.values(), *distances.values()]
    for name in variables:
        p.ge(name+"_nonnegative", conic.form(**{name: 1}))
        p.ge(name+"_upper", conic.form(1, **{name: -1}))
    p.eq("cover_origin", conic.form(**{distances[0]: 1}))
    p.eq("cover_terminal", conic.form(-1, **{distances[R]: 1}))
    for q in range(1, R+1):
        for r in range(1, q+1):
            p.ge(f"cover_Bellman_{q}_{r}", conic.form(
                **{weights[r]: 1, distances[q-r]: 1, distances[q]: -1}))
    problem = conic.model(variables, p.blocks, p.equations, dict(
        problem_role="height_cover_certificate_search_not_geometric_primal",
        source_master_sha256=parent_sha, source_primal_sha256=point_sha,
        total_factor_rank=R, all_rank_partition_transitions=True,
        equality_labels=p.labels, equality_positive_divisors=p.equality_scales,
        weight_cap_preserves_all_useful_covers=True, implicit_nonnegative_bounds_used=False))
    objective = conic.plus(*(conic.form(**{weights[r]: -observed[r]*two_uniform_height(r, R-r)})
                            for r in range(1, R+1)))
    return problem, objective, weights, distances


def _coverage(weights):
    if set(weights) != set(range(1, R+1)) or any(not 0 <= F(v) <= 1 for v in weights.values()):
        raise ValueError("A complete nonnegative capped weight family is required")
    proof = knapsack_support({r: -F(weights[r]) for r in range(1, R+1)})
    verify_knapsack_support(proof)
    if F(proof["support_value"]) > -1:
        raise ValueError("At least one rank partition is not covered")
    return proof


def _row(parent, weights):
    factors, _, height, scale = _factor_slots(parent)
    row = conic.form(**{height: -scale})
    for item in factors:
        r = item["rank"]
        row = conic.plus(row, conic.form(**{item["variable"]:
            scale*F(weights[r])*two_uniform_height(r, R-r)}))
    return row


def verify_pricing(parent, point, details):
    """Rebuild/replay the pricing LP and integer coverage, without a solver."""
    point = _checked_point(parent, point)
    if details.get("source_bindings") != _bindings():
        raise ValueError("A bound height-pricing source changed")
    if details.get("parent_sha256") != _digest(parent) or details.get("source_point_sha256") != _digest(point):
        raise ValueError("Pricing concerns a different master or source point")
    _, _, height, scale, observed = _observations(parent, point)
    problem, objective, _, _ = _cover_model(_digest(parent), _digest(point), observed)
    result = details["pricing_result"]
    checked = projected_lp_solver.verify_solution(problem, objective, result)
    if result.get("primal") is None:
        if details.get("weights") is not None or details.get("original_unit_row") is not None:
            raise ValueError("A cover was claimed without exact pricing feasibility")
        return dict(exact_cover_verified=False, pricing_exact_optimum=False,
                    separating_row_verified=False, reason="No exact pricing primal point")
    weights = {int(r): F(v) for r, v in details["weights"].items()}
    if set(weights) != set(range(1, R+1)) or any(weights[r] != F(result["primal"]["values"][f"cover_weight_{r}"])
                                             for r in range(1, R+1)):
        raise ValueError("Saved weights differ from the exact pricing point")
    proof = details["partition_cover_proof"]
    verify_knapsack_support(proof)
    if ({int(r): F(v) for r, v in proof["costs"].items()} != {r: -v for r, v in weights.items()}
            or F(proof["support_value"]) > -1 or any(not 0 <= v <= 1 for v in weights.values())):
        raise ValueError("The integer-knapsack proof does not cover these weights")
    row = _row(parent, weights)
    if {n: F(v) for n, v in details["original_unit_row"].items()} != row:
        raise ValueError("The height row or its integration units changed")
    slack = conic.value(row, point)
    if F(details["source_point_integrated_slack"]) != slack:
        raise ValueError("Wrong saved exact separation slack")
    cost = sum((observed[r]*weights[r]*two_uniform_height(r, R-r) for r in range(1, R+1)), F(0))
    if F(result["primal"]["objective"]) != -cost or slack != scale*(cost-point[height]):
        raise ValueError("Pricing objective, support and source height disagree")
    if (details.get("status") == "EXACT_HEIGHT_COVER_NO_SEPARATION_AT_POINT"
            and (not checked["exact_optimum_verified"] or slack < 0)):
        raise ValueError("Absence of a separating cover was not proved")
    if details.get("status") == "EXACT_WEIGHTED_HEIGHT_COVER_SEPARATES_SOURCE_POINT" and slack >= 0:
        raise ValueError("A separating cover was claimed without strict exact violation")
    return dict(exact_cover_verified=True, pricing_exact_optimum=checked["exact_optimum_verified"],
        separating_row_verified=slack < 0, source_point_integrated_slack=str(slack),
        no_separation_within_family_proved=checked["exact_optimum_verified"] and slack >= 0,
        parent_SDP_feasibility_claimed=False, accepted_bounds_changed=False)


def price(parent, point, *, seconds=40):
    """Return (violated original-unit row or None, complete exact evidence).

    A nonoptimal exact cover can prove strict separation. Failure to find
    separation is inconclusive unless an exact pricing optimum was checked.
    """
    before = _bindings()
    point = _checked_point(parent, point)
    _, _, _, _, observed = _observations(parent, point)
    parent_sha, point_sha = _digest(parent), _digest(point)
    problem, objective, weights_names, _ = _cover_model(parent_sha, point_sha, observed)
    result = projected_lp_solver.solve_lp(problem, objective, seconds=seconds)
    details = dict(status="HEIGHT_COVER_PRICING_INCONCLUSIVE", parent_sha256=parent_sha,
        source_point_sha256=point_sha, n=N, total_factor_rank=R, pricing_result=result,
        weights=None, original_unit_row=None, source_bindings=before, accepted_bounds_changed=False,
        complete_family="all nonnegative weighted two-uniform covers of all integer rank56 partitions",
        added_master_coordinates=0, scientific_sources_unchanged=True)
    selected = None
    if result.get("primal") is not None:
        weights = {r: F(result["primal"]["values"][name]) for r, name in weights_names.items()}
        proof, row = _coverage(weights), _row(parent, weights)
        slack = conic.value(row, point)
        details.update(weights={str(r): str(v) for r, v in weights.items()},
            original_unit_row=row, partition_cover_proof=proof, source_point_integrated_slack=slack)
        if slack < 0:
            selected = row
            details["status"] = "EXACT_WEIGHTED_HEIGHT_COVER_SEPARATES_SOURCE_POINT"
        elif result["exact_check"]["exact_optimum_verified"]:
            details["status"] = "EXACT_HEIGHT_COVER_NO_SEPARATION_AT_POINT"
        else:
            details["status"] = "EXACT_HEIGHT_COVER_FEASIBLE_NOT_OPTIMAL_NO_SEPARATION_FOUND"
    details["exact_pricing_check"] = verify_pricing(parent, point, details)
    if _bindings() != before or _digest(parent) != parent_sha:
        raise ValueError("A pricing source or parent master changed")
    return selected, details


def extend(parent, point, *, seconds=40):
    """Retain the parent literally; add one certified row only if it is violated."""
    row, details = price(parent, point, seconds=seconds)
    if row is None:
        return parent, details
    program = Program()
    ordinal = len(parent["metadata"].get("cusp_height_priced_covers", []))
    label = f"cusp_weighted_height_cover_{ordinal}"
    program.ge(label, row)
    record = {k: details[k] for k in ("parent_sha256", "source_point_sha256", "weights",
        "partition_cover_proof", "original_unit_row", "source_point_integrated_slack", "source_bindings")}
    metadata = dict(parent["metadata"], cusp_height_priced_covers=[
        *parent["metadata"].get("cusp_height_priced_covers", []), record])
    extended = conic.model(parent["variables"], [*parent["blocks"], *program.blocks], parent["equations"], metadata)
    if (extended["variables"] != parent["variables"] or extended["equations"] != parent["equations"]
            or extended["blocks"][:len(parent["blocks"])] != parent["blocks"]):
        raise ValueError("The priced cover changed an original coordinate or row")
    details.update(added_scalar_rows=1, added_row_label=label,
                   original_rows_and_coordinates_literally_retained=True)
    return extended, details


def local_checks():
    """Solver-free cover regressions; caller owns the scientific watchdog."""
    before = _bindings()
    observed = {r: F(0) for r in range(1, R+1)}
    problem, _, weights_names, distances = _cover_model("fixture", "fixture", observed)
    records = []
    for name, weights in (
            ("rank_weights", {r: F(r, R) for r in range(1, R+1)}),
            ("half_rank_steps", {r: F((r+27)//28, 2) for r in range(1, R+1)})):
        proof = _coverage(weights)
        expected = ([F(q, R) for q in range(R+1)] if name == "rank_weights"
                    else [F(0)]+[F((q+27)//28, 2) for q in range(1, R+1)])
        if [-F(v) for v in proof["values"]] != expected:
            raise ValueError("Coverage DP differs from an independent closed-form fixture")
        point = {weights_names[r]: weights[r] for r in range(1, R+1)}
        point.update({distances[q]: expected[q] for q in range(R+1)})
        conic.check_point(problem, point)
        records.append(dict(name=name, exact_minimum_partition_payment=str(-F(proof["support_value"]))))
    try:
        _coverage({r: F(r, R+1) for r in range(1, R+1)})
    except ValueError:
        pass
    else:
        raise ValueError("An underpaid complete partition family was accepted")
    if _bindings() != before:
        raise ValueError("A source changed during the pricing regressions")
    return dict(status="WEIGHTED_CUSP_HEIGHT_COVER_LOCAL_CHECKS_PASSED", source_bindings=before,
        exact_cover_fixtures=records, underpaid_partition_rejected=True,
        all_positive_rank_transitions=R*(R+1)//2, accepted_bounds_changed=False,
        scope="complete additive-cover Bellman and integer-DP arithmetic; no numerical pricing or global solve")
