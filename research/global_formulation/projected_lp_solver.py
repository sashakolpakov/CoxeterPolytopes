"""Maximize an affine objective on a scalar conic.model, with exact checks.

Variables are FREE; nonnegativity must be explicit in the supplied scalar
blocks. HiGHS supplies proposals only. Sparse rational recovery handles
dependent equations and degenerate active sets; matching checked primal and
dual bounds, rather than solver status, certify an optimum. The caller owns
the scientific watchdog and the projection/lift to the parent SDP.
"""
from fractions import Fraction as F
import hashlib
import json
import math
import time
import warnings


MAX_COLUMNS = 2500
MAX_TERMS = 2_000_000
MAX_OPERATIONS = 10_000_000
MAX_BITS = 8192
DENOMINATORS = (10**6, 10**9)


class RecoveryFailure(ValueError):
    """Candidate recovery failure, never a proof of LP infeasibility."""


def _plain(value):
    if isinstance(value, F):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    return value


def _digest(value):
    return hashlib.sha256(json.dumps(_plain(value), sort_keys=True,
        separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def _spec(problem, objective):
    if problem.get("schema") != "coxeter-global-affine-sdp-v1":
        raise ValueError("Expected an exact conic.model scalar LP")
    names = list(problem["variables"])
    if any(not isinstance(n, str) or not n for n in names) or len(set(names)) != len(names):
        raise ValueError("Invalid LP variable registry")
    columns = {name: i for i, name in enumerate(names)}
    allowed = set(names) | {""}

    def row(expression):
        if not set(expression) <= allowed or any(isinstance(v, float) for v in expression.values()):
            raise ValueError("LP coefficients must be registered exact rationals")
        return ({columns[n]: F(c) for n, c in expression.items() if n and F(c)},
                F(expression.get("", 0)))

    inequalities = []
    for block in problem["blocks"]:
        if len(block["entries"]) != 1 or len(block["entries"][0]) != 1:
            raise ValueError("The LP input may contain only explicit scalar cones")
        inequalities.append(row(block["entries"][0][0]))
    equalities = [row(r) for r in problem["equations"]]
    q, q0 = row(objective)
    return names, inequalities, equalities, q, q0


def _dot(row, point):
    return sum((c*point[i] for i, c in row.items()), F(0))


def _primal(inequalities, equalities, q, q0, point):
    if any(_dot(a, point)+c for a, c in equalities):
        raise RecoveryFailure("Primal candidate violates an original equality")
    slacks = [_dot(a, point)+c for a, c in inequalities]
    if any(s < 0 for s in slacks):
        raise RecoveryFailure("Primal candidate violates an original scalar cone")
    return dict(objective=q0+_dot(q, point), minimum_scalar_slack=min(slacks, default=F(0)),
                equalities_checked=len(equalities), scalar_blocks_checked=len(inequalities))


def _dual(inequalities, equalities, q, q0, weights, potentials, n):
    if len(weights) != len(inequalities) or len(potentials) != len(equalities):
        raise RecoveryFailure("Incomplete exact dual multiplier vector")
    if any(v < 0 for v in weights):
        raise RecoveryFailure("Negative exact scalar-cone multiplier")
    # U-objective = sum lambda_j*g_j + sum nu_i*e_i.
    coefficients, constant = dict(q), q0
    for multiplier, (a, c) in zip(weights+potentials, inequalities+equalities, strict=True):
        if multiplier:
            constant += multiplier*c
            for i, value in a.items():
                coefficients[i] = coefficients.get(i, F(0))+multiplier*value
                if not coefficients[i]:
                    del coefficients[i]
    if coefficients:
        raise RecoveryFailure("Exact objective-dual stationarity failed")
    return dict(upper_bound=constant, variables_checked=n,
        scalar_multiplier_signs_checked=len(weights),
        objective_identity="U-objective=sum(lambda_j*g_j)+sum(nu_i*e_i)")


def verify_solution(problem, objective, report):
    """Independent solver-free replay against every supplied exact LP row."""
    names, inequalities, equalities, q, q0 = _spec(problem, objective)
    if (report.get("schema") != "projected-scalar-lp-exact-optimization-v1"
            or report.get("maximize") is not True
            or report.get("model_sha256") != _digest(problem)
            or report.get("objective_sha256") != _digest(objective)):
        raise ValueError("The checked LP or objective differs from the saved candidate")
    checked = dict(exact_primal_verified=False, exact_dual_verified=False,
                   exact_optimum_verified=False, parent_SDP_feasibility_claimed=False)
    primal, dual = report.get("primal"), report.get("dual")
    if primal is not None:
        if set(primal["values"]) != set(names):
            raise ValueError("Wrong exact primal coordinate domain")
        audit = _primal(inequalities, equalities, q, q0, [F(primal["values"][n]) for n in names])
        if audit["objective"] != F(primal["objective"]):
            raise ValueError("Wrong saved exact primal objective")
        checked.update(exact_primal_verified=True, lower_bound=str(audit["objective"]))
    if dual is not None:
        audit = _dual(inequalities, equalities, q, q0,
            [F(v) for v in dual["scalar_multipliers"]],
            [F(v) for v in dual["equality_multipliers"]], len(names))
        if audit["upper_bound"] != F(dual["upper_bound"]):
            raise ValueError("Wrong saved exact dual upper bound")
        checked.update(exact_dual_verified=True, upper_bound=str(audit["upper_bound"]))
    if primal is not None and dual is not None:
        if F(primal["objective"]) > F(dual["upper_bound"]):
            raise ValueError("Exact weak duality failed")
        checked["exact_optimum_verified"] = F(primal["objective"]) == F(dual["upper_bound"])
    if report.get("status") == "EXACT_LP_OPTIMUM_VERIFIED" and not checked["exact_optimum_verified"]:
        raise ValueError("An optimum was claimed without matching exact primal and dual bounds")
    if ("objective_value" in report and (not checked["exact_optimum_verified"]
            or F(report["objective_value"]) != F(checked["lower_bound"]))):
        raise ValueError("The saved optimum value differs from the exact checked objectives")
    if (report.get("status") == "EXACT_LP_BOUNDS_VERIFIED"
            and not (checked["exact_primal_verified"] or checked["exact_dual_verified"])):
        raise ValueError("Bounds were claimed without a checked primal or dual point")
    return checked


def _height(row, rhs):
    if any(max(v.numerator.bit_length(), v.denominator.bit_length()) > MAX_BITS
           for v in (*row.values(), rhs)):
        raise RecoveryFailure("Sparse exact-recovery rational-height guard")


def _echelon(rows, n, independent_indices=False):
    if n > MAX_COLUMNS:
        raise RecoveryFailure("Small-master exact-recovery column guard")
    pivots, terms, operations, adopted = {}, 0, 0, []
    for original_index, (coefficients, rhs) in enumerate(rows):
        row, rhs = {i: F(c) for i, c in coefficients.items() if c}, F(rhs)
        while row:
            pivot = min(row)
            if pivot not in pivots:
                scale = row[pivot]
                row, rhs = {i: c/scale for i, c in row.items()}, rhs/scale
                _height(row, rhs)
                terms += len(row)
                if terms > MAX_TERMS:
                    raise RecoveryFailure("Sparse exact-recovery term guard")
                pivots[pivot] = (row, rhs)
                adopted.append(original_index)
                break
            old, bound = pivots[pivot]
            multiplier = row[pivot]
            rhs -= multiplier*bound
            for i, c in old.items():
                value = row.get(i, F(0))-multiplier*c
                if value:
                    row[i] = value
                else:
                    row.pop(i, None)
            operations += len(old)
            if operations > MAX_OPERATIONS:
                raise RecoveryFailure("Sparse exact-recovery operation guard")
            _height(row, rhs)
        else:
            if rhs:
                raise RecoveryFailure("The proposed active equations are exactly inconsistent")
    return (pivots, adopted) if independent_indices else pivots


def _projected_vectors(rows, seed):
    pivots = _echelon(rows, len(seed))
    seen = set()
    for denominator in (None, *DENOMINATORS):
        if denominator is None:
            point = [F(0)]*len(seed)
        else:
            point = [(v if isinstance(v, F) else F(str(float(v)))).limit_denominator(denominator)
                     for v in seed]
        for pivot in sorted(pivots, reverse=True):
            row, rhs = pivots[pivot]
            point[pivot] = rhs-sum((c*point[i] for i, c in row.items() if i != pivot), F(0))
        key = tuple(point)
        if key not in seen:
            seen.add(key)
            yield point


def _numerical(inequalities, equalities, q, n, seconds):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    def floating(value):
        number = float(value)
        if not math.isfinite(number) or (value and number == 0):
            raise RecoveryFailure("A scaled exact nonzero coefficient cannot be transported to binary64")
        return number

    def matrix(rows, sign):
        ii, jj, vv, rhs, scales = [], [], [], [], []
        for k, (a, c) in enumerate(rows):
            scale = max((abs(v) for v in (*a.values(), c)), default=F(1)) or F(1)
            scales.append(scale)
            for j, value in a.items():
                ii.append(k); jj.append(j); vv.append(floating(sign*value/scale))
            rhs.append(floating(-sign*c/scale))
        return coo_matrix((vv, (ii, jj)), shape=(len(rows), n)).tocsr(), np.asarray(rhs), scales

    A, b, scales = matrix(inequalities, -1)
    E, d, eq_scales = matrix(equalities, 1)
    objective_scale = max((abs(v) for v in q.values()), default=F(1)) or F(1)
    c = np.zeros(n)
    for i, value in q.items():
        c[i] = floating(-value/objective_scale)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solved = linprog(c, A_ub=A if inequalities else None, b_ub=b if inequalities else None,
            A_eq=E if equalities else None, b_eq=d if equalities else None,
            bounds=(None, None), method="highs-ds", options=dict(threads=1,
                time_limit=seconds, presolve=True, primal_feasibility_tolerance=1e-9,
                dual_feasibility_tolerance=1e-9))
    native = dict(backend="scipy.optimize.linprog/HiGHS-ds", numerical_threads=1,
        solver_status=int(solved.status), solver_success=bool(solved.success),
        solver_message=str(solved.message), iterations=int(getattr(solved, "nit", 0) or 0),
        warnings=[str(item.message) for item in caught], row_and_objective_scales_exact=True,
        implicit_nonnegative_variable_bounds_used=False, numerical_status_is_exact_proof=False)
    return solved, native, scales, eq_scales, objective_scale


def solve_lp(problem, objective, *, seconds=40):
    """Maximize, returning only exact bounds which independently replay.

    EXACT_LP_OPTIMUM_VERIFIED means exact primal and dual objectives agree.
    EXACT_LP_BOUNDS_VERIFIED contains checked bounds without optimality.
    NUMERICAL_CANDIDATE_UNVERIFIED is inconclusive. Infeasibility/unboundedness
    reported numerically is never promoted to an exact theorem here.
    """
    if not 0 < seconds <= 900:
        raise ValueError("Use a bounded <=900-second numerical proposal")
    started = time.monotonic()
    names, inequalities, equalities, q, q0 = _spec(problem, objective)
    n = len(names)
    report = dict(schema="projected-scalar-lp-exact-optimization-v1",
        status="NUMERICAL_CANDIDATE_UNVERIFIED", model_sha256=_digest(problem),
        objective_sha256=_digest(objective), maximize=True, objective=_plain(objective),
        primal=None, dual=None, parent_SDP_feasibility_claimed=False,
        accepted_bounds_changed=False, exact_infeasibility_proved=False, recovery_failures=[])

    def remember(error):
        text = str(error)
        if text not in report["recovery_failures"] and len(report["recovery_failures"]) < 20:
            report["recovery_failures"].append(text)

    def save_primal(point, method):
        audit = _primal(inequalities, equalities, q, q0, point)
        old = report["primal"]
        if old is None or audit["objective"] > F(old["objective"]):
            report["primal"] = dict(values={v: str(x) for v, x in zip(names, point, strict=True)},
                                   **_plain(audit), method=method)

    def save_dual(weights, potentials):
        audit = _dual(inequalities, equalities, q, q0, weights, potentials, n)
        old = report["dual"]
        if old is None or audit["upper_bound"] < F(old["upper_bound"]):
            report["dual"] = dict(scalar_multipliers=list(map(str, weights)),
                                  equality_multipliers=list(map(str, potentials)), **_plain(audit))

    def finish():
        checked = verify_solution(problem, objective, report)
        if checked["exact_optimum_verified"]:
            report.update(status="EXACT_LP_OPTIMUM_VERIFIED", objective_value=checked["lower_bound"])
        elif checked["exact_primal_verified"] or checked["exact_dual_verified"]:
            report["status"] = "EXACT_LP_BOUNDS_VERIFIED"
        report.update(exact_check=checked, elapsed_seconds=time.monotonic()-started)
        return report

    if not n:
        try:
            save_primal([], "no_variable_exact_check")
            save_dual([F(0)]*len(inequalities), [F(0)]*len(equalities))
        except RecoveryFailure as error:
            remember(error)
        return finish()
    try:
        solved, native, scales, eq_scales, objective_scale = _numerical(inequalities, equalities, q, n, seconds)
    except RecoveryFailure as error:
        remember(error)
        return finish()
    report["numerical"] = native
    if solved.x is None or any(not math.isfinite(float(v)) for v in solved.x):
        return finish()
    seed = [float(v) for v in solved.x]
    report["numerical"]["candidate_values"] = {name: repr(value) for name, value in zip(names, seed, strict=True)}
    for denominator in DENOMINATORS:
        try:
            save_primal([F(str(v)).limit_denominator(denominator) for v in seed],
                        "direct_rational_proposal_"+str(denominator))
        except RecoveryFailure as error:
            remember(error)
    normalized_slack = [float(c/s)+sum(float(v/s)*seed[i] for i, v in a.items())
                        for (a, c), s in zip(inequalities, scales, strict=True)]
    eq_rows = [(a, -c) for a, c in equalities]
    independent_eq = list(range(len(equalities)))
    try:
        _, independent_eq = _echelon(eq_rows, n, independent_indices=True)
        for point in _projected_vectors(eq_rows, seed):
            try:
                save_primal(point, "exact_equality_projection")
            except RecoveryFailure as error:
                remember(error)
    except RecoveryFailure as error:
        remember(error)
    raw_ineq = getattr(getattr(solved, "ineqlin", None), "marginals", None)
    raw_eq = getattr(getattr(solved, "eqlin", None), "marginals", None)
    if raw_ineq is None or raw_eq is None or any(not math.isfinite(float(v)) for v in (*raw_ineq, *raw_eq)):
        return finish()
    seen_duals = set()
    # Selecting support restricts a certificate proposal only; all LP rows
    # remain present in both independent exact checks, including tiny ones.
    for threshold in (1e-8, 1e-10, 1e-12, 0):
        support = [j for j, v in enumerate(raw_ineq) if float(v) < -threshold]
        count, coefficients = len(support), [{} for _ in range(n)]
        for col, j in enumerate(support):
            for i, value in inequalities[j][0].items():
                coefficients[i][col] = value
        for col, j in enumerate(independent_eq, count):
            a = equalities[j][0]
            for i, value in a.items():
                coefficients[i][col] = value
        rows = [(a, -q.get(i, F(0))) for i, a in enumerate(coefficients)]
        dual_seed = [-F(str(float(raw_ineq[j])))*objective_scale/scales[j] for j in support]
        dual_seed += [F(str(float(raw_eq[j])))*objective_scale/eq_scales[j] for j in independent_eq]
        try:
            for dual in _projected_vectors(rows, dual_seed):
                if tuple(dual) in seen_duals:
                    continue
                seen_duals.add(tuple(dual))
                weights = [F(0)]*len(inequalities)
                for j, value in zip(support, dual[:count], strict=True):
                    weights[j] = value
                potentials = [F(0)]*len(equalities)
                for j, value in zip(independent_eq, dual[count:], strict=True):
                    potentials[j] = value
                try:
                    save_dual(weights, potentials)
                except RecoveryFailure as error:
                    remember(error)
                    continue
                mandatory = [j for j, v in enumerate(weights) if v]
                for tolerance in (1e-9, 1e-7, 1e-11):
                    active = sorted(set(mandatory) | {j for j, s in enumerate(normalized_slack) if abs(s) <= tolerance})
                    active_rows = eq_rows+[(inequalities[j][0], -inequalities[j][1]) for j in active]
                    try:
                        for point in _projected_vectors(active_rows, seed):
                            try:
                                save_primal(point, "exact_complementary_active_set")
                            except RecoveryFailure as error:
                                remember(error)
                                continue
                            if (report["primal"] is not None and report["dual"] is not None
                                    and F(report["primal"]["objective"]) == F(report["dual"]["upper_bound"])):
                                return finish()
                    except RecoveryFailure as error:
                        remember(error)
        except RecoveryFailure as error:
            remember(error)
    return finish()
