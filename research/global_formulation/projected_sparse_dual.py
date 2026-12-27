"""Sparse-support LP proposals with unchanged full exact certificate checks.

HiGHS sees every original row and free variable. Numerical multiplier and
coordinate supports select candidate certificates only. Exact dual recovery
uses supported multipliers; the existing sparse primal recovery then checks
every original row. Failure requests the unchanged slow solver fallback.
The coordinating monitored process owns execution.
"""
from fractions import Fraction as F
from hashlib import sha256
import math
from pathlib import Path
import time

from . import projected_lp_solver as lp

RecoveryFailure = lp.RecoveryFailure
ROOT = Path(__file__).resolve().parents[2]
SOURCES = (
    "research/global_formulation/projected_sparse_dual.py",
    "research/global_formulation/projected_lp_solver.py",
    "research/global_formulation/conic.py",
    "scripts/recover_projected_lp_support_20261202.py",
)


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def solve(model, objective, seconds=120):
    """Return an exactly verified optimum, or raise RecoveryFailure.

    Supported-multiplier reconstruction is an acceleration, not a change
    to the mathematical LP. The caller may use its standard slow fallback
    after RecoveryFailure; no infeasibility or unboundedness is certified.
    """
    if not 0 < seconds <= 900:
        raise ValueError("Use a bounded numerical proposal of at most900 seconds")
    from scripts.recover_projected_lp_support_20261202 import recover

    started, before = time.monotonic(), _bindings()
    names, inequalities, equalities, q, q0 = lp._spec(model, objective)
    model_hash, objective_hash = lp._digest(model), lp._digest(objective)
    if not names:
        raise RecoveryFailure("The no-variable LP belongs to the standard exact path")
    solved, native, scales, eq_scales, objective_scale = lp._numerical(
        inequalities, equalities, q, len(names), seconds)
    if solved.x is None or len(solved.x) != len(names) or any(not math.isfinite(float(v)) for v in solved.x):
        raise RecoveryFailure("HiGHS supplied no finite complete primal proposal")
    raw_i = getattr(getattr(solved, "ineqlin", None), "marginals", None)
    raw_e = getattr(getattr(solved, "eqlin", None), "marginals", None)
    if (raw_i is None or raw_e is None or len(raw_i) != len(inequalities)
            or len(raw_e) != len(equalities)
            or any(not math.isfinite(float(v)) for v in (*raw_i, *raw_e))):
        raise RecoveryFailure("HiGHS supplied no finite complete multiplier proposal")
    native["candidate_values"] = {name: repr(float(value))
                                   for name, value in zip(names, solved.x, strict=True)}
    base = dict(schema="projected-scalar-lp-exact-optimization-v1",
        status="NUMERICAL_CANDIDATE_UNVERIFIED", model_sha256=model_hash,
        objective_sha256=objective_hash, maximize=True, objective=lp._plain(objective),
        numerical=native, primal=None, dual=None, parent_SDP_feasibility_claimed=False,
        accepted_bounds_changed=False, exact_infeasibility_proved=False, recovery_failures=[])
    seen, failures = set(), []
    for threshold in (1e-10, 1e-12, 0):
        inequality_support = tuple(j for j, value in enumerate(raw_i) if float(value) < -threshold)
        equality_support = tuple(j for j, value in enumerate(raw_e) if abs(float(value)) > threshold)
        key = inequality_support, equality_support
        if key in seen:
            continue
        seen.add(key)
        count, columns = len(inequality_support), [{} for _ in names]
        for j, original in enumerate(inequality_support):
            for coordinate, coefficient in inequalities[original][0].items():
                columns[coordinate][j] = coefficient
        for j, original in enumerate(equality_support, count):
            for coordinate, coefficient in equalities[original][0].items():
                columns[coordinate][j] = coefficient
        equations = [(row, -q.get(i, F(0))) for i, row in enumerate(columns)]
        seed = [-F(str(float(raw_i[j])))*objective_scale/scales[j] for j in inequality_support]
        seed += [F(str(float(raw_e[j])))*objective_scale/eq_scales[j] for j in equality_support]
        try:
            for proposal in lp._projected_vectors(equations, seed):
                weights, potentials = [F(0)]*len(inequalities), [F(0)]*len(equalities)
                for j, value in zip(inequality_support, proposal[:count], strict=True):
                    weights[j] = value
                for j, value in zip(equality_support, proposal[count:], strict=True):
                    potentials[j] = value
                try:
                    audit = lp._dual(inequalities, equalities, q, q0, weights, potentials, len(names))
                    report = dict(base, status="EXACT_LP_BOUNDS_VERIFIED", dual=dict(
                        scalar_multipliers=list(map(str, weights)),
                        equality_multipliers=list(map(str, potentials)), **lp._plain(audit)))
                    # recover() uses numerical NONZERO primal coordinates as
                    # a proposal and independently audits all original rows.
                    result = recover(model, objective, report)
                    checked = lp.verify_solution(model, objective, result)
                    if not (checked["exact_primal_verified"] and checked["exact_dual_verified"]
                            and checked["exact_optimum_verified"]):
                        raise RecoveryFailure("The sparse candidates do not prove an exact optimum")
                    if (_bindings() != before or lp._digest(model) != model_hash
                            or lp._digest(objective) != objective_hash):
                        raise ValueError("A sparse LP source, model or objective changed during recovery")
                    result.update(exact_check=checked, elapsed_seconds=time.monotonic()-started,
                        sparse_fast_path=dict(inequality_multiplier_support=count,
                            equality_multiplier_support=len(equality_support),
                            numerical_support_threshold=repr(threshold), source_bindings=before,
                            every_original_row_checked=True, mathematical_LP_unchanged=True))
                    return result
                except RecoveryFailure as error:
                    failures.append(str(error))
        except RecoveryFailure as error:
            failures.append(str(error))
    if (_bindings() != before or lp._digest(model) != model_hash
            or lp._digest(objective) != objective_hash):
        raise ValueError("A sparse LP source, model or objective changed")
    reason = failures[-1] if failures else "No supported exact certificate was recovered"
    raise RecoveryFailure("Sparse dual/primal fast path needs the standard fallback: "+reason)
