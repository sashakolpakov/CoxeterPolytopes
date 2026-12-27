"""Exact-output SoPlex fallback for a scalar projected LP.

Minimize the negative nonconstant source objective, with FREE columns and
g=a*x+c>=0 exported as a*x>=-c. Native minimization row duals are directly
the nonnegative scalar multipliers/free equality potentials in
U-objective=sum(lambda*g)+sum(nu*e). The objective constant is restored
by the existing exact checker. Native statuses are never proofs.

Only solve_lp launches a process, inside the caller's serial watchdog.
Every rational primal/dual vector is checked against ALL original rows by
projected_lp_solver; no active-set recovery or floating coefficient path
is used. Raw inputs/outputs are retained in a fresh results directory.
"""
import fcntl
from fractions import Fraction as F
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

from .projected_lp_solver import (
    RecoveryFailure, _digest, _dual, _plain, _primal, _spec, verify_solution,
)

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "formal/.proof-batches/exclusive.lock"
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
ENTRY = re.compile(r"([xge][0-9]{8})\t(-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?)")


def _sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _json(path, value):
    with Path(path).open("x") as stream:
        json.dump(_plain(value), stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def _lock():
    owner, fd = os.environ.get("COXETER_CHECK_OWNER", ""), os.environ.get("COXETER_SHARED_LOCK_FD", "")
    if (not owner.isdecimal() or int(owner) != os.getppid() or not fd.isdecimal()
            or any(os.environ.get(k) != "1" for k in THREADS)):
        raise RuntimeError("Use the live scientific watchdog, inherited lock and one-thread environment")
    if (ROOT / "repro/RESEARCH_PAUSED").exists():
        raise RuntimeError("Research is paused")
    descriptor = os.dup(int(fd))
    try:
        a, b = os.fstat(descriptor), LOCK.stat()
        if (a.st_dev, a.st_ino) != (b.st_dev, b.st_ino):
            raise RuntimeError("The inherited scientific lock changed")
        fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BaseException:
        os.close(descriptor)
        raise
    return descriptor, int(owner)


def _export(path, n, inequalities, equalities, q):
    size = 0
    with path.open("x") as stream:
        def emit(text):
            nonlocal size
            size += len(text.encode("ascii"))
            if size > 256*1024**2:
                raise RecoveryFailure("Exact SoPlex LP byte guard")
            stream.write(text)
        def term(c, variable):
            return (" - " if c < 0 else " + ")+str(abs(c))+" "+variable+"\n"
        emit("Minimize\n obj:\n")
        for j in range(n):
            emit(term(-q.get(j, F(0)), f"x{j:08d}"))
        emit("Subject To\n")
        for prefix, rows, sense in (("e", equalities, "="), ("g", inequalities, ">=")):
            for k, (a, c) in enumerate(rows):
                emit(f" {prefix}{k:08d}:\n")
                for j, coefficient in sorted(a.items()):
                    emit(term(coefficient, f"x{j:08d}"))
                if not a:
                    emit(" + 0 x00000000\n")
                emit(" "+sense+" "+str(-c)+"\n")
        emit("Bounds\n")
        for j in range(n):
            emit(f" x{j:08d} free\n")
        emit("End\n")


def _lines(path):
    if path.stat().st_size > 64*1024**2:
        raise RecoveryFailure("Exact SoPlex solution byte guard")
    return path.read_text(encoding="ascii").splitlines()


def _section(lines, position, header, footer, allowed, primal=False):
    while position < len(lines) and not lines[position]:
        position += 1
    if position == len(lines) or lines[position] != header:
        raise RecoveryFailure("Missing exact SoPlex "+header)
    position += 1
    values = {}
    while position < len(lines):
        text = lines[position]; position += 1
        if primal:
            end = re.fullmatch(r"All other variables are zero\. Solution has ([0-9]+) nonzero entries\.", text)
            if end:
                if int(end[1]) != len(values):
                    raise RecoveryFailure("Wrong SoPlex primal nonzero count")
                return values, position
        elif text == footer:
            return values, position
        match = ENTRY.fullmatch(text)
        if match is None or match[1] not in allowed or match[1] in values or len(match[2]) > 65536:
            raise RecoveryFailure("Malformed/duplicate/unknown exact SoPlex entry")
        value = F(match[2])
        if not value:
            raise RecoveryFailure("Zero in SoPlex's nonzero section")
        values[match[1]] = value
    raise RecoveryFailure("Truncated exact SoPlex section")


def _primal_output(path, n):
    lines = _lines(path)
    values, end = _section(lines, 0, "Primal solution (name, value):", "",
                           {f"x{j:08d}" for j in range(n)}, primal=True)
    if any(lines[end:]):
        raise RecoveryFailure("Unexpected SoPlex primal/ray trailing data")
    return [values.get(f"x{j:08d}", F(0)) for j in range(n)]


def _dual_output(path, n, scalar_count, equality_count):
    lines = _lines(path)
    allowed = {f"g{j:08d}" for j in range(scalar_count)} | {f"e{j:08d}" for j in range(equality_count)}
    values, end = _section(lines, 0, "Dual solution (name, value):",
                           "All other dual values are zero.", allowed)
    while end < len(lines) and not lines[end]:
        end += 1
    if end < len(lines):
        costs, end = _section(lines, end, "Reduced costs (name, value):",
            "All other reduced costs are zero.", {f"x{j:08d}" for j in range(n)})
        if costs or any(lines[end:]):
            raise RecoveryFailure("Nonzero reduced costs for free columns or extra dual data")
    return ([values.get(f"g{j:08d}", F(0)) for j in range(scalar_count)],
            [values.get(f"e{j:08d}", F(0)) for j in range(equality_count)])


def solve_lp(problem, objective, *, seconds=120, output=None, executable="/opt/homebrew/bin/soplex"):
    """Return the standard exact report, retaining raw rational solver files.

    output, if specified, must be a fresh directory under results. Otherwise
    a unique retained results/projected_soplex_* directory is created. An
    exact one-sided bound is preserved without claiming an optimum.
    """
    if not 0 < seconds <= 840:
        raise ValueError("Leave watchdog time outside the <=840-second native proposal")
    started = time.monotonic()
    names, inequalities, equalities, q, q0 = _spec(problem, objective)
    binary = Path(executable).resolve()
    if not binary.is_file():
        raise ValueError("The installed SoPlex executable is absent")
    descriptor, owner = _lock()
    try:
        if output is None:
            directory = Path(tempfile.mkdtemp(prefix="projected_soplex_", dir=ROOT / "results"))
        else:
            directory = Path(output).resolve()
            if directory == ROOT / "results" or not directory.is_relative_to(ROOT / "results") or directory.exists():
                raise ValueError("Use a fresh retained results output directory")
            directory.mkdir()
        sources = [Path(__file__).resolve(), ROOT / "research/global_formulation/projected_lp_solver.py", binary]
        bindings = {str(p): dict(bytes=p.stat().st_size, sha256=_sha(p)) for p in sources}
        report = dict(schema="projected-scalar-lp-exact-optimization-v1",
            status="NUMERICAL_CANDIDATE_UNVERIFIED", maximize=True,
            model_sha256=_digest(problem), objective_sha256=_digest(objective), objective=_plain(objective),
            primal=None, dual=None, accepted_bounds_changed=False,
            parent_SDP_feasibility_claimed=False, exact_infeasibility_proved=False,
            recovery_failures=[], source_bindings=bindings, native_artifacts_directory=str(directory))
        _json(directory / "problem.exact.json", problem)
        _json(directory / "objective.exact.json", objective)
        point, multipliers = None, None
        if names:
            _export(directory / "model.lp", len(names), inequalities, equalities, q)
            command = [str(binary), "--readmode=1", "--solvemode=2", "--int:syncmode=1",
                "--int:checkmode=2", "--real:feastol=0", "--real:opttol=0",
                "--real:timelimit="+str(seconds), "-c", "-X="+str(directory / "native_primal.sol"),
                "-Y="+str(directory / "native_dual.sol"), str(directory / "model.lp")]
            native = dict(backend="SoPlex", command=command, numerical_threads=1,
                native_status_is_exact_proof=False, rational_input_and_solution_output_requested=True,
                all_columns_explicitly_free=True, binary64_coefficient_transport=False)
            _json(directory / "launch.json", native)
            with (directory / "solver.stdout").open("x") as stream:
                try:
                    result = subprocess.run(command, cwd=directory,
                        env=dict(os.environ, COXETER_SHARED_LOCK_FD=str(descriptor)),
                        pass_fds=(descriptor,), stdout=stream, stderr=subprocess.STDOUT,
                        timeout=seconds+15, check=False)
                    native["returncode"] = result.returncode
                except subprocess.TimeoutExpired:
                    native.update(returncode=None, stop_reason="NATIVE_SOPLEX_TIME_LIMIT")
            report["numerical"] = native
            try:
                point = _primal_output(directory / "native_primal.sol", len(names))
            except (ValueError, FileNotFoundError) as error:
                report["recovery_failures"].append(str(error))
            try:
                multipliers = _dual_output(directory / "native_dual.sol", len(names), len(inequalities), len(equalities))
            except (ValueError, FileNotFoundError) as error:
                report["recovery_failures"].append(str(error))
        else:
            point = []
            multipliers = ([F(0)]*len(inequalities), [F(0)]*len(equalities))
        if point is not None:
            try:
                audit = _primal(inequalities, equalities, q, q0, point)
                report["primal"] = dict(values={n: str(v) for n, v in zip(names, point, strict=True)},
                    **_plain(audit), method="exact_native_rational_output_no_active_set_recovery")
            except RecoveryFailure as error:
                report["recovery_failures"].append(str(error))
        if multipliers is not None:
            try:
                weights, potentials = multipliers
                audit = _dual(inequalities, equalities, q, q0, weights, potentials, len(names))
                report["dual"] = dict(scalar_multipliers=list(map(str, weights)),
                    equality_multipliers=list(map(str, potentials)), **_plain(audit))
            except RecoveryFailure as error:
                report["recovery_failures"].append(str(error))
        if report["model_sha256"] != _digest(problem) or report["objective_sha256"] != _digest(objective):
            raise RuntimeError("The exact source LP changed during native optimization")
        for name, saved in bindings.items():
            path = Path(name)
            if path.stat().st_size != saved["bytes"] or _sha(path) != saved["sha256"]:
                raise RuntimeError("A native solver/checker source or binary changed")
        if os.getppid() != owner:
            raise RuntimeError("The scientific watchdog exited")
        held, current = os.fstat(descriptor), LOCK.stat()
        if (held.st_dev, held.st_ino) != (current.st_dev, current.st_ino):
            raise RuntimeError("The shared scientific lock changed")
        checked = verify_solution(problem, objective, report)
        if checked["exact_optimum_verified"]:
            report.update(status="EXACT_LP_OPTIMUM_VERIFIED", objective_value=checked["lower_bound"])
        elif checked["exact_primal_verified"] or checked["exact_dual_verified"]:
            report["status"] = "EXACT_LP_BOUNDS_VERIFIED"
        report.update(exact_check=checked, elapsed_seconds=time.monotonic()-started,
            source_bindings_unchanged=True, artifact_sha256={p.name: _sha(p) for p in directory.iterdir() if p.is_file()})
        _json(directory / "result.json", report)
        return report
    finally:
        os.close(descriptor)  # Never LOCK_UN the inherited owner description.
