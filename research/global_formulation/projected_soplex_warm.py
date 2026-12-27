"""Start the exact projected SoPlex solve from a one-thread HiGHS basis.

Only the basis proposal is floating point. All columns keep the original
order and are free. The HiGHS rows have positive scale and the same sense,
names and order as the exact LP export (equalities then lower-bounded rows).
SoPlex's MPS basis reader defaults free nonbasic columns to zero and all
rows to basic, and reads XL as a basic column paired with a nonbasic row
at its lower bound (fixed for equalities). The pairing order is immaterial.
The literal rational LP, SoPlex's X/Y reader and the original-row rational
certificate checker are supplied by the unchanged projected_soplex adapter.
"""
from array import array
from fractions import Fraction as F
import json
import math
import os
from pathlib import Path
import shlex
import tempfile
import time

from . import conic, projected_lp_solver as exact, projected_soplex as native, solver_gate


def _as_float(value):
    number = float(value)
    if not math.isfinite(number) or (value and not number):
        raise exact.RecoveryFailure("A basis-proposal coefficient is outside binary64")
    return number


def _write_basis(path, columns, rows, equals, lowers, highspy):
    status = highspy.HighsBasisStatus
    basics = [i for i,s in enumerate(columns) if s==status.kBasic]
    if any(s not in (status.kBasic,status.kZero,status.kNonbasic) for s in columns):
        raise exact.RecoveryFailure("A free column has an unexpected HiGHS basis status")
    if len(rows)!=equals+lowers:
        raise exact.RecoveryFailure("HiGHS returned a basis in different row coordinates")
    nonbasic = []
    for i,s in enumerate(rows):
        if s!=status.kBasic:
            allowed = (status.kLower,status.kUpper,status.kNonbasic) if i<equals else (status.kLower,status.kNonbasic)
            if s not in allowed:
                raise exact.RecoveryFailure("A nonbasic equality or lower row has an unexpected status")
            nonbasic.append(f"e{i:08d}" if i<equals else f"g{i-equals:08d}")
    if len(basics)!=len(nonbasic):
        raise exact.RecoveryFailure("The proposed structural/basic row count is inconsistent")
    with path.open("x",encoding="ascii") as stream:
        stream.write("NAME          PROJECTED\n")
        for j,name in zip(basics,nonbasic,strict=True):
            stream.write(f" XL x{j:08d}       {name}\n")
        stream.write("ENDATA\n")
    return len(basics)


def _propose(problem,objective,directory,algorithm,seconds):
    import highspy
    import highspy._core
    import numpy as np

    names,inequalities,equalities,q,_ = exact._spec(problem,objective)
    n,m = len(names),len(inequalities)+len(equalities)
    if not n or not m:
        raise ValueError("A basis proposal requires rows and columns")
    values,indices,starts = array("d"),array("i"),array("i",[0])
    lo,hi = array("d"),array("d")
    for rows,is_eq in ((equalities,True),(inequalities,False)):
        for coeff,c in rows:
            scale = max((abs(a) for a in coeff.values()),default=F(0))
            scale = max(scale,abs(c)) or F(1)
            for j,a in sorted(coeff.items()):
                indices.append(j)
                values.append(_as_float(a/scale))
            starts.append(len(values))
            rhs = _as_float(-c/scale)
            lo.append(rhs)
            hi.append(rhs if is_eq else highspy.kHighsInf)
    lp = highspy.HighsLp()
    lp.num_col_,lp.num_row_ = n,m
    lp.sense_ = highspy.ObjSense.kMinimize
    lp.col_lower_ = np.full(n,-highspy.kHighsInf)
    lp.col_upper_ = np.full(n,highspy.kHighsInf)
    objective_scale = max(map(abs,q.values()),default=F(1)) or F(1)
    lp.col_cost_ = np.array([_as_float(-q.get(j,F(0))/objective_scale) for j in range(n)])
    lp.row_lower_,lp.row_upper_ = np.asarray(lo),np.asarray(hi)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_,lp.a_matrix_.num_row_ = n,m
    lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_ = np.asarray(starts),np.asarray(indices),np.asarray(values)
    highs = highspy.Highs()
    options = dict(solver=algorithm,threads=1,parallel="off",presolve="on",
                   time_limit=seconds,log_to_console=False,log_file=str(directory/"highs.log"))
    if algorithm=="ipm":
        options["run_crossover"] = "on"
    else:
        options["simplex_strategy"] = 1
    for k,v in options.items():
        if highs.setOptionValue(k,v)!=highspy.HighsStatus.kOk:
            raise ValueError("HiGHS rejected option "+k)
    if highs.passModel(lp)==highspy.HighsStatus.kError:
        raise exact.RecoveryFailure("HiGHS rejected the basis-proposal LP")
    started = time.monotonic()
    status = highs.run()
    basis = highs.getBasis()
    info = highs.getInfo()
    stats = dict(backend="highspy",version=highs.version(),options=options,run_status=str(status),
        model_status=str(highs.getModelStatus()),valid_basis=basis.valid,
        original_columns=n,original_rows=m,original_nonzeros=len(values),highs_nonzeros=highs.getNumNz(),
        elapsed_seconds=time.monotonic()-started,simplex_iterations=info.simplex_iteration_count,
        ipm_iterations=info.ipm_iteration_count,crossover_iterations=info.crossover_iteration_count,
        floating_status_used_as_proof=False,highspy_binary_sha256=native._sha(highspy._core.__file__))
    native._json(directory/"proposal.json",stats)
    if (status==highspy.HighsStatus.kError or not basis.valid or len(basis.col_status)!=n):
        raise exact.RecoveryFailure("HiGHS supplied no valid original-coordinate basis")
    path = directory/"start.bas"
    count = _write_basis(path,basis.col_status,basis.row_status,len(equalities),len(inequalities),highspy)
    return dict(model_sha256=exact._digest(problem),objective_sha256=exact._digest(objective),
                basis_sha256=native._sha(path),basic_structural_columns=count,
                row_order="e00000000... then g00000000...",column_order="x00000000...",
                equality_rows=len(equalities),lower_rows=len(inequalities),unbounded_columns=n)


def _shim(directory,binary,basis):
    shim = directory/"soplex-with-basis"
    flags = [str(binary),"--readbas="+str(basis),"--writebas="+str(directory/"final.bas")]
    shim.write_text("#!/bin/sh\nexec "+shlex.join(flags)+' "$@"\n',encoding="utf-8")
    shim.chmod(0o700)
    return shim,flags


def _basis_read(directory,basis):
    expected = "Reading basis file <"+str(basis)+">"
    with (directory/"solver.stdout").open() as source:
        seen = False
        for line in source:
            if expected in line:
                seen = True
            if "Error while reading file" in line or "Syntax error" in line:
                raise exact.RecoveryFailure("SoPlex rejected its input or MPS basis")
    if not seen:
        raise exact.RecoveryFailure("No native reading receipt for the requested MPS basis")


def _fixture(directory,binary):
    """Exercise the native parser, free nonbasic default, row senses and exact checker."""
    import highspy
    status = highspy.HighsBasisStatus
    directory.mkdir()
    basis = directory/"start.bas"
    columns = [status.kBasic,status.kBasic,status.kZero]
    rows = [status.kUpper,status.kLower,status.kBasic]
    _write_basis(basis,columns,rows,1,2,highspy)
    shim,_ = _shim(directory,binary,basis)
    problem = conic.model(["x","y","z"],[
        dict(name="top",entries=[[conic.form(x=1,z=1,y=-1)]]),
        dict(name="lower",entries=[[conic.form(1,y=1)]])],
        [conic.form(-F(1,3),x=1,z=1)])
    objective = conic.form(y=1)
    result = native.solve_lp(problem,objective,seconds=5,output=directory/"rational",executable=shim)
    _basis_read(directory/"rational",basis)
    checked = exact.verify_solution(problem,objective,result)
    if not checked["exact_optimum_verified"] or F(checked["lower_bound"])!=F(1,3):
        raise exact.RecoveryFailure("The free-column/equality/inequality basis fixture failed")
    return dict(exact_optimum="1/3",basis_sha256=native._sha(basis),native_parser_checked=True,
                original_primal_and_dual_checked=True)


def solve_lp(problem,objective,*,output=None,basis_seconds=120,seconds=540,algorithm="ipm",
             basis_directory=None,executable="/opt/homebrew/bin/soplex"):
    """Keep both native stages under the existing watchdog and verify the exact result."""
    if (algorithm not in ("ipm","simplex") or not 0<basis_seconds or not 0<seconds<=840
            or basis_seconds+seconds>840):
        raise ValueError("Use IPM+crossover or simplex within the existing batch time limit")
    binary = Path(executable).resolve(strict=True)
    descriptor,owner = native._lock()
    try:
        if output is None:
            directory = Path(tempfile.mkdtemp(prefix="projected_soplex_warm_",dir=native.ROOT/"results"))
        else:
            directory = Path(output).resolve()
            if directory.parent!=native.ROOT/"results" or directory.exists():
                raise ValueError("Use a fresh child directory of results for the warm-start artifacts")
            directory.mkdir()
        model_hash,objective_hash = exact._digest(problem),exact._digest(objective)
        sources = [Path(__file__).resolve(),Path(native.__file__).resolve(),Path(exact.__file__).resolve(),binary]
        bindings = {str(f):native._sha(f) for f in sources}
        fixture = _fixture(directory/"fixture",binary)
        basis_path = directory/"start.bas"
        if basis_directory is None:
            receipt = _propose(problem,objective,directory,algorithm,basis_seconds)
        else:
            old = Path(basis_directory).resolve()
            receipt = json.loads((old/"basis.json").read_text())
            prior = old/"start.bas"
            if (receipt["model_sha256"]!=model_hash or receipt["objective_sha256"]!=objective_hash
                    or native._sha(prior)!=receipt["basis_sha256"]):
                raise ValueError("Previous basis is bound to a different model, objective, or bytes")
            with basis_path.open("xb") as output_stream:
                output_stream.write(prior.read_bytes())
        native._json(directory/"basis.json",receipt)
        bindings[str(basis_path)] = receipt["basis_sha256"]
        # Use the existing exact adapter unchanged. exec replaces the shim
        # with the hashed native binary and preserves its monitored PID.
        shim,flags = _shim(directory,binary,basis_path)
        bindings[str(shim)] = native._sha(shim)
        native._json(directory/"warm_launch.json",dict(native_prefix=flags,source_bindings=bindings,
                     model_sha256=model_hash,objective_sha256=objective_hash,
                     floating_point_used_only_for_basis=True))
        result = native.solve_lp(problem,objective,seconds=seconds,output=directory/"rational",executable=shim)
        _basis_read(directory/"rational",basis_path)
        if os.getppid()!=owner or any(native._sha(f)!=sha for f,sha in bindings.items()):
            raise RuntimeError("The bound warm-start input, executable or watchdog owner changed")
        result["warm_start"] = dict(directory=str(directory),basis_sha256=receipt["basis_sha256"],
            source_bindings=bindings,native_prefix=flags,independent_rational_replay=True,fixture=fixture)
        result["exact_check"] = exact.verify_solution(problem,objective,result)
        native._json(directory/"result.json",result)
        return result
    finally:
        os.close(descriptor)


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family_directory",type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--algorithm",choices=("ipm","simplex"),default="ipm")
    parser.add_argument("--basis-seconds",type=int,default=120)
    parser.add_argument("--seconds",type=int,default=540)
    parser.add_argument("--basis-directory",type=Path)
    args = parser.parse_args()
    root = args.family_directory.resolve()
    model_path,objective_path = root/"model.json",root/"objectives.json"
    digest = solver_gate.file_digest(model_path)
    solver_gate.check_registered_input(digest,root/"registration/result.json")
    objective_bytes = objective_path.read_bytes()
    raw_objective = json.loads(objective_bytes)["excess"]
    base = native.ROOT/"results/global_projected_master_20261202/rank_range/objectives.json"
    if raw_objective!=json.loads(base.read_text())["excess"]:
        raise ValueError("The objective differs from the original projected objective")
    model = conic.read_model(model_path)
    if solver_gate.file_digest(model_path)!=digest:
        raise ValueError("The registered model changed while reading")
    objective = {k:F(v) for k,v in raw_objective.items()}
    result = solve_lp(model,objective,output=args.output,algorithm=args.algorithm,
                      seconds=args.seconds,basis_seconds=args.basis_seconds,basis_directory=args.basis_directory)
    if objective_bytes!=objective_path.read_bytes() or solver_gate.file_digest(model_path)!=digest:
        raise ValueError("The frozen LP files changed during the solve")
    print(json.dumps(dict(status=result["status"],exact_check=result["exact_check"],
                          output=str(args.output/"result.json"))))
