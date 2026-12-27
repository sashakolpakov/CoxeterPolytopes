"""Exact scalar LP adapter with original nonnegativity rows expressed as column bounds.

Keep original column, equality and surviving inequality names and order.
An original scalar row u*x_j >= 0 is replaced only if its constant is zero,
it has exactly one nonzero coefficient and u>0 over Q. Duplicates all map
to the same native lower bound. In the native minimization of -q*x a
nonnegative reduced cost z_j becomes multiplier z_j/u on the first such
original row and zero on its duplicates. An unbounded column must have zero
reduced cost. Compare native costs with exact stationarity and replay all
original rows, including the removed ones. An incomplete numerical result
never implies an exact optimum or infeasibility.

For an old free-column basis, every removed nonbasic singleton row forces
its column basic (its own row slack is nonbasic). Expand the basis determinant
along that singleton: dropping the row and that column from the compact
basic set preserves nonsingularity. Removed basic row slacks simply drop.
The old MPS XL pairings only encode the two sets of statuses and need not
match these forced pivots. New rows start basic; new columns are nonbasic.
A compact HiGHS simplex basis is available when no inherited basis is used.
"""
from array import array
from fractions import Fraction as F
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

from . import conic, projected_lp_solver as exact, projected_soplex as native
from . import projected_soplex_append as previous, projected_soplex_warm as warm, solver_gate


def _indices(rows):
    kept, removed, first = [], {}, {}
    for i,(coeff,c) in enumerate(rows):
        if not c and len(coeff)==1:
            col,u = next(iter(coeff.items()))
            if u>0:
                removed[i] = col,u
                first.setdefault(col,(i,u))
                continue
        kept.append(i)
    return kept,removed,first


def _export(path,n,rows,eq,q,kept,first):
    with path.open("x",encoding="ascii") as stream:
        def term(v,j):
            stream.write((" - " if v<0 else " + ")+str(abs(v))+f" x{j:08d}\n")
        stream.write("Minimize\n obj:\n")
        for j in range(n):
            term(-q.get(j,F(0)),j)
        stream.write("Subject To\n")
        for prefix,indices,source,sense in (("e",range(len(eq)),eq,"="),("g",kept,rows,">=")):
            for i in indices:
                coeff,c = source[i]
                stream.write(f" {prefix}{i:08d}:\n")
                for j,v in sorted(coeff.items()):
                    term(v,j)
                if not coeff:
                    term(F(0),0)
                stream.write(f" {sense} {-c}\n")
        stream.write("Bounds\n")
        for j in range(n):
            stream.write(f" 0 <= x{j:08d}\n" if j in first else f" x{j:08d} free\n")
        stream.write("End\n")
        if stream.tell()>256*1024**2:
            raise exact.RecoveryFailure("Exact bounded-column LP byte guard")


def _basis(path,basic,nonbasic):
    if len(set(basic))!=len(basic) or len(set(nonbasic))!=len(nonbasic) or len(basic)!=len(nonbasic):
        raise exact.RecoveryFailure("The compact basic-column/nonbasic-row cardinalities differ")
    with path.open("x",encoding="ascii") as out:
        out.write("NAME          BOUNDED\n")
        for col,(pre,i) in zip(sorted(basic),sorted(nonbasic),strict=True):
            out.write(f" XL x{col:08d}       {pre}{i:08d}\n")
        out.write("ENDATA\n")


def _project_basis(path,target,removed):
    basic,nonbasic = set(),set()
    with path.open(encoding="ascii") as stream:
        if stream.readline().split()[:1]!=["NAME"]:
            raise previous.BasisUnavailable("Missing source free-column basis header")
        for line in stream:
            if line.strip()=="ENDATA":
                if any(rest.strip() for rest in stream):
                    raise previous.BasisUnavailable("Trailing free-column basis data")
                break
            m = re.fullmatch(r"(XL|XU)\s+x([0-9]{8})\s+([eg])([0-9]{8})",line.strip())
            if not m:
                raise previous.BasisUnavailable("Unsupported source basis record")
            status,col,pre,row = m.groups()
            j,i = int(col),int(row)
            if j in basic or (pre,i) in nonbasic or (pre=="g" and status!="XL"):
                raise previous.BasisUnavailable("Repeated or unexpected source basis status")
            basic.add(j)
            nonbasic.add((pre,i))
        else:
            raise previous.BasisUnavailable("Missing source basis terminator")
    force = {i:removed[i][0] for pre,i in nonbasic if pre=="g" and i in removed}
    if len(set(force.values()))!=len(force) or not set(force.values())<=basic:
        raise previous.BasisUnavailable("Removed binding singleton lacks its unique forced basic column")
    rest = nonbasic-{("g",i) for i in force}
    _basis(target,basic-set(force.values()),rest)
    return dict(old_structural_basics=len(basic),removed_binding_singletons=len(force),
                compact_structural_basics=len(rest))


def _highs(path,directory,n,rows,eq,q,kept,first,seconds,presolve):
    import highspy
    import highspy._core
    import numpy as np

    vals,cols,ptr = array("d"),array("i"),array("i",[0])
    lows,ups = array("d"),array("d")
    for source,indices,fixed in ((eq,range(len(eq)),True),(rows,kept,False)):
        for i in indices:
            coeff,c = source[i]
            scale = max(max(map(abs,coeff.values()),default=F(0)),abs(c)) or F(1)
            for j,v in sorted(coeff.items()):
                cols.append(j)
                vals.append(warm._as_float(v/scale))
            ptr.append(len(vals))
            rhs = warm._as_float(-c/scale)
            lows.append(rhs)
            ups.append(rhs if fixed else highspy.kHighsInf)
    lp = highspy.HighsLp()
    lp.num_col_,lp.num_row_ = n,len(lows)
    lp.sense_=highspy.ObjSense.kMinimize
    lp.col_lower_ = np.array([0. if j in first else -highspy.kHighsInf for j in range(n)])
    lp.col_upper_ = np.full(n,highspy.kHighsInf)
    scale = max(map(abs,q.values()),default=F(1)) or F(1)
    lp.col_cost_ = np.array([warm._as_float(-q.get(j,F(0))/scale) for j in range(n)])
    lp.row_lower_,lp.row_upper_ = np.asarray(lows),np.asarray(ups)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_,lp.a_matrix_.num_row_ = n,len(lows)
    lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_ = np.asarray(ptr),np.asarray(cols),np.asarray(vals)
    solver = highspy.Highs()
    options = dict(solver="simplex",simplex_strategy=1,threads=1,parallel="off",presolve=presolve,
                   time_limit=seconds,log_to_console=False,log_file=str(directory/"highs.log"))
    for name,v in options.items():
        if solver.setOptionValue(name,v)!=highspy.HighsStatus.kOk:
            raise ValueError("Rejected HiGHS option "+name)
    if solver.passModel(lp)==highspy.HighsStatus.kError:
        raise exact.RecoveryFailure("HiGHS rejected compact basis proposal model")
    status = solver.run()
    basis = solver.getBasis()
    stats = dict(status=str(status),model_status=str(solver.getModelStatus()),valid_basis=basis.valid,
                 simplex_iterations=solver.getInfo().simplex_iteration_count,rows=len(lows),columns=n,
                 submitted_nonzeros=len(vals),retained_nonzeros=solver.getNumNz(),options=options,
                 highspy_binary_sha256=native._sha(highspy._core.__file__),floating_status_used_as_proof=False)
    native._json(directory/"proposal.json",stats)
    if status==highspy.HighsStatus.kError or not basis.valid or len(basis.col_status)!=n or len(basis.row_status)!=len(lows):
        raise exact.RecoveryFailure("HiGHS supplied no valid compact-coordinate basis")
    bs = highspy.HighsBasisStatus
    basic,nonbasic = [],[]
    for j,s in enumerate(basis.col_status):
        if s==bs.kBasic:
            basic.append(j)
        elif s not in ((bs.kLower,bs.kNonbasic) if j in first else (bs.kZero,bs.kNonbasic)):
            raise exact.RecoveryFailure("Unexpected compact column status")
    for j,s in enumerate(basis.row_status):
        if s!=bs.kBasic:
            equality = j<len(eq)
            if s not in ((bs.kLower,bs.kUpper,bs.kNonbasic) if equality else (bs.kLower,bs.kNonbasic)):
                raise exact.RecoveryFailure("Unexpected compact nonbasic row status")
            nonbasic.append(("e",j) if equality else ("g",kept[j-len(eq)]))
    _basis(path,basic,nonbasic)
    return stats


def _lift_dual(path,n,rows,eq,q,kept,first):
    lines = native._lines(path)
    allowed = {f"g{i:08d}" for i in kept}|{f"e{i:08d}" for i in range(len(eq))}
    values,end = native._section(lines,0,"Dual solution (name, value):","All other dual values are zero.",allowed)
    while end<len(lines) and not lines[end]:
        end += 1
    if end>=len(lines):
        raise exact.RecoveryFailure("Missing exact reduced-cost section for native lower bounds")
    costs,end = native._section(lines,end,"Reduced costs (name, value):","All other reduced costs are zero.",
                                {f"x{j:08d}" for j in range(n)})
    if any(lines[end:]):
        raise exact.RecoveryFailure("Unknown trailing native dual records")
    weights = [F(0)]*len(rows)
    potentials = [F(0)]*len(eq)
    for name,v in values.items():
        i = int(name[1:])
        if name[0]=="g":
            weights[i] = v
        else:
            potentials[i] = v
    for name,v in costs.items():
        j = int(name[1:])
        if j not in first or v<0:
            raise exact.RecoveryFailure("Native cost has wrong sign or belongs to a free column")
        i,u = first[j]
        weights[i] = v/u
    # Every omitted native cost is zero. The original stationarity identity
    # also verifies this value, even after arbitrarily small rational terms.
    exact._dual(rows,eq,q,F(0),weights,potentials,n)
    return weights,potentials,len(costs)


def _run_native(work,binary,seconds,descriptor,basis):
    command = [str(binary),"--readmode=1","--solvemode=2","--int:syncmode=1","--int:checkmode=2",
        "--int:ratfac_minstalls=0","--int:timer=2","--real:feastol=0","--real:opttol=0",
        "--real:timelimit="+str(seconds),"--writebas="+str(work/"final.bas")]
    if basis is not None:
        command.append("--readbas="+str(basis))
    command += ["-c","-X="+str(work/"native_primal.sol"),"-Y="+str(work/"native_dual.sol"),str(work/"model.lp")]
    native._json(work/"launch.json",dict(backend="SoPlex",command=command,numerical_threads=1,
                 exact_columns=True,native_status_used_as_proof=False))
    with (work/"solver.stdout").open("x") as stream:
        try:
            status = subprocess.run(command,cwd=work,env=dict(os.environ,COXETER_SHARED_LOCK_FD=str(descriptor)),
                                    pass_fds=(descriptor,),stdout=stream,stderr=subprocess.STDOUT,
                                    timeout=seconds+15,check=False).returncode
        except subprocess.TimeoutExpired:
            status = None
    if basis is not None:
        warm._basis_read(work,basis)
    return status


def _fixture(work,binary,descriptor):
    work.mkdir()
    # One nonbasic lower row is paired with a different basic column on
    # purpose: project statuses as sets, not individual MPS pairings.
    rows = [({0:F(1,3)},F(0)),({0:F(7)},F(0)),({2:F(2)},F(0)),({2:F(1)},F(1))]
    eq = [({1:F(1)},F(-1,5))]
    q = {0:F(-2),1:F(1),2:F(-3)}
    kept,removed,first = _indices(rows)
    if kept!=[3] or removed!={0:(0,F(1,3)),1:(0,F(7)),2:(2,F(2))}:
        raise exact.RecoveryFailure("Incorrect compact lower-bound fixture indices")
    source = work/"old.bas"
    source.write_text("NAME          SOURCE\n XL x00000000       e00000000\n"
                      " XL x00000001       g00000000\n XL x00000002       g00000002\nENDATA\n",
                      encoding="ascii")
    projected = _project_basis(source,work/"start.bas",removed)
    _export(work/"model.lp",3,rows,eq,q,kept,first)
    _run_native(work,binary,5,descriptor,work/"start.bas")
    point = native._primal_output(work/"native_primal.sol",3)
    w,nu,ncost = _lift_dual(work/"native_dual.sol",3,rows,eq,q,kept,first)
    primal = exact._primal(rows,eq,q,F(0),point)
    dual = exact._dual(rows,eq,q,F(0),w,nu,3)
    if (primal["objective"]!=F(1,5) or dual["upper_bound"]!=F(1,5) or ncost!=2 or
            w!=[F(6),F(0),F(3,2),F(0)] or nu!=[F(-1)]):
        raise exact.RecoveryFailure("Native bound/lower-multiplier round trip failed exact verification")
    return dict(original_objective="1/5",native_reduced_costs=["2","3"],
                lifted_scalar_multipliers=w,compact_basis_projection=projected)


def _inherited(predecessor,problem,objective,binary,work,removed):
    root = Path(predecessor).resolve(strict=True)
    model_path = root/"model.json"
    parent = conic.read_model(model_path)
    bindings = previous._registered(parent,model_path,objective)
    previous._row_append(parent,problem)
    report_path = root/"optimum.json"
    report = json.loads(report_path.read_text())
    if not exact.verify_solution(parent,objective,report)["exact_optimum_verified"]:
        raise previous.BasisUnavailable("Predecessor lacks an exact original optimum")
    path,digest,_,log_sha = previous._predecessor(parent,report,binary)
    if report["warm_start"].get("final_basis_sha256",digest)!=digest:
        raise previous.BasisUnavailable("The retained predecessor basis changed")
    bindings[str(path)],bindings[str(report_path)] = digest,native._sha(report_path)
    receipt = _project_basis(path,work/"start.bas",removed)
    receipt.update(predecessor_model=str(model_path),predecessor_basis_sha256=digest,
                   predecessor_native_log_sha256=log_sha,verified_parent_optimum=True)
    return receipt,bindings


def solve_lp(problem,objective,*,model_path,output=None,seconds=600,basis_seconds=100,
             presolve="off",predecessor=None,basis_directory=None,executable="/opt/homebrew/bin/soplex"):
    if seconds<=0 or basis_seconds<0 or seconds+basis_seconds>825 or presolve not in ("on","off"):
        raise ValueError("Use a one-thread proposal and exact solve within the watchdog batch")
    binary = Path(executable).resolve(strict=True)
    descriptor,owner = native._lock()
    try:
        bindings = previous._registered(problem,model_path,objective)
        for source in (__file__,native.__file__,exact.__file__,warm.__file__,previous.__file__,binary):
            path = Path(source).resolve()
            bindings[str(path)] = native._sha(path)
        if output is None:
            work = Path(tempfile.mkdtemp(prefix="projected_soplex_bounds_",dir=native.ROOT/"results"))
        else:
            work = Path(output).resolve()
            if work.parent!=native.ROOT/"results" or work.exists():
                raise ValueError("Use a fresh output directory directly inside results")
            work.mkdir()
        fixture = _fixture(work/"fixture",binary,descriptor)
        names,rows,eq,q,q0 = exact._spec(problem,objective)
        kept,removed,first = _indices(rows)
        if not names or not removed:
            raise ValueError("This adapter requires a scalar LP with explicit nonnegative coordinates")
        map_path = work/"bound_map.json"
        native._json(map_path,dict(model_sha256=exact._digest(problem),surviving_original_rows=kept,
            removed_rows=[[i,j,u] for i,(j,u) in removed.items()],
            representative_by_column=[[j,i,u] for j,(i,u) in sorted(first.items())],
            column_order="unchanged",equality_order="unchanged"))
        _export(work/"model.lp",len(names),rows,eq,q,kept,first)
        for file in (map_path,work/"model.lp"):
            bindings[str(file)] = native._sha(file)
        basis = None
        receipt = {}
        if basis_directory is not None:
            directory=Path(basis_directory).resolve(strict=True)
            source,record=directory/"start.bas",directory/"basis.json"
            saved=json.loads(record.read_text())
            if (saved["model_sha256"]!=exact._digest(problem)
                    or saved["objective_sha256"]!=exact._digest(objective)
                    or saved["basis_sha256"]!=native._sha(source)):
                raise ValueError("The supplied full-coordinate proposal has different inputs or bytes")
            bindings.update({str(source):saved["basis_sha256"],str(record):native._sha(record)})
            basis=work/"start.bas"
            receipt["full_coordinate_proposal"]=_project_basis(source,basis,removed)
        if predecessor is not None:
            try:
                receipt["old_basis"],extra = _inherited(predecessor,problem,objective,binary,work,removed)
                bindings.update(extra)
                basis = work/"start.bas"
            except (previous.BasisUnavailable,FileNotFoundError) as err:
                receipt["old_basis_unavailable"] = str(err)
        if basis is None and basis_seconds:
            try:
                receipt["highs"] = _highs(work/"highs.bas",work,len(names),rows,eq,q,kept,first,basis_seconds,presolve)
                basis = work/"highs.bas"
            except exact.RecoveryFailure as err:
                receipt["highs_basis_unavailable"] = str(err)
        if basis is not None:
            bindings[str(basis)] = native._sha(basis)
        serialized = dict(removed_original_rows=len(removed),bounded_columns=len(first),
            compact_inequalities=len(kept),equalities=len(eq),columns=len(names),
            original_rows=len(rows)+len(eq),compact_rows=len(kept)+len(eq),fixture=fixture,
            basis_proposal=receipt,source_bindings=bindings)
        native._json(work/"compact_launch.json",serialized)
        started = time.monotonic()
        returncode = _run_native(work,binary,seconds,descriptor,basis)
        report = dict(schema="projected-scalar-lp-exact-optimization-v1",status="NUMERICAL_CANDIDATE_UNVERIFIED",
            maximize=True,model_sha256=exact._digest(problem),objective_sha256=exact._digest(objective),
            objective=exact._plain(objective),primal=None,dual=None,accepted_bounds_changed=False,
            parent_SDP_feasibility_claimed=False,exact_infeasibility_proved=False,
            recovery_failures=[],native_artifacts_directory=str(work),compact=serialized,
            numerical=dict(backend="SoPlex",returncode=returncode,native_status_used_as_proof=False,
                           native_elapsed_seconds=time.monotonic()-started))
        try:
            point = native._primal_output(work/"native_primal.sol",len(names))
            audit = exact._primal(rows,eq,q,q0,point)
            report["primal"] = dict(values={k:str(v) for k,v in zip(names,point,strict=True)},
                                    **exact._plain(audit),method="native_rational_output_original_rows")
        except (ValueError,FileNotFoundError) as err:
            report["recovery_failures"].append(str(err))
        try:
            w,nu,ncost = _lift_dual(work/"native_dual.sol",len(names),rows,eq,q,kept,first)
            audit = exact._dual(rows,eq,q,q0,w,nu,len(names))
            report["dual"] = dict(scalar_multipliers=list(map(str,w)),equality_multipliers=list(map(str,nu)),
                                  original_bound_multipliers_recovered=ncost,**exact._plain(audit))
        except (ValueError,FileNotFoundError) as err:
            report["recovery_failures"].append(str(err))
        if os.getppid()!=owner or any(native._sha(path)!=digest for path,digest in bindings.items()):
            raise RuntimeError("The watchdog owner, native solver or an exact scientific input changed")
        report["exact_check"] = check = exact.verify_solution(problem,objective,report)
        if check["exact_optimum_verified"]:
            report.update(status="EXACT_LP_OPTIMUM_VERIFIED",objective_value=check["lower_bound"])
        elif check["exact_primal_verified"] or check["exact_dual_verified"]:
            report["status"] = "EXACT_LP_BOUNDS_VERIFIED"
        report["artifact_sha256"] = {p.name:native._sha(p) for p in work.iterdir() if p.is_file()}
        native._json(work/"result.json",report)
        return report
    finally:
        os.close(descriptor)


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family_directory",type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--seconds",type=int,default=600)
    parser.add_argument("--basis-seconds",type=int,default=100)
    parser.add_argument("--presolve",choices=("off","on"),default="off")
    start=parser.add_mutually_exclusive_group()
    start.add_argument("--predecessor",type=Path)
    start.add_argument("--basis-directory",type=Path)
    parser.add_argument("--save-optimum",action="store_true",
                        help="save a verified original optimum alongside its registered model")
    args = parser.parse_args()
    root = args.family_directory.resolve()
    path = root/"model.json"
    solver_gate.check_registered_input(native._sha(path),root/"registration/result.json")
    objective = {k:F(v) for k,v in json.loads((root/"objectives.json").read_text())["excess"].items()}
    baseline = native.ROOT/"results/global_projected_master_20261202/rank_range/objectives.json"
    if conic.plain(objective)!=json.loads(baseline.read_text())["excess"]:
        raise ValueError("The registered objective differs from the original excess")
    report = solve_lp(conic.read_model(path),objective,model_path=path,output=args.output,
                      seconds=args.seconds,basis_seconds=args.basis_seconds,presolve=args.presolve,
                      predecessor=args.predecessor,basis_directory=args.basis_directory)
    if args.save_optimum and report["exact_check"]["exact_optimum_verified"]:
        destination=root/"optimum.json"
        if destination.exists():
            raise FileExistsError(destination)
        conic.write_json(destination,report)
    print(json.dumps(dict(status=report["status"],exact_check=report["exact_check"],output=str(args.output))))


if __name__=="__main__":
    main()
