"""Reuse a checked native optimum basis for a prefix-preserving LP extension.

For free structural columns, SoPlex's MPS basis format defaults unmentioned
columns to nonbasic zero and unmentioned rows to basic. Each new equation
or inequality gets its own basic row variable, including fixed row variables
at equalities. The basis is block triangular with identity lower diagonal
block. New occupations are free columns initialized to zero. Nonzero old
row multipliers cannot give a reduced cost on a new column because each old
row is unchanged. The old point can violate the new constraints. An exact
primal and dual replay on the child decides the new optimum.
"""
from fractions import Fraction as F
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import time

from . import conic, projected_lp_solver as exact, projected_soplex as native
from . import projected_soplex_warm as warm, solver_gate


class BasisUnavailable(ValueError):
    """The original native optimal basis cannot be reused safely."""


def _row_append(parent, child):
    count = len(parent['blocks'])
    if (parent['schema'] != child['schema']
            or child['variables'][:len(parent['variables'])] != parent['variables']
            or child['equations'][:len(parent['equations'])] != parent['equations'] or len(child['blocks']) <= count
            or child['blocks'][:count] != parent['blocks']):
        raise ValueError('The child must retain all original LP coordinates, equations and scalar row prefix')
    for block in child['blocks']:
        if len(block['entries']) != 1 or len(block['entries'][0]) != 1:
            raise ValueError('Basis extension requires a pure scalar LP')
    return len(child['blocks']) - count


def _registered(problem, path, objective):
    path = Path(path).resolve(strict=True)
    registration = path.parent/'registration/result.json'
    digest = native._sha(path)
    solver_gate.check_registered_input(digest, registration)
    with path.open() as source:
        if exact._digest(json.load(source)) != exact._digest(problem):
            raise ValueError('The supplied model differs from its registered file')
    objective_path = path.parent/'objectives.json'
    if json.loads(objective_path.read_text())['excess'] != exact._plain(objective):
        raise ValueError('The registered objective changed')
    return {str(path):digest, str(registration):native._sha(registration),
            str(objective_path):native._sha(objective_path)}


def _basis_coords(path, problem, report):
    """Check complementary statuses against the verified original primal and dual."""
    variables, equalities, blocks = problem['variables'], problem['equations'], problem['blocks']
    columns, rows = set(), set()
    with path.open(encoding='ascii') as stream:
        if stream.readline().split()[:1] != ['NAME']:
            raise BasisUnavailable('Missing native MPS basis header')
        for line in stream:
            if line.strip() == 'ENDATA':
                if any(t.strip() for t in stream):
                    raise BasisUnavailable('Trailing native MPS basis records')
                break
            match = re.fullmatch(r'(XL|XU)\s+x([0-9]{8})\s+([eg])([0-9]{8})', line.strip())
            if not match:
                raise BasisUnavailable('Unsupported native MPS record for free columns')
            status, col, prefix, index = match.groups()
            j, i = int(col), int(index)
            if (j >= len(variables) or i >= (len(blocks) if prefix=='g' else len(equalities))
                    or (prefix=='g' and status!='XL') or j in columns or (prefix,i) in rows):
                raise BasisUnavailable('Wrong original basis row, bound, column or duplicate')
            columns.add(j)
            rows.add((prefix,i))
        else:
            raise BasisUnavailable('Missing native ENDATA basis terminator')
    point = {n:F(v) for n,v in report['primal']['values'].items()}
    if any(point[n] for j,n in enumerate(variables) if j not in columns):
        raise BasisUnavailable('A nonbasic free column is nonzero at the saved optimum')
    for key, prefix in (('scalar_multipliers','g'), ('equality_multipliers','e')):
        if any(F(v) for i,v in enumerate(report['dual'][key]) if (prefix,i) not in rows):
            raise BasisUnavailable('A basic row has a nonzero saved multiplier')
    for prefix,i in rows:
        if prefix=='g' and conic.value(blocks[i]['entries'][0][0],point):
            raise BasisUnavailable('A nonbasic lower row has nonzero saved slack')
    return len(columns)


def _predecessor(parent, previous, binary):
    start = previous.get('warm_start', {})
    if not start.get('directory') or not previous.get('native_artifacts_directory'):
        raise BasisUnavailable('The verified parent report has no native final-basis record')
    root = Path(start['directory']).resolve()
    rational = Path(previous['native_artifacts_directory']).resolve()
    basis = root/'final.bas'
    if root.parent != native.ROOT/'results' or rational != root/'rational':
        raise BasisUnavailable('The parent final basis and rational run are in different directories')
    if start.get('native_prefix') != [str(binary),'--readbas='+str(root/'start.bas'),'--writebas='+str(basis)]:
        raise BasisUnavailable('The parent run did not request this native output basis')
    if start.get('source_bindings',{}).get(str(binary)) != native._sha(binary):
        raise BasisUnavailable('The original native executable differs from this one')
    log = rational/'solver.stdout'
    if native._sha(log) != previous['artifact_sha256']['solver.stdout']:
        raise BasisUnavailable('The parent native stdout differs from its checked report')
    with log.open() as source:
        if not any('Written basis information to file <'+str(basis)+'>' in line for line in source):
            raise BasisUnavailable('No successful parent native write receipt for final.bas')
    digest = native._sha(basis)
    count = _basis_coords(basis, parent, previous)
    return basis, digest, count, native._sha(log)


def _basis_solve(directory, binary, basis_path, basis_sha, problem, objective, seconds):
    start = directory/'start.bas'
    shutil.copyfile(basis_path, start)
    if native._sha(start) != basis_sha:
        raise BasisUnavailable('The parent basis changed while being copied')
    shim, flags = warm._shim(directory,binary,start)
    sources = [Path(__file__).resolve(), Path(warm.__file__).resolve(), Path(native.__file__).resolve(),
               Path(exact.__file__).resolve(), binary, shim, start]
    bindings = {str(path):native._sha(path) for path in sources}
    report = native.solve_lp(problem,objective,seconds=seconds,output=directory/'rational',executable=shim)
    warm._basis_read(directory/'rational',start)
    if any(native._sha(path) != digest for path,digest in bindings.items()):
        raise RuntimeError('An exact row-append solver input changed during the run')
    checked = exact.verify_solution(problem,objective,report)
    report['warm_start'] = dict(directory=str(directory),basis_sha256=basis_sha,
        source_bindings=bindings,native_prefix=flags,independent_rational_replay=True)
    if checked['exact_optimum_verified'] and (directory/'final.bas').is_file():
        report['warm_start']['final_basis_sha256'] = native._sha(directory/'final.bas')
    return report


def _fixture(directory, binary):
    """The old optimum violates the new row; exact reoptimization must change it."""
    parent = conic.model(['a','b','free'], [dict(name='old_cap',entries=[[conic.form(a=1,b=-1,free=1)]]),
                         dict(name='lower',entries=[[conic.form(1,b=1)]])], [conic.form(-F(1,3),a=1,free=1)])
    objective = conic.form(b=1)
    old = directory/'parent'
    old.mkdir(parents=True)
    # A deterministic proposal in the original e/g/x coordinates; free is nonbasic zero.
    initial = directory/'initial.bas'
    initial.write_text('NAME          FIXTURE\n XL x00000000       e00000000\n XL x00000001       g00000000\nENDATA\n',encoding='ascii')
    result = _basis_solve(old,binary,initial,native._sha(initial),parent,objective,5)
    check = exact.verify_solution(parent,objective,result)
    if not check['exact_optimum_verified'] or F(check['lower_bound']) != F(1,3):
        raise BasisUnavailable('Wrong checked parent regression optimum')
    basis = old/'final.bas'
    _basis_coords(basis,parent,result)
    cut = conic.form(F(1,5),b=-1)
    slack = conic.value(cut,{n:F(v) for n,v in result['primal']['values'].items()})
    # The old basis implicitly adds a zero nonbasic structural variable and a
    # basic fixed row at the new equality. Reoptimization must move both.
    child = conic.model([*parent['variables'],'occupation'],
                        [*parent['blocks'],dict(name='new_cap',entries=[[conic.form(F(1,5),occupation=-1)]])],
                        [*parent['equations'],conic.form(occupation=1,b=-1)])
    if _row_append(parent,child)!=1 or slack != -F(2,15):
        raise BasisUnavailable('The regression missed the violated original-unit append')
    work = directory/'child'
    work.mkdir()
    result = _basis_solve(work,binary,basis,native._sha(basis),child,objective,5)
    check = exact.verify_solution(child,objective,result)
    if (not check['exact_optimum_verified'] or F(check['lower_bound'])!=F(1,5)
            or F(result['dual']['scalar_multipliers'][-1])!=1
            or F(result['primal']['values']['occupation']) != F(1,5)):
        raise BasisUnavailable('The native violated-append regression failed original primal/dual verification')
    _basis_coords(work/'final.bas',child,result)
    return dict(parent_optimum='1/3',old_slack='-2/15',child_optimum='1/5',new_row_dual='1',
                parent_basis_sha256=native._sha(basis),native_parser_and_original_optima_checked=True)


def solve_lp(problem, objective, *, parent, parent_model_path, child_model_path, previous,
             output=None, seconds=600, basis_seconds=120, executable='/opt/homebrew/bin/soplex'):
    """Optimize the registered pure append, falling back to ordinary HiGHS/SoPlex.

    Validation of the two scientific inputs and exact parent optimum is mandatory.
    A missing/incompatible parent basis or incomplete native child proposal may
    use the standard warm driver within the same remaining native-time budget.
    """
    if seconds<=0 or basis_seconds<=0 or seconds+basis_seconds>840:
        raise ValueError('Reserve watchdog time outside the native proposals')
    descriptor, owner = native._lock()
    try:
        added = _row_append(parent,problem)
        bindings = _registered(parent,parent_model_path,objective)
        bindings.update(_registered(problem,child_model_path,objective))
        parent_path, child_path = Path(parent_model_path).resolve(),Path(child_model_path).resolve()
        reg = json.loads((child_path.parent/'registration/result.json').read_text())
        if reg.get('parent_input_sha256') != bindings[str(parent_path)]:
            raise ValueError('The child registration names a different parent')
        predecessor = parent_path.parent/'optimum.json'
        if json.loads(predecessor.read_text()) != previous:
            raise ValueError('The supplied parent report differs from its retained optimum')
        bindings[str(predecessor)] = native._sha(predecessor)
        if not exact.verify_solution(parent,objective,previous)['exact_optimum_verified']:
            raise ValueError('A checked exact parent optimum is required')
        binary = Path(executable).resolve(strict=True)
        if output is None:
            directory = Path(tempfile.mkdtemp(prefix='projected_soplex_append_',dir=native.ROOT/'results'))
        else:
            directory = Path(output).resolve()
            if directory.parent!=native.ROOT/'results' or directory.exists():
                raise ValueError('Use a fresh direct child directory of results')
            directory.mkdir()
        deadline = time.monotonic() + seconds + basis_seconds
        details = dict(parent_model_file_sha256=bindings[str(parent_path)],
            child_model_file_sha256=bindings[str(child_path)],parent_result_sha256=bindings[str(predecessor)],
            objective_sha256=exact._digest(objective),appended_scalar_rows=added,
            previous_scalar_rows=len(parent['blocks']),columns=len(problem['variables']),
            equalities=len(problem['equations']),appended_columns=len(problem['variables'])-len(parent['variables']),
            appended_equations=len(problem['equations'])-len(parent['equations']),registered_inputs_verified=True)
        report = None
        try:
            basis,basis_sha,count,log_sha = _predecessor(parent,previous,binary)
            if (previous['warm_start'].get('final_basis_sha256',basis_sha) != basis_sha):
                raise BasisUnavailable('The retained parent final basis checksum changed')
            bindings[str(basis)] = basis_sha
            details.update(final_basis_file=str(basis),parent_native_stdout_sha256=log_sha,
                           parent_final_basis_sha256=basis_sha,old_basic_structural_columns=count)
            details['native_append_fixture'] = _fixture(directory/'fixture',binary)
            native._json(directory/'append_launch.json',details)
            report = _basis_solve(directory,binary,basis,basis_sha,problem,objective,seconds)
            if not report['exact_check']['exact_optimum_verified']:
                native._json(directory/'append_candidate.json',report)
                details['fallback_reason'] = 'The direct append did not return matching exact bounds'
        except (BasisUnavailable,exact.RecoveryFailure,FileNotFoundError) as error:
            details['fallback_reason'] = str(error)
        if 'fallback_reason' in details:
            remaining = max(0,int(deadline-time.monotonic()))
            if remaining>=10:
                propose = min(basis_seconds,max(1,remaining//3))
                report = warm.solve_lp(problem,objective,seconds=min(seconds,remaining-propose),
                                       basis_seconds=propose,executable=binary)
                details['standard_warm_fallback_used'] = True
            elif report is None:
                native._json(directory/'append_incomplete.json',details)
                raise BasisUnavailable('No native time remains for ordinary warm fallback; use a new bounded batch')
        if os.getppid()!=owner or any(native._sha(path)!=sha for path,sha in bindings.items()):
            raise RuntimeError('The monitored owner or one of the registered inputs and basis changed')
        report['exact_check'] = exact.verify_solution(problem,objective,report)
        report['append_start'] = details
        native._json(directory/'result.json',report)
        return report
    finally:
        os.close(descriptor)
