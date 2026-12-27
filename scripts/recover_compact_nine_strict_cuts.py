"""Recover an original rational compact n=9 certificate from PSD rank-one cuts."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

FOLDER = ROOT / "results/compact_distance_20261223/n9/strict1sdp"
RADIUS = "strict_cosh_squared_radius"
SCALE = "certificate_projective_scale"
MARGIN = "certificate_phase_one"
ZERO = Q(0)
ONE = Q(1)


def read(path):
    return json.loads(path.read_text())


def accumulate(target, source, weight):
    for name, value in source.items():
        answer = target.get(name, ZERO) + weight * value
        if answer:
            target[name] = answer
        else:
            target.pop(name, None)


def quadratic(matrix, direction):
    result = {}
    for k, (i, x) in enumerate(direction):
        for j, y in direction[:k]:
            accumulate(result, matrix[i][j], 2*x*y)
        accumulate(result, matrix[i][i], x*x)
    return result


def find_zero_coordinates(equations):
    """Each recorded equation proves its new coordinate zero given earlier ones."""
    steps = {}
    while True:
        count = len(steps)
        for index, row in enumerate(equations):
            if row.get(""):
                continue
            unknown = [key for key in row if key not in steps and key]
            if len(unknown) == 1:
                steps[unknown[0]] = index
        if len(steps) == count:
            return steps


def negative_direction(matrix):
    """A negative rational quadratic form, or None for an exactly PSD matrix."""
    if not matrix:
        return None
    a = matrix[0][0]
    tail = [row[1:] for row in matrix[1:]]
    b = matrix[0][1:]
    if a < 0:
        return [ONE] + [ZERO]*len(b)
    if not a:
        for i, v in enumerate(b):
            if v:
                w = [-(abs(tail[i][i])+1)/(2*v)] + [ZERO]*len(b)
                w[i+1] = ONE
                return w
        w = negative_direction(tail)
        return [ZERO, *w] if w is not None else None
    schur = [[c-b[i]*b[j]/a for j, c in enumerate(row)] for i, row in enumerate(tail)]
    w = negative_direction(schur)
    if w is None:
        return None
    return [-sum((v*z for v, z in zip(b, w, strict=True)), ZERO)/a, *w]


def simplest(matrix, vector):
    magnitude = max(map(abs, vector))
    norm = [v/magnitude for v in vector]
    for scale in (1, 4, 16, 64, 256, 1024, 65536, 1048576):
        v = [round(z*scale) for z in norm]
        if sum(a*sum(b*c for b,c in zip(v,row,strict=True))
               for a,row in zip(v,matrix,strict=True)) < 0:
            divisor = 0
            for a in v:
                divisor = gcd(divisor, a)
            return [(i, Q(z//divisor)) for i, z in enumerate(v) if z]
    return [(i, z) for i, z in enumerate(norm) if z]


def separate(problem, point, conic):
    """Every reported direction gives a strictly negative original affine row."""
    cuts = []
    for index, block in enumerate(problem["blocks"]):
        entries = block["entries"]
        if len(entries) == 1 or block["name"] == RADIUS:
            continue
        matrix = [[conic.value(entry, point) for entry in row] for row in entries]
        w = negative_direction(matrix)
        if w is not None:
            direction = simplest(matrix, w)
            if conic.value(quadratic(entries, direction), point) >= 0:
                raise ValueError("Separation failed its original rational quadratic-form check")
            cuts.append([index, direction])
    return cuts


def parse_direction(problem, block, direction):
    if type(block) is not int or not 0 <= block < len(problem["blocks"]):
        raise ValueError("Unknown original block")
    order = len(problem["blocks"][block]["entries"])
    if not direction or any(type(i) is not int or not 0 <= i < order for i,_ in direction):
        raise ValueError("Invalid original principal index")
    result = tuple((i, Q(v)) for i, v in direction)
    if any(not v for _,v in result) or tuple(sorted(dict(result).items())) != result:
        raise ValueError("Invalid sparse rational direction")
    return result


def check_certificate(problem, cert):
    """Check the entire affine polynomial identity from the original full matrices."""
    kind = cert["identity"]
    if kind == "original_Farkas":
        target = {"": -ONE}
    elif kind == "original_energy_at_least_one":
        target = {"": -ONE, **{k: ONE for k in problem["variables"] if k.startswith("E_")}}
        radius, = (b for b in problem["blocks"] if b["name"] == RADIUS)
        expected = [[{k:-v for k,v in target.items()}, {"": ONE}], [{"": ONE}, {RADIUS: ONE}]]
        if radius["entries"] != expected:
            raise ValueError("The original energy gap differs from the finite-radius block")
    else:
        raise ValueError("Unknown original identity")
    total = {}
    for term in cert["psd"]:
        weight = Q(term["weight"])
        if weight <= 0:
            raise ValueError("A nonpositive rank-one multiplier was stored")
        block = term["block"]
        direction = parse_direction(problem, block, term["direction"])
        # Sum over the FULL matrix here independently of triangular LP assembly.
        entries = problem["blocks"][block]["entries"]
        for i,v in direction:
            for j,w in direction:
                accumulate(total, entries[i][j], weight*v*w)
    for key, value in cert["equations"].items():
        index = int(key)
        if not 0 <= index < len(problem["equations"]) or str(index) != str(key):
            raise ValueError("Unknown original equality")
        accumulate(total, problem["equations"][index], Q(value))
    if total != target:
        raise ValueError("Original affine certificate identity failed")
    return dict(identity=kind, exact_original_infeasibility_verified=True,
                original_coordinates=len(problem["variables"]), positive_rank_one_terms=len(cert["psd"]),
                nonzero_equality_potentials=len(cert["equations"]))


def build(problem, directions, conic):
    zero = find_zero_coordinates(problem["equations"])
    names = [k for k in problem["variables"] if k not in zero and k != RADIUS]
    assert SCALE not in problem["variables"] and MARGIN not in problem["variables"]
    assert RADIUS not in zero
    special, = (i for i,b in enumerate(problem["blocks"]) if b["name"] == RADIUS)
    energy_gap = {"": ONE, **{k:-ONE for k in problem["variables"] if k.startswith("E_")}}
    assert problem["blocks"][special]["entries"] == [[energy_gap, {"": ONE}], [{"": ONE}, {RADIUS: ONE}]]
    def homogeneous(row):
        if RADIUS in row:
            raise ValueError("Radius occurs outside its original strict block")
        return {(SCALE if not k else k):v for k,v in row.items() if k not in zero}
    gap = homogeneous(energy_gap)
    rows = [{MARGIN:-ONE}, {SCALE:ONE, MARGIN:-ONE, "":-ONE}, {**gap, MARGIN:-ONE, "":-ONE}]
    witnesses = []
    seen = set()
    def append(index, direction):
        row = homogeneous(quadratic(problem["blocks"][index]["entries"], direction))
        if not row or (row.keys() == {SCALE} and row[SCALE]>=0):
            return
        key = tuple(sorted(row.items()))
        if key not in seen:
            seen.add(key)
            rows.append({**row, MARGIN:-ONE})
            witnesses.append((index,direction))
    for index, block in enumerate(problem["blocks"]):
        if index == special:
            continue
        entries = block["entries"]
        for i,row in enumerate(entries):
            append(index, ((i,ONE),))
            for j in range(i):
                if homogeneous(row[j]):
                    append(index, ((j,ONE), (i,ONE)))
                    append(index, ((j,ONE), (i,-ONE)))
    for index, direction in directions:
        if index == special:
            raise ValueError("Projective search uses the parent PSD blocks")
        append(index, parse_direction(problem, index, direction))

    equalities, eq_indices, eq_seen = [], [], set()
    for i,row in enumerate(problem["equations"]):
        h = homogeneous(row)
        key = tuple(sorted(h.items()))
        if h and key not in eq_seen:
            equalities.append(h)
            eq_indices.append(i)
            eq_seen.add(key)
    blocks = [dict(name=f"g{i}", entries=[[r]]) for i,r in enumerate(rows)]
    lp = conic.model([*names,SCALE,MARGIN], blocks, equalities,
                     dict(role="certificate_search_for_exact_original_SDP", common_margin=MARGIN))
    return lp, zero, witnesses, eq_indices, special


def recover(problem, report, zero, witnesses, eq_indices, special):
    dual = report["dual"]
    weights = list(map(Q, dual["scalar_multipliers"]))
    potentials = list(map(Q, dual["equality_multipliers"]))
    _, scale, gap = weights[:3]
    if -(scale+gap) != Q(dual["upper_bound"]) or not scale+gap or min(weights)<0:
        raise ValueError("Phase-I dual did not normalize")
    terms = [(block,vec,mul) for (block,vec),mul in zip(witnesses,weights[3:],strict=True) if mul]
    eqs = {i:mul for i,mul in zip(eq_indices,potentials,strict=True) if mul}
    if scale:
        # The original strict top-left form is an available PSD direction.
        if gap:
            terms.append((special,((0,ONE),),gap))
        divisor, kind = scale, "original_Farkas"
        expected = {"": -scale}
    else:
        divisor, kind = gap, "original_energy_at_least_one"
        expected = {"": -gap, **{k:gap for k in problem["variables"] if k.startswith("E_")}}
    residual = defaultdict(Q)
    for block,vec,mul in terms:
        accumulate(residual, quadratic(problem["blocks"][block]["entries"], vec), mul)
    for i,mul in eqs.items():
        accumulate(residual, problem["equations"][i], mul)
    accumulate(residual, expected, -ONE)
    for name,i in reversed(zero.items()):
        if name in residual:
            row = problem["equations"][i]
            value = -residual[name]/row[name]
            eqs[i] = eqs.get(i,ZERO)+value
            accumulate(residual, row, value)
    if residual:
        raise ValueError("Could not lift the phase-I dual to the original affine identity")
    certificate = dict(identity=kind, psd=[dict(block=i,direction=v,weight=w/divisor) for i,v,w in terms],
                       equations={str(i):v/divisor for i,v in eqs.items() if v})
    return certificate, check_certificate(problem, certificate)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--seconds", type=int, default=240)
    parser.add_argument("--seed", type=Path, action="append", default=[],
                        help="An original-coordinate candidate or exact LP result for separating-direction proposals")
    parser.add_argument("--previous", type=Path, help="Earlier next_directions.json for this original input")
    parser.add_argument("--replay", action="store_true", help="Check a saved original certificate or point")
    args = parser.parse_args()
    if not args.name.isalnum() or not 1 <= args.seconds <= 780:
        raise ValueError("Use an alphanumeric name and a bounded native allocation")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, projected_lp_solver, projected_soplex, solver_gate
    def gate():
        reg = solver_gate.check_registered_input(solver_gate.file_digest(FOLDER/"model.json"),
                                                 FOLDER/"registration/result.json")
        ready = solver_gate.verify_native(FOLDER/"ready/input.dat-s", FOLDER/"ready/solver_ready.json")
        assert ready["frozen_input_sha256"] == solver_gate.file_digest(FOLDER/"model.json")
        return dict(preflight=ready, registration=reg["registration_sha256"])
    bound = gate()
    digest = bound["preflight"]["frozen_input_sha256"]
    original = conic.read_model(FOLDER/"model.json")
    target = FOLDER/args.name
    if args.replay:
        if (target/"original_certificate.json").exists():
            checked = check_certificate(original, read(target/"original_certificate.json"))
        else:
            point = {k:Q(v) for k,v in read(target/"original_feasible_point.json").items()}
            result = conic.check_point(original, point)
            checked = dict(exact_original_feasible=True, point_sha256=result["candidate_sha256"])
        assert bound == gate()
        print(checked, flush=True)
        return
    target.mkdir()
    paths = [Path(__file__), Path(conic.__file__), Path(projected_soplex.__file__),
             Path(projected_lp_solver.__file__), ROOT/"scripts/solve_compact_distance_lp.py"]
    for p in [*args.seed, *([args.previous] if args.previous else [])]:
        if not p.resolve().is_relative_to(ROOT/"results"):
            raise ValueError("Use retained seeds and directions in results")
        paths.append(p.resolve())
    def bindings():
        return {str(p.resolve().relative_to(ROOT)):solver_gate.file_digest(p) for p in paths}
    initial = bindings()
    directions = []
    if args.previous:
        previous = read(args.previous)
        if previous["model_sha256"] != digest:
            raise ValueError("Wrong source for saved directions")
        directions = previous["directions"]
    for path in args.seed:
        seed = read(path)
        if "primal" in seed:
            seed = seed["primal"]["values"]
        if not set(seed) <= set(original["variables"]):
            raise ValueError("Unknown seed variable")
        point = dict.fromkeys(original["variables"],ZERO)
        point.update((k,Q(v)) for k,v in seed.items())
        directions.extend(separate(original,point,conic))
    lp, zero, witnesses, eq_indices, special = build(original,directions,conic)
    objective = {MARGIN:ONE}
    print("Phase-I variables, inequalities, equalities",len(lp["variables"]),len(lp["blocks"]),
          len(lp["equations"]),flush=True)
    report = projected_soplex.solve_lp(lp,objective,seconds=args.seconds,output=target/"native")
    exact = projected_lp_solver.verify_solution(lp,objective,report)
    summary = dict(status="NO_EXACT_ORIGINAL_SDP_DECISION", phase_one=exact, original_gate=bound,
                   source_bindings=initial, accepted_bounds_changed=False, geometric_review="pending")
    if exact["exact_dual_verified"] and Q(exact["upper_bound"]) < 0:
        cert,checked = recover(original,report,zero,witnesses,eq_indices,special)
        conic.write_json(target/"original_certificate.json",cert)
        summary.update(status="EXACT_ORIGINAL_INFEASIBILITY_CERTIFICATE",original=checked)
    elif exact["exact_primal_verified"] and Q(exact["lower_bound"]) == 0:
        values = {k:Q(v) for k,v in report["primal"]["values"].items()}
        scale = values[SCALE]
        assert scale >= 1 and values[MARGIN] == 0
        point = {k:values.get(k,ZERO)/scale for k in original["variables"]}
        gap = conic.value(original["blocks"][special]["entries"][0][0],point)
        assert gap >= 1/scale
        point[RADIUS] = 1/gap
        if any(conic.value(row,point) for row in original["equations"]):
            raise ValueError("Homogenized point did not reconstruct the original equalities")
        new = separate(original,point,conic)
        summary.update(gap=gap,new_violated_original_blocks=len(new))
        if new:
            directions.extend(new)
            conic.write_json(target/"next_directions.json",dict(model_sha256=digest,directions=directions))
        else:
            verified = conic.check_point(original,point)
            conic.write_json(target/"original_feasible_point.json",point)
            summary.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",point_sha256=verified["candidate_sha256"],
                           original_equations=verified["equalities_checked"],original_cones=len(verified["blocks"]))
    assert initial == bindings() and bound == gate()
    conic.write_json(target/"result.json",summary)
    print(summary["status"],exact,summary.get("new_violated_original_blocks"),flush=True)


if __name__ == "__main__":
    main()
