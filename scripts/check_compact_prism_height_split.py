"""Test one common diameter-height vector over each physical closing-wall partition."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import re
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read
from check_compact_common_shared_matching import negative_vector, bilinear


MODEL = ROOT/"results/compact_distance_20261223/n9/sharedWallProjection1sdp"
RESULT = ROOT/"results/compact_prism_height_split_20261226"


def scatter(second, cells):
    active = [(mass, h) for mass, h in cells if mass]
    assert all(mass >= 0 and (mass or not any(h)) for mass, h in cells)
    return [[entry - sum(h[i]*h[j]/mass for mass, h in active)
             for j, entry in enumerate(row)] for i, row in enumerate(second)]


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    from flint import ctx
    from research.global_formulation import conic, projected_lp_solver, projected_soplex, solver_gate
    from check_compact_d9_axial_atom_support import compact_distances, factors, conditional_factors
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESULT)
    args = parser.parse_args()
    out = (ROOT/args.output).resolve()
    assert out.parent == ROOT/"results" and not out.exists()
    out.mkdir()
    folder = MODEL/"angleRepair1"
    point = folder/"original_point.exact.json"
    receipt = read(folder/"result.json")
    gate = solver_gate
    sha = gate.file_digest(MODEL/"model.json")
    gate.check_registered_input(sha, MODEL/"registration/result.json")
    assert receipt["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE"
    assert receipt["verified_preflight"]["frozen_input_sha256"] == sha
    assert receipt["original_point_sha256"] == gate.file_digest(point)
    p = {k:Q(v) for k,v in read(point).items()}
    height = [p[f"flow_D9_height_{i}"] for i in range(9)]
    H = [[p[f"flow_D9_square_{min(i,j)}_{max(i,j)}"] for j in range(9)] for i in range(9)]
    cells = {}
    for key,v in p.items():
        match = re.fullmatch(r"flow_D9_wall_(\d+)_(\d+)_mass",key)
        if match:
            cells[tuple(map(int,match.groups()))] = (v,[p[key[:-4]+f"height_{i}"] for i in range(9)])
    partitions = {}
    negative = []
    for axis in range(9):
        selected = {k:value for k,value in cells.items() if k[0] & (1<<axis)}
        assert sum(v[0] for v in selected.values()) == p["N_D9"]
        assert [sum(v[1][i] for v in selected.values()) for i in range(9)] == height
        partitions[axis] = selected
        K = scatter(H,selected.values())
        z = negative_vector(K)
        if z is not None:
            value = bilinear(K,z,z)
            assert value < 0
            negative.append(dict(axis_one_based=axis+1,direction=z,quadratic_value=value,
                conditional_projections={str(k):sum(x*y for x,y in zip(z,h))/m for k,(m,h) in selected.items() if m}))
    sources = [point,folder/"result.json",MODEL/"model.json", Path(__file__).resolve(),
               ROOT/"scripts/check_compact_common_shared_matching.py",ROOT/"scripts/check_compact_d9_axial_atom_support.py",
               ROOT/"scripts/check_compact_shared_wall_prism_edges.py", ROOT/"research/global_formulation/compact_wall_flow.py",
               ROOT/"research/global_formulation/compact_shared_wall_prism_edges.md",Path(projected_soplex.__file__),
               Path(projected_lp_solver.__file__)]
    report = dict(model_sha256=sha,point_sha256=receipt["original_point_sha256"],partitions_checked=9,
                  negative_partition_rows=negative,source_sha256={str(k.relative_to(ROOT)):gate.file_digest(k) for k in sources})
    ctx.prec = 192
    C = compact_distances.inverse(("D",9))
    base = factors(C)
    extra = conditional_factors(C)
    M,h = cells[6,0]
    a,b = (p[f"shared_wall_D9_6_label{m}_mass"] for m in (4,5))
    assert a+b == M and min(a,b)>0
    keys = [f"height_label4_{i}" for i in range(9)]
    slack = "auxiliary_violation"
    constraints = []
    for label, mass in ((4,a),(5,b)):
        for name,(offset,u) in (base|extra[label]).items():
            offset = Q(offset)*mass
            if label==5:
                offset += sum(x*y for x,y in zip(u,h))
                u = [-x for x in u]
            row = conic.plus(dict(zip(keys,u)),{"":offset})
            constraints.append((f"label{label}_{name}",row))
    at = {k:a*x/M for k,x in zip(keys,h)}
    def eval_split(s):
        return min(conic.value(row,s) for _,row in constraints)
    def try_split(s):
        if eval_split(s)<0:
            return False
        h4 = [s[k] for k in keys]
        h5 = [x-y for x,y in zip(h,h4)]
        for axis in (1,2):
            other = [v for k,v in partitions[axis].items() if k!=(6,0)]
            residual = scatter(H,[*other,(a,h4),(b,h5)])
            if negative_vector(residual) is not None:
                return False
        return True
    report.update(prism_and_height_halfspaces=len(constraints),shared_label_masses=[a,b],
                  proportional_split_minimum=eval_split(at))
    if negative:
        report["status"] = "EXACT_CLOSING_WALL_HEIGHT_PARTITION_VIOLATION"
    elif try_split(at):
        report.update(status="EXACT_PRISM_HEIGHT_SPLIT_FEASIBLE",label4_heights=at)
    else:
        enlarged = [dict(name=k,entries=[[conic.plus(v,{slack:Q(1)})]]) for k,v in constraints]
        enlarged.append(dict(name="auxiliary_nonnegative",entries=[[{slack:Q(1)}]]))
        problem = conic.model([*keys,slack],enlarged)
        conic.write_json(out/"diagnostic_lp.json",problem)
        objective = {slack:Q(-1)}
        projected_soplex.solve_lp(problem,objective,seconds=40,output=out/"soplex")
        candidate = read(out/"soplex/result.json")
        proof = projected_lp_solver.verify_solution(problem,objective,candidate)
        report["lp_verification"] = proof
        if proof["exact_dual_verified"] and Q(proof["upper_bound"])<0:
            report["status"] = "EXACT_SHARED_PRISM_HEIGHT_SPLIT_INFEASIBLE"
        elif proof["exact_primal_verified"] and Q(proof["lower_bound"])==0:
            sample = {k:Q(candidate["primal"]["values"][k]) for k in keys}
            report.update(status="EXACT_PRISM_HEIGHT_SPLIT_FEASIBLE" if try_split(sample)
                          else "EXACT_PRISM_LINEAR_SPLIT_FEASIBLE_COVARIANCE_UNDECIDED",label4_heights=sample)
        else:
            report["status"] = "SHARED_PRISM_HEIGHT_SPLIT_UNDECIDED"
    conic.write_json(out/"result.json",report)
    print(report["status"],"negative partitions",len(negative),"halfspaces",len(constraints),flush=True)


if __name__ == "__main__":
    main()
