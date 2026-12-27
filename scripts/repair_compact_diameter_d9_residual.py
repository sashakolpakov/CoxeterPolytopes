"""Fit an exact rational D9 residual Gram coupling to the original diameter contacts."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
import os
from pathlib import Path
import sys

from complete_compact_diameter_pair import completion
from extract_compact_nine_pure import RADIUS, read
from solve_compact_distance_lp import ROOT, inherited_lock


def decompose(L, C):
    """Return positive weights q and rank-one rational U with tr(C U)=1."""
    n = len(L)
    rest = [r[:] for r in L]
    q, U = [], []
    for k in range(n):
        pivot = rest[k][k]
        assert pivot >= 0
        if not pivot:
            assert not any(rest[k])
            continue
        col = [rest[i][k] for i in range(n)]
        square = [[x*y/pivot for y in col] for x in col]
        t = sum(C[i][j]*square[j][i] for i in range(n) for j in range(n))
        assert t > 0
        u = [[x/t for x in row] for row in square]
        assert sum(C[i][j]*u[j][i] for i in range(n) for j in range(n)) == 1
        q.append(t)
        U.append(u)
        rest = [[rest[i][j]-square[i][j] for j in range(n)] for i in range(n)]
    assert all(not any(row) for row in rest) and sum(q) == n-1
    return q, U


def repair_weights(q, pairs, approx, grid):
    # The upper triangle gives pi_st. The row sums determine its diagonal.
    pi = [[Q(0) for _ in q] for _ in q]
    for (s,t), x in zip(pairs, approx, strict=True):
        w = min(grid,max(0,int(x*grid)))
        pi[s][t] = pi[t][s] = min(q[s],q[t])*Q(w,grid)
    scale = min([Q(1)] + [qi/sum(row) for row,qi in zip(pi,q,strict=True) if sum(row)])
    pi = [[v*scale for v in row] for row in pi]
    for s in range(len(q)):
        pi[s][s] = q[s]-sum(pi[s])
    assert all(min(row) >= 0 and sum(row) == qi for row,qi in zip(pi,q,strict=True))
    assert all(pi[s][t] == pi[t][s] for s,t in pairs)
    return pi


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(200000)
    parser = ArgumentParser(description=__doc__)
    for k in ("parent","model","point","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args = parser.parse_args()
    parent,target,path,out = ((ROOT/k).resolve() for k in (args.parent,args.model,args.point,args.output))
    tree = ROOT/"results/compact_distance_20261223/n9"
    if parent.parent != tree or target.parent != tree or not path.is_relative_to(parent) or out.parent != target or out.exists():
        raise ValueError("Use the registered H9 union, its exact point, the registered contacts and a fresh target child")
    sys.path.insert(0,str(ROOT))
    import numpy as np
    from scipy.optimize import linprog
    from research.global_formulation import compact_diameter_pair as full, compact_nine_traces as traces, conic, solver_gate as gate
    files = {Path(__file__),path,ROOT/"scripts/complete_compact_diameter_pair.py",
             ROOT/"scripts/extract_compact_nine_pure.py",ROOT/"scripts/solve_compact_distance_lp.py",
             Path(conic.__file__),Path(gate.__file__),Path(traces.__file__),Path(full.__file__)}
    for folder in (parent,target):
        reg = folder/"registration/result.json"
        gate.check_registered_input(gate.file_digest(folder/"model.json"),reg)
        files.update((reg,folder/"model.json",folder/"result.json"))
    assert read(target/"registration/result.json")["parent_input_sha256"] == gate.file_digest(parent/"model.json")
    assert read(target/"result.json")["status"] == "DIAMETER_REMOTE_CONTACTS_REGISTERED"
    def bind():
        return {str(k.relative_to(ROOT)): gate.file_digest(k) for k in sorted(files)}
    pins = bind()
    old = conic.read_model(parent/"model.json")
    model = conic.read_model(target/"model.json")
    assert model["variables"] == old["variables"] and model["equations"] == old["equations"]
    assert model["blocks"][:len(old["blocks"])] == old["blocks"]
    base = {k:Q(v) for k,v in read(path).items()}
    proof = conic.check_point(old,base)
    base_hash = proof["candidate_sha256"]
    del old,proof
    n = 9
    assert base["flow_D9_mass"] == 1 and base["flow_E8_1_mass"] == 0
    A = full.metric("D9")
    C = traces.trace_forms()[2]["D9"]
    h = [base[f"flow_D9_height_{i}"] for i in range(n)]
    H = [[base[f"flow_D9_square_{min(i,j)}_{max(i,j)}"] for j in range(n)] for i in range(n)]
    E = base["flow_D9_energy"]
    assert E == base["E_D9"] == sum(C[i][j]*H[i][j] for i in range(n) for j in range(n))
    d = 1-E
    Umax = Q(1,11)
    amin = d/Umax
    amax = Q(isqrt(d.numerator*10**28//d.denominator),10**14)
    assert amin < amax < Umax and amax*amax <= d
    tag = "diameter_D9_D9"
    c = full.cell(tag,A,C,A,C,True,("D9","D9"))
    coord = c["coord"]
    start,L = completion(h,H,A,E,"product_with_residual",c)
    radius = {coord(1,i): base[coord(0,i)] for i in range(c["size"]) if i!=1}
    assert all(start[k] == v for k,v in base.items() if k in start and k not in radius)
    a0 = base[coord(1,0)]
    assert all(base[k] == a0*v for k,v in radius.items())
    q,U = decompose(L,C)
    pairs = list(combinations(range(len(q)),2))
    pi0 = [[x*y/(n-1) for y in q] for x in q]
    w0 = [pi0[s][t]/min(q[s],q[t]) for s,t in pairs]
    width = len(pairs)+2
    theta0 = (a0-amin)/(amax-amin)
    orig = np.array([float(x) for x in [*w0,theta0,Q(0)]])
    # A change in symmetric off-diagonal pi_st, with the two diagonal
    # weights reduced to keep both marginals, changes the residual tensor
    # by -d delta(pi_st) (U_s-U_t) tensor (U_s-U_t).
    differences = [[[U[s][i][k]-U[t][i][k] for k in range(n)] for i in range(n)] for s,t in pairs]
    keys = {}
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    key = coord(c["z"][i][j],c["z"][k][l])
                    if key not in keys:
                        keys[key] = (i,j,k,l)
    design = {}
    for key,(i,j,k,l) in keys.items():
        line = np.zeros(width)
        line[:-2] = [-float(d*min(q[s],q[t]))*float(B[i][k])*float(B[j][l])
                     for (s,t),B in zip(pairs,differences,strict=True)]
        design[key] = line
    for key,v in radius.items():
        line = np.zeros(width)
        line[-2] = float((amax-amin)*v)
        design[key] = line
    # Optional trace-zero change in fZ and its transposed gZ. Its full
    # order-101 PSD is tested on the original array like every other cone.
    tr = sum(C[i][i] for i in range(n))
    off = sum(map(sum,C))-tr
    adjustment = {}
    for k in range(n):
        for i in range(n):
            for j in range(n):
                key = coord(c["f"][k],c["z"][i][j])
                v = (1 if k==i else -tr/off)*h[j]/50
                assert key not in adjustment or adjustment[key]==v
                adjustment[key] = v
    for key,v in adjustment.items():
        line = np.zeros(width)
        line[-1] = float(v)
        design[key] = line
    nonlinear = {RADIUS,tag+"_cosh",tag+"_cosh_squared"}
    A_ub,b_ub = [],[]
    def add(line,constant):
        norm = max(np.max(np.abs(line)),abs(constant),1e-30)
        A_ub.append(list(-line/norm)+[1.0])
        b_ub.append(constant/norm)
    for block in model["blocks"]:
        if len(block["entries"])!=1:
            continue
        row = block["entries"][0][0]
        if nonlinear.intersection(row) or not design.keys() & row.keys():
            continue
        line = sum((float(v)*design[k] for k,v in row.items() if k in design),np.zeros(width))
        value = float(conic.value(row,base))
        # Vanishing numerical slopes can arise by scientific identities.
        # All omitted rows are independently replayed before acceptance.
        if np.max(np.abs(line)) < 1e-15 and value >= 0:
            continue
        add(line,value-float(line@orig))
    for s,qi in enumerate(q):
        line = np.zeros(width)
        for k,(u,v) in enumerate(pairs):
            if s in (u,v):
                line[k] = -float(min(q[u],q[v])/qi)
        add(line,1.0)
    out.mkdir()
    report = dict(status="NO_EXACT_D9_RESIDUAL_COMPLETION",original_parent_point=base_hash,
        source_bindings=pins,energy=E,residual_masses=q,proposal_inequalities=len(A_ub),attempts=[],
        accepted_bounds_changed=False)
    unit = np.asarray(A_ub)
    rhs = np.asarray(b_ub)
    seen = set()
    def candidate(pi,a,eps):
        x = (a*Umax-d)/(Umax-a)
        assert 0<x<Umax and x*x <= d
        upper = (d-x*x)/(Umax*Umax-x*x)
        assert upper*Umax+(1-upper)*x == a and upper*Umax**2+(1-upper)*x*x == d
        point = dict(base)
        point.update({k:a*v for k,v in radius.items()})
        point.update({k:base[k]+eps*v for k,v in adjustment.items()})
        change = [(pi[s][t]-pi0[s][t],B) for (s,t),B in zip(pairs,differences,strict=True)
                  if pi[s][t]!=pi0[s][t]]
        for key,(i,j,k,l) in keys.items():
            point[key] -= d*sum(w*B[i][k]*B[j][l] for w,B in change)
        point[tag+"_cosh"] = upper/Umax+(1-upper)/x
        point[RADIUS] = point[tag+"_cosh_squared"] = upper/(Umax**2)+(1-upper)/(x*x)
        return point
    for use_eps in (False,True):
        bounds = [(0,1)]*len(pairs) + [(1e-7,1),(0,1 if use_eps else 0),(None,1)]
        fit = linprog([0.0]*width+[-1.0],A_ub=unit,b_ub=rhs,bounds=bounds,method="highs",
                      options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        stage = dict(trace_zero_adjustment_available=use_eps,proposal_status=int(fit.status),checks=[])
        report["attempts"].append(stage)
        if fit.x is None:
            continue
        stage["proposed_relative_margin"] = float(fit.x[-1])
        for grid in (10**5,10**8,10**12):
            pi = repair_weights(q,pairs,fit.x[:len(pairs)],grid)
            theta = Q(min(grid,max(1,round(fit.x[-3]*grid))),grid)
            eps = Q(min(grid,max(0,round(fit.x[-2]*grid))),grid)
            a = amin+(amax-amin)*theta
            descriptor = (a,eps,tuple(pi[s][t] for s,t in pairs))
            if descriptor in seen:
                continue
            seen.add(descriptor)
            point = candidate(pi,a,eps)
            attempt = dict(rounding_grid=grid,radius_mean=a,trace_zero_parameter=eps)
            stage["checks"].append(attempt)
            bad = [b["name"] for b in model["blocks"] if len(b["entries"])==1
                   and conic.value(b["entries"][0][0],point)<0]
            if bad:
                attempt["negative_scalar_count"] = len(bad)
                attempt["first_negative_scalars"] = bad[:10]
                continue
            try:
                check = conic.check_point(model,point)
            except ValueError as err:
                attempt["first_exact_failure"] = str(err)
                continue
            dst = out/"original_point.exact.json"
            conic.write_json(dst,point)
            saved = {k:Q(v) for k,v in read(dst).items()}
            replay = conic.check_point(model,saved)
            assert replay == check and saved["flow_D9_mass"] == 1 and saved["flow_D9_energy"] == E
            conic.write_json(out/"original_check.json",replay)
            report.update(status="EXACT_ORIGINAL_D9_RESIDUAL_SDP_FEASIBLE",point_sha256=check["candidate_sha256"],
                original_cones=len(check["blocks"]),original_equations=check["equalities_checked"],
                coupling=pi,radius_mean=a,strict_radius=point[RADIUS],trace_zero_parameter=eps)
            break
        if report["status"] == "EXACT_ORIGINAL_D9_RESIDUAL_SDP_FEASIBLE":
            break
    assert bind() == pins
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
