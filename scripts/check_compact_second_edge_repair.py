"""Which frozen observations of the second D9 edge already prevent any dominated physical law?"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
import os
import sys

from check_compact_common_face_covariance import ROOT, inherited_lock, read


BASE = ROOT/"results/compact_distance_20261223/n9/endpointSupport1sdp"
DOMINANCE = ROOT/"results/compact_d9_edge_axial_dominance_20261226.json"
OBS = ("N_D9", "W_D9_1", "T_D9_1", "Y_D9_1", "time_product_D9_1_1", "angle_third_D9_1")
# Numerators after multiplication by D=(1+w^2)^2.
FUNCTIONS = ((1,0,2,0,1), (0,1,0,2,0,1), (0,2,0,2), (0,0,1,0,1), (0,0,4), (0,0,0,1))


def restricted_coefficients(p, a, b, degree=6):
    # The kth Bernstein coefficient of p(a+(b-a)y).
    monomial = [sum(Q(c)*comb(i,j)*a**(i-j)*(b-a)**j for i,c in enumerate(p) if i >= j)
                for j in range(degree+1)]
    return [sum(monomial[j]*Q(comb(k,j),comb(degree,j)) for j in range(k+1)) for k in range(degree+1)]


def polynomial_product(p,q):
    values = [Q(0)]*(len(p)+len(q)-1)
    for i,c in enumerate(p):
        for j,d in enumerate(q):
            values[i+j] += c*d
    return values


def minorant(slices, reference, labels, np, linprog):
    # The candidate is verified on entire closed intervals using actual rational coefficients.
    idx=[0,*labels]
    A = [[a[i] for i in idx] for a, _ in slices]
    rhs = [r for _, r in slices]
    answer=linprog(-np.array([float(reference[i]) for i in idx]),
                   A_ub=np.array(A,float), b_ub=np.array(rhs,float), bounds=[(-50000,50000)]*len(idx),
                   method="highs")
    if not answer.success:
        return None
    coeff=[Q(round(float(v)*10**8),10**8) for v in answer.x]
    # Correct the constant by the largest interval coefficient discrepancy divided
    # by D's positive Bernstein coefficient at that same location.
    correction=max([Q(0),*((sum(v*c for v,c in zip(row,coeff))-r)/row[0] for row,r in zip(A,rhs))])
    coeff[0] -= correction
    assert all(row[0]>=1 and sum(v*c for v,c in zip(row,coeff))<=r for row,r in zip(A,rhs))
    return dict(lower=sum(a*reference[i] for i,a in zip(idx,coeff)),
                minorant={OBS[i]:a for i,a in zip(idx,coeff) if a})


def slices(lo,hi,cut=None,square=False):
    ends=[lo,hi] if cut is None else [lo,cut,hi]
    out=[]
    for a,b in zip(ends,ends[1:]):
        if a==b:
            continue
        if square:
            # (w-lo)^2 <= (x-lo)^2 since x>=w>=lo, independently of E[w].
            obs=(lo**2,-2*lo,1)
        else:
            obs=(-cut,1) if a>=cut else (0,)
        poly=polynomial_product(FUNCTIONS[0],obs)
        for n in range(6):
            u,v=a+(b-a)*n/6,a+(b-a)*(n+1)/6
            col=[restricted_coefficients(f,u,v) for f in (*FUNCTIONS,poly)]
            out.extend((row[:-1],row[-1]) for row in zip(*col,strict=True))
    return out


def frozen_equations(model,point,conic):
    from sympy import Matrix
    wanted=OBS[1:]
    fixed=list(model["metadata"]["equality_labels"])
    rows=[]
    for label,row in zip(fixed,model["equations"],strict=True):
        if row.keys().isdisjoint(wanted):
            continue
        assert conic.value(row,point)==0
        coeff=[row.get(k,0) for k in wanted]
        rows.append((len(row),label,coeff,row))
    rows.sort(key=lambda item:(item[0],item[1]))
    independent=[]
    basis=[]
    rank=0
    for length,label,coeff,row in rows:
        test=Matrix(basis+[coeff]).rank()
        if test>rank:
            independent.append(dict(label=label,coefficients=row))
            basis.append(coeff)
            rank=test
    kernel=Matrix(basis).nullspace() if basis else Matrix.eye(len(wanted)).columnspace()
    kernel=[[Q(x) for x in vector] for vector in kernel]
    pinned=[name for j,name in enumerate(wanted) if all(vector[j]==0 for vector in kernel)]
    return dict(variables=wanted, equalities_touching_section=len(rows), rank=rank,
                independent_original_equations=independent, exact_kernel=kernel,
                forced_if_all_other_variables_fixed=pinned)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    import numpy as np
    from scipy.optimize import linprog
    from flint import ctx
    from check_compact_d9_axial_atom_support import ball,outside
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_half_edge_support import support
    from research.global_formulation.compact_nine_traces import trace_forms
    from argparse import ArgumentParser
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    ctx.prec=256
    seed=BASE/"boundedAxis1"
    rc,raw=read(seed/"result.json"),read(seed/"original_point.exact.json")
    digest=gate.file_digest(BASE/"model.json")
    assert rc["model_sha256"]==digest and conic.digest_bytes(conic.canonical(raw))==rc["point_sha256"]
    point={k:Q(v) for k,v in raw.items()}
    del raw
    C=trace_forms()[2]["D9"]
    assert C[1][1]==4 and point["N_D9"]==1
    mean=sum(C[1][i]*point[f"flow_D9_height_{i}"] for i in range(9))/2
    second=sum(C[1][i]*C[1][j]*point[f"flow_D9_square_{min(i,j)}_{max(i,j)}"]
               for i in range(9) for j in range(9))/4
    reference=[point[name] for name in OBS]
    prior=read(DOMINANCE)["axes"]["1"]
    cut=Q(prior["stop_loss_cut"])
    lo,hi=support()["D9",1]
    assert lo<cut<hi and lo<mean<1 and second>=mean**2
    tests=[("square_above_floor",slices(lo,hi,square=True),second-2*lo*mean+lo**2)]
    for s in (cut,mean,(mean+cut)/2):
        cap=(mean-s+outside(ball(second-2*s*mean+s*s).sqrt(),True))/2
        tests.append(("stoploss_"+str(s),slices(lo,hi,s),min(cap,(mean-lo)*(1-s)/(1-lo))))
    certificates=[]
    minimal=[]
    for n in range(1,6):
        for ids in combinations(range(1,6),n):
            if any(set(previous).issubset(ids) for previous in minimal):
                continue
            for kind,segments,upper in tests:
                pr=minorant(segments,reference,ids,np,linprog)
                if pr and pr["lower"]>upper:
                    minimal.append(ids)
                    certificates.append(dict(fixed=[OBS[i] for i in ids],comparison=kind,
                                             axial_upper=upper, gap=pr["lower"]-upper,**pr))
                    break
    model=conic.read_model(BASE/"model.json")
    frozen=frozen_equations(model,point,conic)
    tested=set(frozen["forced_if_all_other_variables_fixed"])
    impossible=any(set(case["fixed"])<=tested for case in certificates)
    sources=[Path(__file__).resolve(),DOMINANCE,seed/"result.json",seed/"original_point.exact.json",
             BASE/"model.json",ROOT/"research/global_formulation/compact_half_edge_support.md",
             ROOT/"research/global_formulation/compact_half_edge_support.py",
             ROOT/"research/global_formulation/compact_d9_edge_axial_dominance.md",
             ROOT/"research/global_formulation/compact_nine_traces.py"]
    conic.write_json(out,dict(status="EXACT_D9_SECOND_EDGE_MARGINAL_REPAIR_DEPENDENCIES",
        parent_model_sha256=digest,point_sha256=rc["point_sha256"],half_edge_support=[lo,hi],
        axial_mean=mean,axial_second=second,equalities=frozen, minimal_separating_subsets_found=certificates,
        all_five_local_changes_at_fixed_outside_excluded=impossible,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources},accepted_bounds_changed=False))
    print("Forced coordinates",frozen["forced_if_all_other_variables_fixed"],
          "separating subsets",[c["fixed"] for c in certificates],"local repair excluded",impossible,flush=True)


if __name__=="__main__":
    main()
