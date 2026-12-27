"""Exact 256-corner pricing of all eight E8 speed means and 28 cross moments."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock
from price_compact_pure_e8_adjacent import BASE,SOURCE,point_input


OUT=ROOT/"results/compact_e8_boolean_speeds_20261226.json"
NOTE=ROOT/"research/global_formulation/compact_e8_boolean_speeds.md"
PAIRS=tuple(combinations(range(8),2))
DEGREES=((),*[(i,) for i in range(8)],*PAIRS)


def lift_form(indices,speed,conic):
    m={"N_E8":Q(1)}
    if not indices:
        return m
    i=indices[0]
    l,u=speed[i]
    if len(indices)==1:
        return conic.times(1/(u-l),conic.plus({f"T_E8_{i}":Q(1)},conic.times(-l,m)))
    j=indices[1]
    a,b=speed[j]
    return conic.times(1/((u-l)*(b-a)),conic.plus({f"time_product_E8_{i}_{j}":Q(1)},
           {f"T_E8_{i}":-a,f"T_E8_{j}":-l},conic.times(l*a,m)))


def features(bits):
    return [1,*bits,*[bits[i]*bits[j] for i,j in PAIRS]]


def verify_rounding(corners,columns):
    y=[Q(i+2,11) for i in range(8)]
    weights=[]
    for bits in corners:
        w=Q(1)
        for z,p in zip(bits,y):
            w*=p if z else 1-p
        weights.append(w)
    assert [sum(w*c[i] for w,c in zip(weights,columns)) for i in range(37)]==features(y)


def rational_primal(indices,columns,b):
    from flint import fmpq,fmpq_mat
    # The exact equation with one row per moment also handles degenerate floating bases.
    if not indices or len(indices)>37:
        return None
    A=fmpq_mat([[columns[i][j] for i in indices] for j in range(37)])
    rhs=fmpq_mat([[fmpq(v.numerator,v.denominator)] for v in b])
    gram=A.transpose()*A
    if not gram.det():
        return None
    weights=gram.inv()*A.transpose()*rhs
    if A*weights!=rhs or any(weights[i,0]<0 for i in range(len(indices))):
        return None
    out={idx:Q(str(weights[i,0])) for i,idx in enumerate(indices) if weights[i,0]}
    assert 0<len(out)<=37
    assert [sum(v*columns[idx][j] for idx,v in out.items()) for j in range(37)]==b
    return out


def certify_direction(q,columns,b,forms,point,conic):
    values=[sum(v for f,v in zip(col,q) if f) for col in columns]
    correction=max(Q(0),-min(values))
    q=[q[0]+correction,*q[1:]]
    values=[v+correction for v in values]
    slack=sum(x*v for x,v in zip(b,q))
    if slack>=0:
        return None
    row=conic.plus(*(conic.times(v,f) for v,f in zip(q,forms) if v))
    assert conic.value(row,point)==slack
    assert min(values)>=0 and len(values)==256
    return dict(polynomial_coefficients=q,minimum_of_all_256_corner_prices=min(values),
                zero_price_corners=[i for i,x in enumerate(values) if not x],
                maximum_corner_price=max(values),coefficient_rounding_correction=correction,
                necessary_original_row=row,exact_point_slack=slack)


def solve(columns,b,forms,point,conic):
    import numpy as np
    from scipy.optimize import linprog
    from threadpoolctl import threadpool_limits
    A=np.array(columns,dtype=float).T
    rhs=np.array([float(v) for v in b])
    opts=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10)
    with threadpool_limits(limits=1):
        for obj in (np.zeros(256),np.cos(np.arange(256)*1.7)):
            fit=linprog(obj,A_eq=A,b_eq=rhs,bounds=(0,None),method="highs-ds",options=opts)
            if not fit.success:
                break
            for tol in (1e-13,1e-15,0):
                masses=rational_primal([j for j,w in enumerate(fit.x) if w>tol],columns,b)
                if masses is not None:
                    return "EXACT_E8_EIGHT_SPEED_BOOLEAN_LIFT",dict(atom_masses=masses)
        dual=linprog(rhs,A_ub=-A.T,b_ub=np.zeros(256),bounds=(-1,1),method="highs-ds",options=opts)
    if dual.success:
        for grid in (1,2,3,4,6,12,24,120,4096,10**10):
            witness=certify_direction([Q(round(float(x)*grid),grid) for x in dual.x],columns,b,forms,point,conic)
            if witness:
                return "EXACT_E8_EIGHT_SPEED_BOOLEAN_SEPARATION",witness
    return "E8_EIGHT_SPEED_BOOLEAN_PRICING_UNRESOLVED",{}


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=OUT)
    out=(ROOT/parser.parse_args().out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_half_edge_support import support
    point,job,reg=point_input(conic,gate)
    W=support()
    half=[W["E8",i] for i in range(8)]
    speed=[tuple(2*w/(1+w*w) for w in ends) for ends in half]
    assert all(0<=l<u<=1 for l,u in speed)
    forms=[lift_form(idx,speed,conic) for idx in DEGREES]
    b=[conic.value(f,point) for f in forms]
    assert b[0]==1
    corners=list(product((0,1),repeat=8))
    columns=[features(z) for z in corners]
    assert len(columns)==256 and len(forms)==len(set(DEGREES))==37
    verify_rounding(corners,columns)
    violations=[]
    for i,j in PAIRS:
        h=b[DEGREES.index((i,j))]
        xs,ys=b[1+i],b[1+j]
        parts=[h,xs-h,ys-h,1-xs-ys+h]
        if min(parts)<0:
            violations.append(dict(axes=[i,j],four_pair_cell_masses=parts))
    status,proof=solve(columns,b,forms,point,conic)
    if "atom_masses" in proof:
        assert not violations
        proof["corner_order"]="lexicographic bits, axis zero is the most significant bit"
    files=[Path(__file__).resolve(),NOTE,ROOT/"scripts/price_compact_pure_e8_adjacent.py",
           ROOT/"research/global_formulation/compact_half_edge_support.py",
           ROOT/"research/global_formulation/compact_half_edge_support.md",BASE/"registration/result.json",
           BASE/"result.json",SOURCE/"result.json",SOURCE/"original_point.exact.json"]
    conic.write_json(out,dict(status=status,certificate=proof,old_pair_cell_violations=violations,
           half_speed_ranges=half,speed_ranges=speed,moment_order=DEGREES,normalized_moments=b,
           original_model_sha256=reg["model_sha256"],point_sha256=job["original_point_sha256"],
           source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in files},
           accepted_bounds_changed=False,scientific_model_changed=False))
    print(status,"negative pair tables",len(violations),"certificate support",len(proof.get("atom_masses",{})),
          "slack",proof.get("exact_point_slack"),flush=True)


if __name__=="__main__":
    main()
