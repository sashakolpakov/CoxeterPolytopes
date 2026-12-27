"""Certify a rational shared-mask mass split under the repaired 9-by-9 angle Gram."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import sys

from check_compact_d9_shared_opening_atoms import AXES, STATES, atom, solve
from solve_compact_distance_lp import ROOT, inherited_lock


def bilinear(x,inverse,y):
    lo=hi=Q(0)
    for a,row in zip(x,inverse,strict=True):
        for c,b in zip(row,y,strict=True):
            small,big=a[0]*b[0],a[1]*b[1]
            if c>=0:
                lo+=c*small
                hi+=c*big
            else:
                lo+=c*big
                hi+=c*small
    return lo,hi


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(200000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.output).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_joint_angles as angles,conic
    base=ROOT/"results/compact_distance_20261223/n9/vinberglinks1sdp/maskglue1"
    receipt=base/"result.json"
    pointfile=base/"original_point.exact.json"
    dependencies=[receipt,pointfile,Path(__file__).resolve(),Path(conic.__file__),Path(angles.__file__),
                  ROOT/"scripts/check_compact_d9_shared_opening_atoms.py",ROOT/"scripts/solve_compact_distance_lp.py",
                  ROOT/"research/global_formulation/compact_d9_shared_opening_atoms.md"]
    def pins():
        return {str(v.relative_to(ROOT)):sha256(v.read_bytes()).hexdigest() for v in dependencies}
    before=pins()
    old=json.loads(receipt.read_bytes())
    assert old["status"]=="EXACT_D9_JOINT_MASK_SCALAR_AND_MARGINAL_REPAIR"
    point={k:Q(x) for k,x in json.loads(pointfile.read_bytes()).items()}
    assert conic.digest_bytes(conic.canonical(point))==old["point_sha256"]
    m=point["flow_D9_wall_6_0_mass"]
    table={(i,j):point[f"law_D9_0_2_right_{i}_{j}"] for i,j in product(range(5),repeat=2)}
    for i,j in table:
        assert table[i,j]==sum(point[f"law_D9_0_2_{s}_{i}_{j}"] for s in STATES)
    g=[[sum(x*y*table[i,j] for i,x in angles.multiply(a,c) for j,y in angles.multiply(b,d))
        for c,d in AXES] for a,b in AXES]
    pivots=conic.psd_pivots(g)
    result=dict(status="D9_TWO_ATOM_DOMINATION_INCONCLUSIVE",point_sha256=old["point_sha256"],
                positive_pivots=sum(x>0 for x in pivots),source_bindings=before,accepted_bounds_changed=False)
    if min(pivots)>0:
        inverse=[solve(g,[Q(i==j) for i in range(9)]) for j in range(9)]
        assert all(inverse[j][i]==inverse[i][j] for i,j in product(range(9),repeat=2))
        assert all(sum(row[k]*inverse[k][j] for k in range(9))==(i==j)
                   for i,row in enumerate(g) for j in range(9))
        a,b=atom(4),atom(5)
        A,B,C=bilinear(a,inverse,a),bilinear(b,inverse,b),bilinear(a,inverse,b)
        # Rationally enlarge the three algebraic intervals for a short certificate.
        scale=10**10
        def outward(pair):
            return (Q(pair[0].numerator*scale//pair[0].denominator,scale),
                    -Q((-pair[1].numerator*scale)//pair[1].denominator,scale))
        A,B,C=map(outward,(A,B,C))
        c_sq=max(C[0]**2,C[1]**2)
        result.update(inverse_quadratic_A=A,inverse_quadratic_B=B,inverse_cross_C=C,required_mass=m)
        certified=[]
        for k in range(1025):
            p=m*k/1024
            q=m-p
            l,r=1-p*A[1],1-q*B[1]
            if min(l,r)<0:
                continue
            det=l*r-p*q*c_sq
            if det>=0:
                certified.append((det,p,q,l,r))
        if certified:
            det,p,q,l,r=max(certified)
            result.update(status="EXACT_D9_TWO_ATOM_PSD_DOMINATION",
                          label_four_mass=p,label_five_mass=q,
                          first_diagonal_lower=l,second_diagonal_lower=r,
                          determinant_lower=det,grid_feasible_splits=len(certified))
    assert before==pins()
    conic.write_json(out,result)
    print(result["status"],"positive original pivots",result["positive_pivots"],flush=True)


if __name__=="__main__":
    main()
