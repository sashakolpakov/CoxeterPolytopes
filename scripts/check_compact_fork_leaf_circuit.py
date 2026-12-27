"""Verify the fork-leaf circuit at a D9 diameter end using directed real balls."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def verify(C):
    from flint import arb as R, fmpq
    def cos(k):
        return R.cos_pi_fmpq(fmpq(1,k))
    def root(x):
        return R(x).sqrt()
    def bounds(x):
        assert x.is_finite()
        return str(x)
    def reciprocal_contact(A):
        return A/(2*(A*A-R(1)/8)).sqrt()
    def height(A,M):
        return ((A*A-1).sqrt()-M)/A

    t0,t1 = R(".714"),R(".720")
    a0,a1 = 2*cos(4)+R(1)/2,R("2.54")
    assert 2*Q(51,50)+Q(1,2)==Q(254,100)
    assert root(79)/root(128)<R(".786") and root(49)/root(128)>R(".618")
    assert a1*(R(".786")-R(".707"))/R(".618")<R(".5")
    assert reciprocal_contact(a1)>t0 and reciprocal_contact(a0)<t1
    w=((a1-1/root(8))/(a1+1/root(8))).sqrt()
    top=(1+root(2))*w/3
    assert top<R(".70")
    length=R(149)/51
    assert (Q(149,51)-1)/(Q(149,51)+1)==Q(7,10)**2
    assert C[7][7]==C[8][8]==Q(9,2)
    assert C[1][7]==C[1][8]==2
    table={}
    for j in (7,8):
        for i,k in enumerate([*range(7),15-j],1):
            B=C[k][k]-C[k][j]**2/C[j][j]
            assert B==Q(2*i*(9-i),9)
            assert B>=4 or i in (1,2,7,8)
            assert B>=2 or i in (1,8)
            assert R(16)/9*cos(5)**2>1
            if B>=4:
                continue
            mixed=R(fmpq(C[j][k].numerator,C[j][k].denominator))
            cost=R(fmpq(B.numerator,B.denominator))
            a=cos(8 if i==1 else 4)
            ch=(R(9)/2*a+mixed/2)/(3/root(2))/(1-cost/4).sqrt()
            assert ch>length
            table[f"leaf{j+1}_position{i}"]=bounds(ch)
    assert 3*(R(9)/4+1/root(2))/(3/root(2))>length
    def d(a,t,simple):
        z=(a+simple)/root(2)
        h=(R(9)/2*a*a+simple*(a+R(1)/2)-1).sqrt()
        return (t*h-z)/(1-t*t).sqrt()
    gaps={}
    for k in (5,7):
        x,y=d(cos(k),t0,1),d(cos(k),t1,1)
        assert x>0 and y<cos(3)
        gaps[f"simple_{k}"]=[bounds(x),bounds(y)]
    x,y=d(cos(5),t0,0),d(cos(5),t1,0)
    assert x>cos(3) and y<cos(4)
    gaps["pure_5"]=[bounds(x),bounds(y)]
    x,y=d(R(1),t0,0),d(R("1.05"),t1,0)
    assert x>cos(4) and y<1
    gaps["pure_near_disjoint"]=[bounds(x),bounds(y)]
    floors=[height(3*cos(7)/root(2),((1-cos(7)**2)/5).sqrt()),
            height(3*R("1.05")/root(2),R(".42")),height(3/root(2),1/root(10))]
    assert all(x>R(".70") for x in floors)
    return dict(second_forces_upper=bounds(top),simple_cosh_floors=table,first_closer_contacts=gaps,
                pure_height_floors=list(map(bounds,floors)),tested_both_leaves=True)


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out=parser.parse_args().out.resolve()
    assert not out.exists() and out.parent==ROOT/"results"
    from research.global_formulation import compact_axis_residual_budget as budget,conic,solver_gate as gate
    from flint import ctx
    ctx.prec=192
    record=verify(budget.diagram_metric("D",9))
    inputs=[Path(__file__).resolve(),Path(budget.__file__),ROOT/"scripts/check_compact_axis_residual_budget.py"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in
                  ("compact_fork_leaf_circuit.md","compact_hub_circuit.md","compact_d9_opening_rows.md",
                   "compact_d9_second_bond_gap.md","compact_d9_second_disjoint_gap.md",
                   "compact_surviving_openings.md","compact_distances.py","data.py"))
    conic.write_json(out,dict(status="EXACT_D9_FORK_LEAF_CIRCUIT_CHECK",checks=record,
        fork_contact_excluded_through=Q(51,50),scientific_model_changed=False,accepted_bounds_changed=False,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in inputs}))
    print(record,flush=True)


if __name__=="__main__":
    main()
