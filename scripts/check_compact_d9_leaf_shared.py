"""Strict inequalities and parameter transfer for the two pure leaves near .64."""
from argparse import ArgumentParser
import json
import os
from pathlib import Path

from check_compact_wall_scope import ROOT,digest
from solve_compact_distance_lp import inherited_lock


def verify():
    from flint import arb as R, ctx, fmpq
    from fractions import Fraction as Q
    ctx.prec=192
    def q(x):
        v=Q(x)
        return R(fmpq(v.numerator,v.denominator))
    def c(i):
        return R.cos_pi_fmpq(fmpq(1,i))
    rt=R(2).sqrt()
    half=q(".5")
    def C(L,b,z):
        return L*(q(".1475").sqrt()+q(".12").sqrt())+q(".3")*(
            L*L/4+(L/(2*rt)-b)**2+z*z).sqrt()
    assert C(R(1),0,0)<q(".915")
    assert q("6.60")*(1-q("1.0114")*q(".915")-q(".00046"))>q(".42")
    assert q("6.71")/8<q(".839") and q("6.71")*q("1.011075")/8-q(".375")>q(".473")
    assert q("6.71")*q(".00046")/8<q(".0004") and 3/(2*rt)>q("1.06")
    assert q("7.232")**2>q("7.30")**2-1
    t,p=q(".895"),q(".79")
    L=C(q("7.232")-t*q(".473"),t*q("1.06"),q(".5004"))
    U=C(p*q("7.232")-q(".473"),q("1.06"),q(".3954"))
    assert L<q("6.097") and U<q("4.660")
    assert q("7.30")-t*q(".839")-L>(1-t*t).sqrt()
    assert p*q("7.30")-q(".839")-U>q(".42")*(1-p*p).sqrt()
    hi=q("1.45")
    assert q(".9")*(hi*q(".9")-q("1.026")*(q(".19")/q(".75")).sqrt()/2)<1
    assert 1/(hi*q(".90"))>q(".766")
    assert q("1.526")*q(".9")-q(".864")<q(".51")
    for j in [1,2,3,5]:
        assert q(".51")*((1-q(j*(8-j))/16)/q(".19")).sqrt()<q("1.187")*(8-j)/8
    assert (q(".25")/(1-q(".766")**2)).sqrt()>q(".77")
    assert (q(".25")/q(".19")).sqrt()<q("1.148")<q(7)/6
    assert 7/(6*rt)>(q(".125")/q(".19")).sqrt()
    bounds=[]
    for m in (3,4,5,6):
        A=4*c(m)/3+q(7)/12
        tau=(1-q(".5625")/A**2).sqrt()
        low=A*(q("1.485")*tau-q(".87"))-q("1.213")/8
        high=A*(q("1.526")*tau-q(".864"))-q("1.187")/8
        bounds.append([m,str(tau),str(low),str(high)])
        if m==3:
            assert q(".24")<low<high<q(".31")
        elif m==4:
            assert q(".870")<tau<q(".872") and A<q("1.527")
        elif m==5:
            assert q(".891")<tau<q(".894") and q(".59")<low<high<q(".70")
        else:
            assert tau>q(".90")
    assert 1/(hi*q(".872"))>p and hi*q(".872")**2<1+7/(16*q("1.527")**2)
    for m,b in ((1/rt,0),(half,q(7)/16)):
        D=hi*hi-1
        assert 1-D*(1-b-m*m)/(half**2+hi*m+m*m+D*(1-b))>t*t
    w=q("2.22").union(q("2.31"))
    A=(1+w/2).sqrt()
    g=w*q("1.56").union(q("1.565"))/2-A*q(".864").union(q(".87"))
    assert q(".44")<g<q(".57")
    assert 1/(q("1.56")**3*q("2.02215"))<q(".14")
    assert A*q(".75")*q("6.71")*q(".14")/6<q(".18")
    assert (8*A/(9+16*w).sqrt()+(21+(9+16*w).sqrt())/(4*A))/32<q(".22")
    def gap(s):
        return (2*s*s+s).sqrt()/2-(21+(9+16*s).sqrt())*(1+s/2).sqrt()/32-half
    lo,hi=q("2.25"),q("2.26")
    assert gap(lo)<0<gap(hi)
    ylo,yhi=(lo/(1+2*lo)).sqrt(),(hi/(1+2*hi)).sqrt()
    assert 10469<16384*q(".639")<16384*ylo<16384*yhi<16384*q(".641")<10503
    # The two simple leaf contacts contribute rho = (7/2+7/2)/14.
    hub=1/(q(".75")*(1+lo.union(hi)/2).sqrt()+half)
    assert 10250<16384*hub<10300
    return dict(distinct_tip_bounds=bounds,root_gap_signs=[str(gap(lo)),str(gap(hi))],
                hub_parameter=str(hub),leaf_parameter=[str(ylo),str(yhi)],
                dyadic_outer_leaf=[10469,10503],dyadic_outer_hub=[10250,10300])


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog")
    inherited_lock()
    p=ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    out=p.parse_args().out.resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    folder=ROOT/"research/global_formulation"
    src=[Path(__file__).resolve(),folder/"compact_d9_leaf_shared.md",folder/"compact_d9_pure_leaf_chord.md",
         folder/"compact_walls/metric.hpp",folder/"compact_walls/wall.hpp",
         ROOT/"results/compact_nine_prism_20261227/result.json"]
    pins={str(k.relative_to(ROOT)):digest(k) for k in src}
    data=verify()
    assert all(digest(ROOT/k)==v for k,v in pins.items())
    with out.open("x") as f:
        json.dump(dict(status="D9_SHARED_LEAF_ARITHMETIC",source_sha256=pins,
                       independent_author_review="pending",accepted_bounds_changed=False,**data),f,indent=2)
    print(data,flush=True)

if __name__=="__main__":
    main()
