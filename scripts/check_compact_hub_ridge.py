"""Sharp normal displacements on a seven-dimensional Coxeter ridge at D9."""
from argparse import ArgumentParser
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def verify():
    from flint import arb as R, fmpq
    def root(x):
        return R(x).sqrt()
    rt=root(2)
    def cos(k):
        return R.cos_pi_fmpq(fmpq(1,k))
    def rest(x):
        return root(1-x*x)
    a,b=R(".707"),R(".809")
    rows=[(14*a+7,R(".5")),(12*a,R(6)/7),(7+2*a,R(6)/7),
          (7*a+1,R(13)/14),(7*(a+R(".5"))+7,R(".75")),
          (14*b+2,R(5)/7),(14*b+6,R(3)/7),(14*b+R("4.5"),R(19)/28),
          (14*b+7*a,R(".5")),(7*(b+R(".5")),b*b+R(".25"))]
    assert all(p*p>14*R("5.77")**2*(1-c) for p,c in rows)
    assert (14*R("1.10")+1)/root(8)>R("5.77")
    assert (root(14*R(".9")**2+2*R(".9")-R(".5"))-R(".719"))/(root(14)*R(".9"))>R(".84")
    result={}
    for m in (12,11):
        g=cos(m)
        h=root(4*g*g+4*g+R(".5"))
        a=(1-4*(1-g*g))/((1+g)/2)
        assert 0<a<1-2*(1-g)
        B=root(1-a)/(root(5)-root(a))
        sigma=root(2*(1-g))
        V=root(h*h+sigma*sigma)
        z=(h-sigma*B)/V
        def upper(c):
            assert 0<c<z<1
            return z*c+rest(z)*rest(c)
        hub=upper((4*g+3)/(root(14)*V))
        leaf=upper((4*g+3)/(3*rt*V))
        ch=(1+hub*hub)/(1-hub*hub)
        t=(2*g+1)/(rt*h)
        def height(v):
            return root(14*v*v+2*v-R(".5"))
        def contact(v):
            return (t*height(v)-(2*v+1)/rt)/rest(t)
        def bound(v,y):
            # subtract a multiple of F(n7) by adding y*n7 to spatial vector
            H=height(v)
            k=((2*v+1)*(2*g+1)+4*v*(g+1))/(2*V)
            norm2=H*H+1+y*y-2*y*v
            assert z*z*norm2>k*k
            return H-z*k-rest(z)*root(norm2-k*k)
        if m==11:
            assert z>R(".9556") and hub<R(".8394") and leaf<R(".7839") and ch<R("5.77")
        else:
            assert z>R(".9621") and hub<R(".8266") and leaf<R(".7693") and ch<R("5.32")
        assert rest(z)/2<R(".15") and t<R(".730")
        d=contact(cos(5))
        assert cos(4)<d<cos(5)
        y=R(10)/11
        lower1=bound(R(1),y)
        lower2=bound(R("1.07"),y)
        assert lower1>R(".371")>rest(1/R("1.07"))
        assert lower2>R(".421")>rest(y)
        result[str(m)]=dict(normal_bound=str(B),projection_floor=str(z),hub_upper=str(hub),
                            leaf_upper=str(leaf),hub_cosh_upper=str(ch),first_contact=str(d),
                            dotted_lower=[str(lower1),str(lower2)])
    return result


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out=parser.parse_args().out.resolve()
    assert not out.exists() and out.parent==ROOT/"results"
    from research.global_formulation import conic,solver_gate as gate
    from flint import ctx
    ctx.prec=192
    record=verify()
    inputs=[Path(__file__).resolve(),ROOT/"scripts/check_compact_fork_pair.py"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in
                  ("compact_hub_ridge.md","compact_high_second_hub.md","compact_fork_pair.md",
                   "compact_second_pair.md","compact_hub_circuit.md","compact_d9_second_bond_gap.md",
                   "compact_surviving_openings.md","compact_d9_opening_rows.md"))
    conic.write_json(out,dict(status="EXACT_HUB_RIDGE_CHECK",checks=record,second_finite_max_order=10,
        scientific_model_changed=False,accepted_bounds_changed=False,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in inputs}))
    print(record,flush=True)


if __name__=="__main__":
    main()
