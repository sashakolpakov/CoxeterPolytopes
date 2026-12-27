"""Verify both short leaves at a D9 end for second half-edge time up to .917."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def high_axis(C):
    """Endpoint comparisons for all retained leaf and hub extensions."""
    from flint import arb as R, fmpq
    rt=R(2).sqrt()
    def cos(k):
        return R.cos_pi_fmpq(fmpq(1,k))
    def ch(x):
        return (1+x*x)/(1-x*x)
    def floor(A,M):
        return ((A*A-1).sqrt()-M)/A
    def leaf(A):
        return 3*A/rt
    def u(x):
        return (1-x*x).sqrt()
    x,y,z=R(".917"),R(".8275"),R(".79")
    assert all(C[i][j]==2*(1+min(i,j)) for i in range(7) for j in range(7))
    assert all(C[i][j]==i+1 for i in range(7) for j in (7,8))
    assert (rt*x+R(5).sqrt()*u(x))/R(7).sqrt()<y and ch(y)<R("5.35")
    assert (rt*x+R(7).sqrt()*u(x))/3<z and ch(z)<R("4.33")
    assert u(x)<R(".399") and cos(5)>R(".809") and cos(7)>R(".9")
    assert u(cos(5))/R(5).sqrt()<R(".263") and u(cos(7))/R(5).sqrt()<R(".202")
    assert R("4.5")/rt+R("3.5")>6 and R("4.5")*cos(5)+1>R("4.33")
    assert rt*(R("2.25")+R("3.5")/rt)>6 and rt*(R("4.5")/rt+1/rt)>R("4.33")
    def mixed(a,v):
        return (R("4.5")*a+v)*rt/R(5).sqrt()
    assert floor(leaf(R("1.4")),R(".42"))>z
    assert mixed(R("1.42"),R(".5"))>R("4.33") and mixed(R("1.14"),R("1.75"))>R("4.33")
    a,b=R(".707"),R(".809")
    table=[(14*a+7,R(".5")),(12*a,R(6)/7),(7+2*a,R(6)/7),
           (7*a+1,R(13)/14),(7*(a+R(".5"))+7,R(".75")),
           (14*b+2,R(5)/7),(14*b+6,R(3)/7),(14*b+R("4.5"),R(19)/28),
           (14*b+7*a,R(".5")),(7*(b+R(".5")),b*b+R(".25"))]
    for p,c in table:
        assert p*p>14*R("5.35")**2*(1-c),(p,c)
    assert ((R("4.5")*R(".9")**2-1).sqrt()-R(".202"))/(R("3.5").sqrt()*R(".9"))>R(".84")
    assert cos(5)**2>R(".654") and R("4.5")*cos(5)**2-1<R("1.946")
    assert R("1.946")*R("4.5")>R(".654")*R("3.5")**2
    for p,q,c,top in [(0,-1,0,R("1.4")),(1,R("-.5"),R(".5"),R("1.42")),
                      (R("3.5"),R(".125"),R("2.25"),R("1.14"))]:
        for v in (0,top):
            assert R("1.946")*(R("4.5")*v*v+p*v+q)<R(".654")*(R("3.5")*v+c)**2
    for g,M,A in [(b,R(".263"),R("3.96")),(R(1),R(".42"),R("4.67"))]:
        assert floor(R(14).sqrt()*g,M)>R(".84")
        assert (14*g+R("3.5"))/R(14).sqrt()>A
        assert (1-R(".75")/(A*A)).sqrt()-(M+u(x)/2)/A>R(".84")
    def h(g):
        return (14*g*g+2*g-R(".5")).sqrt()
    assert h(b)-x*(2*b+R(".5"))-R(".399")*(9*b*b+R(".25")).sqrt()>R(".27")
    assert R(14).sqrt()>2*x+3*R(".399")
    low=R(".8262")
    assert ch(low)<15/R(8).sqrt() and R("5.35")*R(8).sqrt()<14*R("1.015")+1
    assert 1-x*x-(R(7).sqrt()*low-rt*x)**2/5<R(".0011")
    assert (R(7).sqrt()*y+R(".0022").sqrt())/3<R(".746") and ch(R(".746"))<R("3.512")
    v=R("1.124")
    assert mixed(v,R(".5"))>R("3.512") and mixed(R(".846"),R("1.75"))>R("3.512")
    assert 14*v*v>8
    for g in (R(1),R("1.015")):
        assert (14*g*g+2*g-R("2.5"))*v*v-(6*g+1)*v-8*g*g-2*g<0
    assert h(R("1.015"))<4 and R("4.5").sqrt()*h(R(1))>7*R("1.015")+R(".5")
    assert floor(leaf(R("1.22")),R(".42"))>R(".746")
    for v,top in ((R(1),R(0)),(R("1.22"),R(".5"))):
        assert 4*(R("4.5")*v*v-1).sqrt()-R("7.5")*v<top
    assert R("1.22")**2-1<R(".5")
    return dict(hub_rows=len(table),height_upper_exclusive="917/1000")


def second_pair():
    from flint import arb as R
    rt=R(2).sqrt()
    def rest(x):
        return (1-x*x).sqrt()
    def angular(C):
        return (R(79).sqrt()*(C*C-1).sqrt()-8*C)/7
    u=R(".917")
    C=R("11.571")
    assert (1+u*u)/(1-u*u)<C and angular(C)<rt
    C=R("6.1")
    assert (C*C-1).sqrt()-u*C>R(".42") and angular(C)<1/rt
    A,b=R("6.74"),7*R(".809")
    assert 15*A*A-16*b*A-b*b-R(79)/2<0
    p,v=R("6.4397"),R(".912")
    assert (A*A-R(".5")).sqrt()-R(".263")>p>A*v+rest(v)/rt
    assert (p-A*u)*rt>R(".365") and rest(v)<R(".411")
    assert 1-v*v-R(".365")**2<R(".188")**2 and rt*u<R("1.297")
    assert R("1.708")+2*R(".188")<R(".79")*R(7).sqrt()
    assert R("1.708")+R(6).sqrt()*R(".188")<R(".74")*3
    g,s,h=R(".970"),R(22)/91,R("2.85")
    assert 1-s*s/2>g and 4*g*g+4*g+R(".5")>h*h
    def first(J):
        return J/(2*J*J-1).sqrt()
    assert first(R(3))>R(".727") and first(2*g+1)<R(".730")
    z=R(".963")
    assert 1-(R("1.619")/h+1/(2*h*h))*s*s>z
    assert rest(z)/2<R(".135")
    for k,c,cap in [(7,R(".643"),R(".826")),(9,R(".567"),R(".79"))]:
        assert (4*g+3)**2<c*c*k*(8*g*g+4*g+5)
        assert z*c+rest(z)*rest(c)<cap
    def hub(a):
        return (14*a*a+2*a-R(".5")).sqrt()
    a,b=R(".809"),R(".810")
    assert R(".727")*hub(a)-(2*b+1)/rt>R(".6")*rest(R(".727"))
    assert R(".730")*hub(b)-(2*a+1)/rt<R(".8")*rest(R(".730"))
    assert R(".202")+R(".730")/rt<R(".719")
    assert hub(R(".9"))-R(".719")>R(".83")*R(14).sqrt()*R(".9")
    return dict(first_pair_contacts=["0","1/2"],second_finite_max_order=12)


def verify(C):
    from flint import arb as R, fmpq
    def cos(k):
        return R.cos_pi_fmpq(fmpq(1,k))
    def root(x):
        return R(x).sqrt()
    def half(ch):
        return ((ch-1)/(ch+1)).sqrt()
    rt=root(2)
    l,m,u=map(R,(".869",".910",".917"))
    def t(w):
        return (1+w*w)/(2*rt*w)
    def J(w):
        return (1+rt)*w/3
    assert half(root(8)*R("2.54"))>l
    tmax=root(79)/root(128)
    cmax=(tmax-t(u))*2*u/(1-u*u)/root(8)*root(128)/7
    assert cmax<R(".4996")
    assert t(u)>R(".7097") and t(l)<R(".7142")
    assert (rt*l+root(7)*(1-l*l).sqrt())/3<R(".85")
    assert J(u)<R(".738")
    assert C[7][7]==C[8][8]==Q(9,2) and C[7][8]==Q(7,2)
    assert C[0][7]==1 and C[1][7]==2 and C[6][7]==7
    # The complete retained A8 alternatives. Positions 2 and 7 share a floor.
    def wleaf(a,v,cost):
        return half((R("4.5")*a+v)*rt/3/(1-cost).sqrt())
    assert wleaf(R(".5"),cos(4),R(8)/9)>J(u)
    assert wleaf(cos(4),1,R(7)/9)>J(u)
    assert wleaf(cos(5),R("1.75"),R(4)/9)>J(u)
    other=wleaf(R(".5"),R("3.5")*cos(4),R(8)/9)
    assert other>R(".86")
    assert wleaf(R("1.1"),R(".5"),R(4)/9)>J(u)
    def A(a):
        return 3*a/rt
    def h(a,b=0):
        return (A(a)**2-1+b*(a+R(".5"))).sqrt()
    def D(a,y,b=0):
        return (y*h(a,b)-(a+b)/rt)/(1-y*y).sqrt()
    assert D(cos(5),t(u),1)>0 and D(R("1.1"),t(l),1)<R(".5")
    assert D(cos(5),t(u))>R(".5") and D(cos(5),t(l))<cos(4)
    a=cos(7)
    assert (h(a)-((1-a*a)/5).sqrt())/A(a)>J(u)
    a=R("1.15")
    assert (h(a)-R(".42"))/A(a)>J(u)
    assert D(R(1),t(u))>cos(5)
    assert (h(R(1))-R(".263"))/A(R(1))>J(u)
    # Foot height on 1<D<1.12. Derivatives with respect to a.
    assert D(a,t(l))<R("1.12")
    assert R("4.5")/h(R(1))-3*J(l)/rt<1
    assert (3*t(u)-1)/rt>R(".79")
    assert R(".79")/(R("1.12")**3*(1-1/R("1.12")**2).sqrt())>1
    margins={}
    for x,y in ((l,m),(m,u)):
        c=D(a,t(x))
        margin=h(a)-A(a)*J(y)-(1-1/c**2).sqrt()
        assert margin>(R(".007") if x<m else R(".027")),margin
        margins["869_to_910" if x<m else "910_to_917"]=str(margin)
    return dict(first_second_contact_upper=str(cmax),opposite_leaf_floor=str(other),
                disjoint_margins=margins)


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
    C=budget.diagram_metric("D",9)
    record=verify(C)
    record["high_axis"]=high_axis(C)
    record["first_pair"]=second_pair()
    inputs=[Path(__file__).resolve(),Path(budget.__file__),ROOT/"scripts/check_compact_axis_residual_budget.py"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in
                  ("compact_second_pair.md","compact_fork_pair.md","compact_high_second_hub.md","compact_fork_leaf_circuit.md",
                   "compact_hub_circuit.md","compact_d9_opening_rows.md",
                   "compact_d9_second_bond_gap.md","compact_d9_second_disjoint_gap.md",
                   "compact_surviving_openings.md","compact_distances.py","data.py"))
    conic.write_json(out,dict(status="EXACT_D9_FORK_PAIR_CHECK",checks=record,
        excluded_second_half_time_through=Q(917,1000),scientific_model_changed=False,accepted_bounds_changed=False,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in inputs}))
    print(record,flush=True)


if __name__=="__main__":
    main()
