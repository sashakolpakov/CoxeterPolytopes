"""Check the two-D9 overlap and order-nine exceptional ridge comparisons."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT,inherited_lock


def overlap():
    from flint import arb as R
    rt=R(2).sqrt()
    t,a,c=R(".786"),R("1.72"),R(".809")
    assert t*t>R(79)/128 and (1+1/(2*rt))/t>a
    assert R("2.25")+2/rt>a*a and R("4.5")*c*c+c-R(".5")>a*a
    assert c<(1+R(5).sqrt())/4<R(".810")
    assert R("1.70")**2<6*c*c-1<6*R(".810")**2-1<a*a<3
    assert R("1.70")/rt>rt*R(".810") and t*a-rt*c<(1-t*t).sqrt()/2
    assert (R("4.5")*c*c-1).sqrt()-c>R(".5")
    assert (R(".5")+rt)/t>R("2.43") and (1+1/rt)/t>R("2.17")
    assert R("3.25")+4/rt>R("2.17")**2
    def C(i,j):
        if max(i,j)<=7:return 2*min(i,j)
        if min(i,j)<=7:return min(i,j)
        return Q(9 if i==j else 7,2)
    results={}
    for s,b,w,large,extra in [("12348",Q(169,2),24,"",0),("12789",92,34,"",0),
            ("12589",80,16,"5",0),("13489",84,24,"",0),
            ("12489",74,14,"489",8*(R("2.43")**2-a*a)),
            ("12389",68,14,"389",15*(R("2.17")**2-a*a))]:
        rows={i:sum(C(int(i),int(j)) for j in s) for i in s}
        assert sum(rows.values())==b and max(y for i,y in rows.items() if i not in large)<=w
        bound=R(b.numerator)/b.denominator*a*a-2*(a-1)*a*w+extra
        assert bound>R("186.5"),(s,bound)
        results[s]=str(bound)
    return results


def ridge():
    from flint import arb as R,fmpq
    def u(x):return R(x).sqrt()
    def co(m):return R.cos_pi_fmpq(fmpq(1,m))
    def sq(x):return R(x)**2
    def t(x):return 2*R(x)/(1+sq(x))
    def J(b,B):return b/(u(1+b*b-B)+u(1-B))
    def f(b):return u(1-1/(h*b)**2)-R(".344")/(h*b)
    g=co(9)
    M=1/(2*u(1-g*g))
    h=u(M*M-1)
    b0=1/(2*h)
    K=1+b0*b0
    a=u(K)
    v=u(3*g*g-2)/g
    P=u(1-v*v)/(u(5)-v)
    A=R(".8347")
    e=R(".831")
    assert P>R(".37334") and P*u(5)>A and (u(5)*h-M)*P>R(".344")
    assert 1-(h*P/(R(".42")+M*P))**2<e
    b=R(".998")
    assert 1/(h*u(1-sq(".344")))>b
    assert R("1.2198")<K<R("1.2199") and 1/(4*(1-co(7)**2))>K
    assert K/co(7)**2<R("1.504") and 4*co(7)**2/3+R(".25")>K
    assert K-co(7)**2<R(".409") and b0*A>R(".39") and u((1-co(18)**2)/5)+R(".21")<R(".29")
    for x,m in [(3*K/4,10),(2*K/3,7),(K-R(2)/5,7),(K-R(3)/8,7),(K-R(1)/3,9)]:
        assert co(m)**2<x<co(m+1)**2
    assert J(b,R(".25"))>R(".456") and 4*sq(".456")>e
    for B,L,slope in [(R("1.23"),".456",".9"),(R("1.267"),".472",".8")]:
        assert (B-R(".42")/A)/u(1+B*B)>R(L)
        assert f(B)<R(".42") and (1/u((h*B)**2-1)+R(".344"))/(h*B*B)>R(slope)
        assert (1+b*b)*R(slope)>A+B*R(".42")
    assert R(".424")<b0/a<R(".425") and b0/(a+1)>R(".222")
    assert J(a*h,R(".5"))>R(".528") and J((a+1)*h,R(".25"))>R(".528")
    assert J(a*h,R(".25"))>R(".505") and (a*h/M)**2<R(".66")
    assert J(u(2)*h,0)>R(".536") and f(h)<R(".18") and (h-R(".18")/A)/M>R(".57")
    assert h/u(h*h+R(".75"))>R(".776") and J(h,R(".25"))>R(".475") and t(".528")<R(".83")
    assert sq(".425")+sq(".83")<1 and 1-u(1-sq(".424")-sq(".776"))>R(".533")
    for x,y in [(".285",".528"),(".34",".50")]:
        assert R(".425")*R(x)+R(".776")*R(y)<R(".533")
    assert t(".52")**2<R(".671") and J(h,R(".5"))>R(".52")
    assert 1/(2*(1-co(4)))<M*M<1/(2*(1-co(5)))
    floors=[sq(".222")+4*sq(".475"),sq(".222")+2*sq(".505")+sq(".528"),
        sq(".222")+2*sq(".505")*(1+1/R("1.66")),sq(".285")+3*sq(".50"),
        sq(".34")+2*sq(".475")+sq(".52"),sq(".34")+2*sq(".475")*(1+1/R("1.671"))]
    assert all(x>e for x in floors)
    phi=(1+u(5))/2
    assert (phi+R(".25"))/(phi+R(".625"))>t(u(".419"))**2
    assert (phi+R(".30"))/(phi+R(".625"))>t(u(".440"))**2
    assert R("3.7")/R("5.7")>R(".649") and b*b/(1+b*b)>R(".625")/(phi+R(".625"))
    assert 2*sq(".456")/R("1.5")>R(".25") and J(b,R(".5"))>R(".5")
    assert 1/(2*(1-co(4)))<1+b*b and 1/(4*(1-co(8)**2))<1+b*b
    assert J(u(phi),R(".25"))>R(".5") and J(b,R(3)/7)>R(".472")
    assert R(".5")<b0*u(phi)<co(4) and 0<b0*u(phi+R(".25"))-a/2<R(".5")
    assert e-R(".440")-sq(".222")<R(".342")
    assert 1/(5*A*A)<R(".2871")<sq(".536") and t(u(".2871"))**2<co(4)
    assert (sq(".536")+sq(".475")-R(".536")*R(".475"))/R(".75")>R(".342")
    assert t(".536")<R(".834") and R(".5")/R(".834")+u(3)/(4*h)>1
    assert sq(".776")/R(".75")>R(".802")>t(u(".38"))**2 and sq(".834")/R(".75")<R(".928")
    return dict(exceptional_cost=str(K),projection_floor=str(P),energy_upper=str(e),
                component_energy_contradictions=list(map(str,floors)))


def mixed_corner():
    from flint import arb as R,fmpq
    def root(x):return R(x).sqrt()
    s=R.sin_pi_fmpq(fmpq(1,9))
    phi=(1+root(5))/2
    a=R(5)/8
    H=root(phi)
    t=H/root(phi+a)
    R1=root(8/(8-3*phi*phi))
    cap=R("5.3")
    assert cap-root(R(".617")*(cap*cap-1))>1/R(".8347")
    assert R("7.40")<R1<R("7.41") and t<R(".85")
    assert R1/(2*t)>R("4.35") and R1/(root(2)*t)>6
    assert 1+phi/a+R("4.35")**2/R(".75")>cap*cap
    assert 1-1/(4*a)<R(".75")
    def test(X,k,w):
        b=X/t+k/H
        den=1-w-k*k/a
        assert den>0
        c2=1+phi/a+(b+H*k/a)**2/den
        assert c2>cap*cap
        return str(root(c2))
    bounds=[test(R1*phi*(4-i)/8,R(i)/8,R(i*(4-i))/8) for i in (1,2)]
    bounds.append(test(R1*phi/8,R(3)/8,R(5)/8))
    assert 1-R(6)/8-2*(R(3)/8)**2/a<0 and 1-R(3)/8-(R(7)/8)**2/a<0
    c1=s*root(1+a*R1*R1/(4*phi))
    c2=s*phi
    assert R(".85")<c1<R(".865")<root(3)/2 and R(".55")<c2<R(".56")
    return dict(excluded_contact_values=[str(c1),str(c2)],corner_cosh_lower_bounds=bounds)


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
    record=dict(overlap=overlap(),triangle=ridge(),H4=mixed_corner())
    inputs=[Path(__file__).resolve()]
    inputs.extend(ROOT/"research/global_formulation"/name for name in
                  ("compact_d9_overlap.md","compact_exceptional_ridge_edges.md",
                   "compact_exceptional_ridge_components.md","compact_exceptional_h4_corner.md","compact_high_second_hub.md",
                   "compact_order_nine_branch.md","compact_native_fork.md","compact_d9_opening_rows.md",
                   "compact_terminal_distances.md","compact_hub_circuit.md","compact_diameter_pair.md"))
    conic.write_json(out,dict(status="EXACT_D9_CIRCUIT_COMPARISONS",checks=record,
        scientific_model_changed=False,accepted_bounds_changed=False,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in inputs}))
    print(record,flush=True)


if __name__=="__main__":
    main()
