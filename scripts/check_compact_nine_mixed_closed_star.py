"""Check sixteen H9 Coxeter halfspaces, nine finite ray exits and an ideal escape."""

import argparse
from fractions import Fraction as Q
import json
import os
from pathlib import Path

from flint import arb, ctx, fmpq
from search_compact_nine_silver_walls import ALPHA, Q as SILVER_Q, SQRT2
from solve_compact_distance_lp import ROOT, inherited_lock


def rational(x):
    return arb(fmpq(x.numerator,x.denominator))


def comb(x,y,c=1):
    return tuple(a+c*b for a,b in zip(x,y,strict=True))


def dot(x,y):
    return sum((a*b for a,b in zip(x,y,strict=True)),arb(0))


def check():
    ctx.prec=192
    zero=(0,0,0,0)
    one=(1,0,0,0)
    s=(0,1,0,0)
    d=(0,0,0,1)
    a=(0,Q(1,2),0,0)
    b=(Q(1,4),0,Q(1,4),0)
    g,q=(1,1,0,0),(3,1,0,0)
    basis=[arb(1),arb(2).sqrt(),arb(3).sqrt(),arb(2).sqrt()*arb.cos_pi_fmpq(fmpq(1,18))]
    value=lambda x: dot([rational(Q(c)) for c in x],basis)
    alpha=5+4*basis[1]
    defs=[
        ("w",[q]+[zero]*8,Q(1)),("v",[g,g,one]+[zero]*6,Q(1)),
        ("x",[comb(a,b)]*7+[b,comb(zero,b,-1)],None),
        ("y",[d]*5+[zero]*4,None),
        ("c4",[one]*4+[zero]*5,Q(153,250)),
        ("c6",[one]*6+[zero]*3,Q(3,4)),
        ("c9",[one]*9,Q(459,500)),
    ]
    walls={}
    for name,coords,t in defs:
        vec=list(map(value,coords))
        length=dot(vec,vec)
        if t is None:
            time=((length-1)/alpha).sqrt()
            norm=arb(1)
        else:
            time=rational(t)
            norm=length-alpha*time**2
        assert norm>0 and time>0
        walls[name]=(time,vec,norm)

    # Formal coefficient vectors in (1,sqrt(2),sqrt(3),sqrt(2)*cos(pi/18))
    # certify the exact equalities; no test for floating-point zero occurs.
    finite={
        ("v",2):(4,s),("v",3):(3,one),
        ("x",7):(3,a),("x",8):(12,comb(b,b)),
        ("y",5):(18,d),
    }
    # For x and y the norm is one. The magnitudes above equal
    # sqrt(2)cos(pi/m); in particular 2b=(1+sqrt(3))/2. For v the
    # norm is two and the magnitudes are 2cos(pi/m).
    gram=[]
    def keep(left,right,order,pair):
        gram.append(dict(pair=[left,right],label=order,gram=str(pair)))

    simple=[]
    for k in range(9):
        n=[0]*9
        if k<8:
            n[k],n[k+1]=1,-1
        else:
            n[7],n[8]=1,1
        simple.append(n)
        for j,old in enumerate(simple[:-1]):
            pair=sum(a*b for a,b in zip(n,old,strict=True))
            assert pair in (0,-1)
            keep("n"+str(j+1),"n"+str(k+1),2 if not pair else 3,pair)
    for name,coords,_ in defs:
        for k,n in enumerate(simple,1):
            magnitude=zero
            for coefficient,x in zip(n,coords,strict=True):
                magnitude=comb(magnitude,x,coefficient)
            pair=-value(magnitude)
            if magnitude==zero:
                order=2
            elif (name,k) in finite:
                order,expected=finite[name,k]
                assert magnitude==expected
            else:
                order="disjoint"
                assert pair < -(2*walls[name][2]).sqrt()
            keep("n"+str(k),name,order,pair)
    assert SILVER_Q*(1+SQRT2)==ALPHA
    for j,(name,(time,vec,norm)) in enumerate(walls.items()):
        for old,(told,prev,prevnorm) in list(walls.items())[:j]:
            pair=dot(vec,prev)-alpha*time*told
            if (old,name)==("w","v"):
                keep(old,name,2,0)
            else:
                assert pair < -(norm*prevnorm).sqrt()
                keep(old,name,"disjoint",pair)
    assert len(gram)==120

    axes=[]
    for k in range(1,10):
        axis=([arb(1)]*k+[arb(0)]*(9-k) if k<8 else
              [arb(1)]*8+[arb(-1 if k==8 else 1)])
        limits=[]
        for name,(time,normal,_) in walls.items():
            denom=dot(normal,axis)
            assert denom>0
            limits.append((name,alpha*time/denom))
        smallest=[(name,t) for name,t in limits if all(other==name or t<v for other,v in limits)]
        assert len(smallest)==1
        name,t=smallest[0]
        square=t*t*dot(axis,axis)-alpha
        assert t>0 and square<0
        axes.append(dict(axis=k,first_wall=name,parameter=str(t),radial_square=str(square)))
    assert {e["first_wall"] for e in axes}==set(walls)

    h=[rational(x+Q(9-j,10000)) for j,x in enumerate([Q(8,5)]*4+[Q(49,100)]*2+[Q(0)]*3)]
    h2=dot(h,h)
    assert h2>alpha
    scale=(alpha/h2).sqrt()
    assert scale>0 and scale<1
    escape={}
    for name,v in (("spacelike",h),("ideal",[scale*t for t in h])):
        # Original normals are e_i-e_(i+1) and e8+e9, with spatial
        # position -v in this chart, so dot(n,v) is inward slack.
        slacks=[dot(n,v) for n in simple]+[alpha*t-dot(G,v) for t,G,_ in walls.values()]
        assert len(slacks)==16 and all(t>0 for t in slacks)
        escape[name]=dict(slacks=list(map(str,slacks)),radial_square=str(h2-alpha) if name=="spacelike" else "0")
    return dict(status="VERIFIED_16_WALL_MIXED_H9_FINITE_VERTEX_STAR_WITH_STRICT_IDEAL_ESCAPE",
                field_generators=["sqrt(2)","sqrt(3)","cos(pi/18)","positive square roots for the two unit wall times"],
                new_pure_caps=dict(c4="153/250",c6="3/4",c9="459/500"),
                non_simple_walls=[dict(name=n,spatial_G=[[str(c) for c in v] for v in vs],
                    time=str(t) if t is not None else "sqrt((G.G-1)/alpha)") for n,vs,t in defs],
                ordered_spatial_basis=["1","sqrt(2)","sqrt(3)","sqrt(2)*cos(pi/18)"],
                convention="alpha=5+4*sqrt(2); outward physical normal=(T,-G); G.h<=alpha*T",
                facets=16,gram=gram,finite_axis_endpoints=axes,escape=escape,
                spacelike_point="(8/5,8/5,8/5,8/5,49/100,49/100,0,0,0)+(9,8,...,1)/10000",
                ideal_point="spacelike point multiplied by sqrt(alpha/(h.h))",
                compact=False,precision_bits=192,global_bound_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial watchdog with assertions")
    inherited_lock()
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    out=(ROOT/args.output).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path")
    report=check()
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
