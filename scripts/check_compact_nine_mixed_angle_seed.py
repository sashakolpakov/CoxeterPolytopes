"""Certify an explicit H9 chamber with simultaneous order-12 and order-18 walls."""

import argparse
import json
import os
from pathlib import Path

from flint import arb, ctx, fmpq
from solve_compact_distance_lp import ROOT, inherited_lock


def check():
    ctx.prec = 192
    s = arb(2).sqrt()
    q, g, alpha = 3+s, 1+s, 5+4*s
    a, b = 1/s, (1+arb(3).sqrt())/4
    d = s*arb.cos_pi_fmpq(fmpq(1,18))
    # Coordinates in the Klein inequalities G.h <= alpha*T.
    x, y = [a+b]*7+[b,-b], [d]*5+[arb(0)]*4
    dot = lambda u,v: sum((left*right for left,right in zip(u,v,strict=True)),arb(0))
    tx, ty = ((dot(vec,vec)-1)/alpha for vec in (x,y))
    assert tx>0 and ty>0
    tx,ty = tx.sqrt(),ty.sqrt()
    defs = [
        ("w", arb(1), [q]+[arb(0)]*8, 2*q),
        ("v", arb(1), [g,g,arb(1)]+[arb(0)]*6, arb(2)),
        ("x", tx, x, arb(1)), ("y", ty, y, arb(1)),
    ]
    dotted = {}
    for i,(name,tt,vec,norm) in enumerate(defs):
        for old,told,oldvec,oldnorm in defs[:i]:
            if (old,name)==("w","v"):
                # Their spatial pairing q*g equals alpha identically.
                continue
            pair = dot(vec,oldvec)-alpha*tt*told
            assert pair < -(norm*oldnorm).sqrt()
            dotted[old+"_"+name]=str(pair)
    # D9 bonds of x are determined by -G_i+G_{i+1} and -G8-G9:
    # their two nonzero values are -a and -2b. The latter equals
    # -sqrt(2)*cos(pi/12) by the angle addition formula. The only
    # nonzero bond of y is -d. Their norms are one by definition.
    bonds = {"x":{"7":3,"8":12},"y":{"5":18}}
    axes=[]
    for k in range(1,10):
        if k<=7:
            vec=[arb(1)]*k+[arb(0)]*(9-k)
        else:
            vec=[arb(1)]*8+[arb(-1 if k==8 else 1)]
        limits=[]
        for name,t,normal,_ in defs:
            proj=dot(normal,vec)
            if proj>0:
                limits.append((name,alpha*t/proj))
        # All ties would require distinguishing coincident caps on this edge.
        smallest=[(name,lim) for name,lim in limits
                  if all(other==name or lim<value for other,value in limits)]
        assert len(smallest)==1
        name,lim=smallest[0]
        square=lim**2*dot(vec,vec)-alpha
        assert (square<0) if k in (1,2,3,5,7,8) else (square>0)
        if k in (5,7,8):
            assert name==("y" if k==5 else "x")
        axes.append(dict(axis=k,first_wall=name,parameter=str(lim),radial_square=str(square),
                         finite=bool(square<0)))
    u = [arb(fmpq(5,3)) if k<4 else arb(0) for k in range(9)]
    h = [value+arb(fmpq(9-k,1000)) for k,value in enumerate(u)]
    assert all(h[k]>h[k+1] for k in range(8)) and h[7]+h[8]>0
    slacks={name:alpha*tt-dot(vec,h) for name,tt,vec,_ in defs}
    assert all(s>0 for s in slacks.values()) and dot(h,h)>alpha
    return dict(status="VERIFIED_MIXED_ANGLE_H9_CHAMBER_WITH_ESCAPE",facets=13,
                normal_definitions=dict(alpha="5+4*sqrt(2)",a="1/sqrt(2)",b="(1+sqrt(3))/4",
                    d="sqrt(2)*cos(pi/18)",x="G=((a+b)^7,b,-b)",y="G=(d^5,0^4)",
                    times="T=sqrt((G.G-1)/alpha); outward normal=(T,-G)"),
                new_simple_root_bonds=bonds,dotted_products=dotted,axis_endpoints=axes,
                compact=False,strict_escape=dict(klein="(5/3 repeated four,0^5)+(9,8,...,1)/1000",
                    radial_square=str(dot(h,h)-alpha),slacks={k:str(v) for k,v in slacks.items()}),
                precision_bits=192,global_bound_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial watchdog with assertions")
    inherited_lock()
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",required=True,type=Path)
    args=ap.parse_args()
    out=(ROOT/args.output).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path")
    report=check()
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
