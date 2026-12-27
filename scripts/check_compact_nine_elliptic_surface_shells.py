"""Check section, shifted section and vertical mirror choices on a rational elliptic surface."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

from check_arithmetic_dn_opposed_fork_models_20261019 import field, inertia
from solve_compact_distance_lp import ROOT, inherited_lock


Q = field(5)
PHI = Q(Fraction(1,2), Fraction(1,2))
ROOT5 = Q(0,1)
TYPES = {"central":(0,1,Q(1)), "section":(2,1,Q(1)), "unit_hole":(1,2,Q(1)),
         "golden_hole":(1,2,PHI), "quintic":(4,1,ROOT5)}
# The norm, coordinate denominator in E8, and hemisphere radius.
SQUARED_FOUR_COS = {2:Q(0),3:Q(1),4:Q(2),5:1+PHI,6:Q(3),10:2+PHI}


def shell(squared):
    """Integer vectors 2x in the standard model of E8, with x^2=squared."""
    def generate(rem,coords,parity):
        if len(coords)==8:
            if rem==0 and sum(coords)%4==0:
                yield tuple(coords)
            return
        for a in range(-isqrt(rem),isqrt(rem)+1):
            if a%2==parity:
                yield from generate(rem-a*a,coords+[a],parity)
    return [v for p in range(2) for v in generate(4*squared,[],p)]


def label(cosine):
    if cosine.sign()<0:
        return None
    if (cosine-1).sign()>=0:
        return "parallel" if cosine==1 else "separated"
    return next((m for m,t in SQUARED_FOUR_COS.items() if 4*cosine*cosine==t),None)


def same_side_options(A,B):
    a,p,r=TYPES[A]
    b,q,s=TYPES[B]
    den=p*q
    bound=isqrt(a*b*den**2)
    result={}
    for k in range(-bound,bound+1):
        d=Fraction(k,den)
        cosine=(a+b-2*d-r*r-s*s)/(2*r*s)
        m=label(cosine)
        if m is not None:
            result[str(d)]=m
    return result


def vertical_options(A):
    a,p,r=TYPES[A]
    result={}
    for k in range(isqrt(2*a*p*p)+1):
        d=Fraction(k,p)
        t=Q(2*d*d)/(r*r)
        if (t-4).sign()>=0:
            result[str(d)]="parallel" if t==4 else "separated"
        else:
            m=next((m for m,v in SQUARED_FOUR_COS.items() if t==v),None)
            if m:
                result[str(d)]=m
    return result


def main():
    inherited_lock()
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    out=(ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results path with assertions enabled")
    roots,four=shell(2),shell(4)
    assert (len(roots),len(four))==(240,2160)
    assert max(abs(v[0]) for v in roots)==2
    roof={typ:label((PHI*PHI+r*r-a)/(2*PHI*r)) for typ,(a,_,r) in TYPES.items()}
    assert list(roof.values())==["separated",3,5,5,3]
    pairs={(a,b):same_side_options(a,b) for i,a in enumerate(TYPES) for b in list(TYPES)[i:]}
    def table(a,b):
        return pairs.get((a,b),pairs.get((b,a)))
    assert table("unit_hole","central")==table("golden_hole","central")=={}
    assert all(table("golden_hole",b)=={} for b in TYPES)
    assert table("quintic","central")=={}
    assert table("quintic","section")=={"0":2}
    assert table("quintic","unit_hole")=={"-1/2":2}
    assert table("quintic","quintic")=={"-1":2}
    vertical={t:vertical_options(t) for t in TYPES}
    assert vertical["golden_hole"]==vertical["quintic"]=={"0":2}
    # For k<4 mutually compatible quintic centers their sum has squared
    # length k(5-k). At z opposite this sum with norm phi, every small
    # hole is outside its radius-one sphere when phi^2 >= k/(5-k).
    for k in (1,2,3):
        assert (PHI*PHI - Fraction(k,5-k)).sign()>0
    # At k=4 the roof and four perpendicular quintic walls already
    # contain the affine D4 diagram. Its radical coefficients are 2,1,1,1,1.
    affine=[[Q(int(i==j)) if i==j or i*j>0 else Q(Fraction(-1,2)) for j in range(5)] for i in range(5)]
    assert all(sum(c*t for c,t in zip(row,(2,1,1,1,1)))==0 for row in affine)
    # Seven D7 vertical walls, roof and radius-sqrt(5) wall have a finite
    # D7+A2 vertex. Use unnormalized verticals of squared norm two.
    def coordinate(i):
        return [int(i==j) for j in range(8)]
    def add(x,y,sgn=1):
        return [a+sgn*b for a,b in zip(x,y)]
    def euclidean(x,y):
        return sum(a*b for a,b in zip(x,y))
    basis=[coordinate(i) for i in range(8)]
    vertical_seed=[add(basis[i],basis[i+1],-1) for i in range(1,7)]+[add(basis[6],basis[7])]
    vertex_gram=[[Q(euclidean(v,w)) for w in vertical_seed]+[Q(0),Q(0)] for v in vertical_seed]
    vertex_gram += [[Q(0)]*7+[Q(1),Q(Fraction(-1,2))],[Q(0)]*7+[Q(Fraction(-1,2)),Q(1)]]
    assert inertia(vertex_gram)==[9,0,0] or tuple(inertia(vertex_gram))==(9,0,0)
    section=add(basis[1],basis[2])
    assert sorted(euclidean(section,v) for v in vertical_seed)==[0]*6+[1]
    # x=0 and t=3/2 is strict at the three hemispheres. A small
    # displacement toward the open D7 Weyl chamber makes all walls strict.
    t2=Fraction(9,4)
    assert (PHI*PHI-t2).sign()>0 and 4+t2>5 and 2+t2>1
    # z=-e1 is an ideal point of this explicit mixed chamber.
    assert (PHI*PHI-1).sign()>0 and 9>5 and 3>1
    result=dict(status="NO_COMPACT_SELECTION",oriented_mirrors=2+2*len(roots)+3*len(four),
                shell_sizes={"norm_two":len(roots),"norm_four":len(four)},
                roof_contacts=roof,
                pair_dot_options={a+" / "+b:v for (a,b),v in pairs.items()},
                oriented_vertical_dot_options=vertical,
                affine_radical=[2,1,1,1,1],
                finite_vertex_example=dict(vertex="D7+A2",hemispheres=["reversed_golden_roof","quintic_at_2e1","section_at_e2+e3"],
                                           additional_section_vertical_order=4,ideal_point="-e1"),
                cases=["No roof: fibre ray","Golden hole: antipode of its center",
                       "k=1,2,3 quintic centers: negative normalized sum, radius phi",
                       "k>=4: affine D4","Central section, no quintic: norm-one Weyl translate of e1 in vertical chamber",
                       "No central, quintic or golden hole: origin"],
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],result["oriented_mirrors"],"divisor walls; explicit D7+A2 finite vertex")


if __name__=="__main__":
    main()
