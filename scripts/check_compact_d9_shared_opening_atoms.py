"""Search for an exact separating polynomial on the two forced D9 shared-opening atoms."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock


S=1<<128
STATES=("left","right","2","3","4","5","6","tail")
AXES=tuple(product(range(3),repeat=2))


def sqrtq(x):
    v=isqrt(x.numerator*S*S//x.denominator)
    return Q(v,S),Q(v+1,S)


def root(x):
    return sqrtq(x[0])[0],sqrtq(x[1])[1]


def atom(m):
    one=(Q(1),Q(1))
    gamma=root((Q(1,2),Q(1,2))) if m==4 else tuple((1+x)/4 for x in sqrtq(Q(5)))
    d=tuple(4*x*x+4*x+Q(1,2) for x in gamma)
    t1sq=((2*gamma[0]+1)**2/(2*d[1]),(2*gamma[1]+1)**2/(2*d[0]))
    t3sq=(6*d[0]/(4*gamma[1]+3)**2,6*d[1]/(4*gamma[0]+3)**2)
    def circle(t):
        assert 0<t[0]<=t[1]<1
        return one,root(t),root((1-t[1],1-t[0]))
    return tuple((x[0]*y[0],x[1]*y[1]) for x in circle(t1sq) for y in circle(t3sq))


def solve(a,b):
    n=len(a)
    aug=[list(row)+[v] for row,v in zip(a,b,strict=True)]
    for j in range(n):
        pivot=next((i for i in range(j,n) if aug[i][j]),None)
        if pivot is None:
            return None
        aug[j],aug[pivot]=aug[pivot],aug[j]
        aj=aug[j][j]
        aug[j]=[v/aj for v in aug[j]]
        for i,row in enumerate(aug):
            if i!=j and row[j]:
                b0=row[j]
                aug[i]=[u-b0*v for u,v in zip(row,aug[j],strict=True)]
    return [row[-1] for row in aug]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    p=ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--point",type=Path,default=Path("results/compact_distance_20261223/n9/vinberglinks1sdp/constant2/original_point.exact.json"))
    args=p.parse_args()
    out=(ROOT/args.output).resolve()
    pointfile=(ROOT/args.point).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results") or not pointfile.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results output and a stored exact point")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,compact_joint_angles as angles
    point={k:Q(v) for k,v in json.loads(pointfile.read_bytes()).items()}
    receipt=pointfile.parent/"result.json"
    assert conic.digest_bytes(conic.canonical(point))==json.loads(receipt.read_bytes())["point_sha256"]
    def pins():
        paths=(pointfile,receipt,Path(__file__).resolve(),Path(angles.__file__),Path(conic.__file__),
               ROOT/"scripts/solve_compact_distance_lp.py",ROOT/"research/global_formulation/compact_d9_shared_opening_atoms.md",
               ROOT/"research/global_formulation/compact_d9_opening_rows.md")
        return {str(v.relative_to(ROOT)):sha256(v.read_bytes()).hexdigest() for v in paths}
    before=pins()
    mass=point["flow_D9_wall_6_0_mass"]
    M={(i,j):sum(point[f"law_D9_0_2_{s}_{i}_{j}"] for s in STATES) for i,j in product(range(5),repeat=2)}
    G=[[sum(x*y*M[i,j] for i,x in angles.multiply(a,c) for j,y in angles.multiply(b,d))
        for c,d in AXES] for a,b in AXES]
    conic.psd_pivots(G)
    atoms=[atom(m) for m in (4,5)]
    u,v=[[sum(g)/2 for g in a] for a in atoms]
    best=None
    def attempt(w):
        nonlocal best
        if w is None:
            return
        w=[Q(round(x*10**9),10**9) for x in w]
        squares=[]
        for a in atoms:
            lo=sum(x*(g[0] if x>=0 else g[1]) for x,g in zip(w,a,strict=True))
            hi=sum(x*(g[1] if x>=0 else g[0]) for x,g in zip(w,a,strict=True))
            squares.append(0 if lo<=0<=hi else min(lo*lo,hi*hi))
        price=min(squares)
        if not price:
            return
        # Round the lower coefficient down to keep the certified row compact.
        price=Q(price.numerator*10**12//price.denominator,10**12)
        if not price:
            return
        value=sum(x*dot(row,w) for x,row in zip(w,G,strict=True))
        bound=value/price
        if best is None or bound<best[0]:
            best=(bound,w,price,value)
    for exponent in (0,8,16,24,32,48):
        ridge=0 if exponent==0 else Q(1,10**exponent)
        A=[[x+(ridge if i==j else 0) for j,x in enumerate(row)] for i,row in enumerate(G)]
        x,y=solve(A,u),solve(A,v)
        if x is None or y is None:
            continue
        h=[[dot(u,x),dot(u,y)],[dot(v,x),dot(v,y)]]
        for sign in (1,-1):
            coeff=solve(h,[1,sign])
            if coeff is not None:
                attempt([coeff[0]*i+coeff[1]*j for i,j in zip(x,y,strict=True)])
        if h[0][0]:
            attempt([z/h[0][0] for z in x])
        if h[1][1]:
            attempt([z/h[1][1] for z in y])
    assert best is not None
    bound,w,price,value=best
    row={}
    for h,(a,b) in enumerate(AXES):
        for k,(c,d) in enumerate(AXES):
            for i,x in angles.multiply(a,c):
                for j,y in angles.multiply(b,d):
                    for s in STATES:
                        key=f"law_D9_0_2_{s}_{i}_{j}"
                        row[key]=row.get(key,0)+w[h]*w[k]*x*y
    row={k:v for k,v in row.items() if v}
    row["flow_D9_wall_6_0_mass"]=-price
    assert conic.value(row,point)==value-price*mass
    assert before==pins()
    result=dict(status="D9_SHARED_OPENING_TOTAL_MOMENT_ATOM_TEST",source_bindings=before,
        shared_mass=mass,upper_mass_from_test=bound,separates=bound<mass,scalar_slack=value-price*mass,
        rational_test_vector=w,atom_square_floor=price,row=row,point_sha256=conic.digest_bytes(conic.canonical(point)),
        accepted_bounds_changed=False)
    conic.write_json(out,result)
    print(result["status"],"separates:",bound<mass,"bound",float(bound),"mass",float(mass),flush=True)


if __name__=="__main__":
    main()
