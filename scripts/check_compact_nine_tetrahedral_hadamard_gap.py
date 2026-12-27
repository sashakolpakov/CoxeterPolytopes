"""Verify a single exact light direction for every original tensor-orbit height."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb
import numpy as np
from check_compact_nine_tetrahedral_orbits import directions, rotations
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--parent",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    old=(ROOT/args.parent).resolve()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results path")
    data=json.loads(old.read_bytes())
    source=Path(__file__).with_name("check_compact_nine_tetrahedral_orbits.py")
    assert data["source_sha256"]==sha256(source.read_bytes()).hexdigest()
    rd,pp=directions()
    pool=rd|pp
    group=rotations()
    x=np.array([1,1,0,1,-1,0,0,0,0],dtype=np.int64)
    bounds=[]
    for rec in data["result"]["orbits"]:
        m=np.array(rec["center"]).reshape(3,3)
        orbit={tuple((a@m@b.T).ravel().tolist()) for a in group for b in group}
        assert orbit<=pool
        pool-=orbit
        v=np.array(sorted(orbit),dtype=np.int64)
        n=int(v[0]@v[0])
        order=rec["first_order_not_eliminated"]
        gram=v@v.T
        closest=int(np.max(gram[0][gram[0]<n]))
        if order==2 and n==9 and len(orbit)==16:
            assert closest==1
            for m2 in (2,3):
                c=Fraction(int(m2==3),2)
                q=(Fraction(closest,n)+c)/(1+c)
                wanted=q-(1-q)/2
                adj=(gram*wanted.denominator==n*wanted.numerator).astype(np.int64)
                assert np.any((adj@adj)*adj)
            order=4
        c=arb(0) if order==2 else (arb.pi()/order).cos()
        q=(arb(closest)/n+c)/(1+c)
        p=int(np.max(v@x))
        s=Fraction(p*p,n*int(x@x))
        assert p<0 or arb(s.numerator)/s.denominator<q
        bounds.append(dict(center=rec["center"],squared_support=str(s),minimum_order=order,
                           squared_height_lower=str(q),direction_count=len(v)))
    assert not pool and sum(b["direction_count"] for b in bounds)==458
    out.write_text(json.dumps(dict(status="COMMON_STRICT_IDEAL_ESCAPE_ALL_ORBIT_HEIGHTS",
        direction=x.tolist(),bounds=bounds,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        input_sha256=sha256(old.read_bytes()).hexdigest()),indent=2)+"\n")
    print("16 orbit classes; all 458 mirror directions admit the same strict escape",flush=True)


if __name__=="__main__":
    main()
