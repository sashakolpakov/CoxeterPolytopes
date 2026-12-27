"""Close the D7 fixed two-face of the rational elliptic surface shell chamber."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    out = (ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path and enabled assertions")
    ctx.prec = 192
    base = ROOT/"results/compact_nine_elliptic_surface_shells_20261226.json"
    shell = json.loads(base.read_bytes())
    assert shell["finite_vertex_example"]["vertex"]=="D7+A2"
    assert shell["source_sha256"]==sha256(Path(__file__).with_name("check_compact_nine_elliptic_surface_shells.py").read_bytes()).hexdigest()
    phi = (1+arb(5).sqrt())/2
    radius = lambda q:(3*phi*phi-1-2*q)/(3*phi)
    polynomial = lambda q:q*q-radius(q)**2-(2*q+1)/3
    lo,hi = arb(7)/5,arb(141)/100
    assert polynomial(lo)<0 and polynomial(hi)>0
    assert radius(hi)>0 and 2*lo+4*radius(hi)/(3*phi)-arb(2)/3>0
    for _ in range(100):
        mid = (lo+hi)/2
        if polynomial(mid)<0:
            lo=mid
        elif polynomial(mid)>0:
            hi=mid
        else:
            break
    q = lo.union(hi)
    r = radius(q)
    assert q+r>phi and q-r<1
    def e1(x):
        return (x,arb(0),arb(0))
    spheres = dict(R=(e1(0),phi,-1),Y=(e1(2),arb(5).sqrt(),1),
                   J=(e1(-arb(1)/3),arb(2)/3,1),A=(e1(-q),r,1),
                   S=((arb(0),arb(1),arb(1)),arb(1),1))
    dots = {}
    labels = {("R","Y"):3,("R","A"):3,("R","S"):3,("Y","J"):2,
              ("Y","S"):2,("J","A"):2,("J","S"):3}
    def distance(x,y):
        return sum((a-b)**2 for a,b in zip(x,y))
    for p,v in combinations(spheres,2):
        x,rr,sg=spheres[p]
        y,ss,sh=spheres[v]
        cos=sg*sh*(distance(x,y)-rr**2-ss**2)/(2*rr*ss)
        if (p,v) in labels:
            target=arb(0) if labels[p,v]==2 else arb(1)/2
            assert cos.contains(target)
        else:
            assert cos>1
        dots[p+v]=str(cos)
    # On the D7 axis the four ideal intervals cover [-phi,phi] strictly:
    # A overlaps J, J overlaps Y; both exposed ends are strictly cut.
    assert -q-r < -phi and -q+r > -1
    assert 2-arb(5).sqrt()<arb(1)/3 and 2+arb(5).sqrt()>phi
    # At the surviving ideal point and the interior all hemisphere
    # halfspaces are strict. A small D7-positive perturbation works.
    for z,t in [((arb(0),arb(6)/5,arb(0)),arb(0)),(e1(0),arb(3)/2)]:
        assert all(sg*(distance(z,x)+t*t-rr*rr)>0 for x,rr,sg in spheres.values())
    data=dict(status="COMPACT_QUADRILATERAL_FACE",walls=12,
              closed_two_face_sides=["R","Y","J","A"],cyclic_angle_orders=[3,2,2,3],
              real_divisor_center_parameter=str(q),real_divisor_radius=str(r),
              hemisphere_products=dots,strict_escape="(6/5)e2",parent_sha256=sha256(base.read_bytes()).hexdigest(),
              source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(data,indent=2)+"\n")
    print("12 actual walls; compact D7-face quadrilateral; ideal escape at 6e2/5")


if __name__=="__main__":
    main()
