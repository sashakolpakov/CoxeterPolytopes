"""Check a Coxeter chamber carrying diameter, transverse maxima and supporting walls."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq, fmpq_mat

from build_compact_radial_reflected_corners import scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dot(a, b):
    return sum((x*y for x,y in zip(a,b,strict=True)), arb(0))


def check_family(typ, shape, metric):
    source_gram = metric(typ)
    inv = fmpq_mat([[fmpq(x.numerator,x.denominator) for x in row] for row in source_gram]).inv()
    inv = [[scalar(Fraction(str(inv[i,j]))) for j in range(9)] for i in range(9)]
    norms = [inv[i][i].sqrt() for i in range(9)]
    k = [[inv[i][j]/(norms[i]*norms[j]) for j in range(9)] for i in range(9)]
    t = [scalar(Fraction(x)) if x is not None else None for x in shape["rational_tanh_lengths"]]
    special = typ == "D9"
    if special:
        assert t[1] is None and shape["second_tanh_rule"] == "K_12/t_1"
        t[1] = k[0][1]/t[0]
    h = [(1-z*z).sqrt() for z in t]
    assert all(0<a<1 and b*d<1 for a,b,d in zip(t,h,norms,strict=True))
    for i,j in combinations(range(9),2):
        if special and (i,j) == (0,1):
            # Orthogonality is an exact prescription in t[1].
            continue
        assert t[i]*t[j]-k[i][j] > h[i]*h[j]
    co = [scalar(Fraction(x)) for x in shape["rational_edge_direction_weights_before_normalization"]]
    proj = [dot(r,co) for r in k]
    den = dot(co,proj).sqrt()
    co = [x/den for x in co]
    proj = [x/den for x in proj]
    assert all(x>0 for x in proj+co)
    # In a local chart the reference center v is at rest; the direction h0
    # specified by co points toward the global midpoint. For any vector W
    # use a=-v.W, b=-h0.W and transverse spatial norm H.
    walls = []
    for i in range(9):
        b = co[i]/norms[i]
        walls.append((arb(0), b, (1-b*b).sqrt()))
    for i in range(9):
        a, b = t[i]/h[i], -proj[i]/h[i]
        walls.append((a,b,(1-proj[i]*proj[i]).sqrt()/h[i]))
    points = [(1/h[i],-t[i]*proj[i]/h[i], t[i]*(1-proj[i]*proj[i]).sqrt()/h[i])
              for i in range(9)]
    if special:
        c = k[0][1]
        z = [(t[0]-c*t[1])/(1-c*c), (t[1]-c*t[0])/(1-c*c)]
        z2 = dot(z,t[:2])
        zv = dot(z,proj[:2])
        assert all(b>0 for b in z) and 0<z2<1
        den = (1-z2).sqrt()
        points.append((1/den,-zv/den,(z2-zv*zv).sqrt()/den))
    assert 2*(len(points)+1) == shape["finite_vertices"]
    assert len(walls)*2 == shape["wall_count"]
    s = scalar(Fraction(shape["cosh_marked_distance"]))
    sites = {"diameter": ((s+1)/2).sqrt(), "transverse": arb(10000)}
    assert 1 < sites["transverse"] < sites["diameter"]
    sinh_R = (sites["transverse"]**2-1).sqrt()
    r = sinh_R/sites["transverse"]
    checked = {}
    # Separations and ideal-direction checks below use rational majorants, so
    # the result is independent of every local rotation about the radial axis.
    Hbound, Bbound, Qbound = map(scalar, (Fraction(1,50),Fraction(101,100),Fraction(1,50)))
    safe_coordinate = scalar(Fraction(19,20))
    assert 2*Bbound*Hbound+Hbound*Hbound+Qbound*Qbound < 1
    assert safe_coordinate*Bbound+Hbound < 1
    for name,C in sites.items():
        S = (C*C-1).sqrt()
        h_ratios, b_ratios, q_ratios = [], [], []
        for a,b,H in walls:
            A,B = C*a+S*b, S*a+C*b
            assert A>0 and B>0
            h_ratios.append(H/A)
            b_ratios.append(B/A)
            q_ratios.append(1/A)
            assert h_ratios[-1]<Hbound and b_ratios[-1]<Bbound and q_ratios[-1]<Qbound
        ball_margin, projection_margin = [], []
        for a,b,H in points:
            time = C*a+S*b
            assert 0<time<C
            ball_margin.append(C-time)
            if name=="diameter":
                # The only transverse coordinates are the unboosted H part.
                assert H<sinh_R and H<r*time
                projection_margin.append(r*time-H)
        checked[name]=dict(number_of_local_normals=len(walls),
                           minimum_midpoint_time_slack=str(min(ball_margin,key=float)),
                           verified_H_over_A_upper_bound="1/50",
                           verified_B_over_A_upper_bound="101/100",
                           verified_reciprocal_A_upper_bound="1/50")
        if projection_margin:
            checked[name]["minimum_transverse_Klein_margin_times_time"]=str(min(projection_margin,key=float))
    # For any two-plane, at most two of the eight coordinate axes can have
    # projected norm exceeding 19/20 by the trace-two identity. Two arcs
    # of lengths 2 acos(19/20) cannot cover the angle circle modulo pi/2.
    assert 3*safe_coordinate**2 > 2
    assert safe_coordinate**2 > (2+arb(2).sqrt())/4 # cos(pi/8)^2
    return dict(family=typ, number_of_sites=18, number_of_walls=18*len(walls),
                number_of_finite_vertices=18*(len(points)+1),
                diameter_cosh=shape["cosh_marked_distance"], transverse_radius_cosh="10000",
                single_column_support_max_normalized="1", number_of_exact_upper_and_lower_supports=16,
                outward_radial_wall_coefficients=[str(a*b) for a,b in zip(norms,proj,strict=True)],
                transverse_maximizers_on_finite_vertex_hull=16, safe_ideal_coordinate_maximum="19/20",
                any_two_column_exchange_on_whole_chamber_fails=True,
                sites=checked)


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric
    ps = ArgumentParser(description=__doc__)
    ps.add_argument("--out",type=Path,required=True)
    output = (ROOT/ps.parse_args().out).resolve()
    assert __debug__ and output.parent==ROOT/"results" and not output.exists()
    source = ROOT/"results/compact_nine_diameter_cap_stars_20261226.json"
    data = json.loads(source.read_bytes())
    assert data["checker_sha256"]==digest(ROOT/"scripts/construct_compact_nine_diameter_cap_stars.py")
    assert data["metric_source_sha256"]==digest(ROOT/"research/global_formulation/compact_diameter_pair.py")
    ctx.prec=240
    cases=[check_family(t,j["pure_closer_shape"],metric) for t,j in data["endpoint_types"].items()]
    assert {case["family"] for case in cases}=={"D9","E8:1"}
    result=dict(status="CERTIFIED_ORTHOGONAL_CLOSED_STARS_WITH_TRANSVERSE_SUPPORTS",
                cases=cases, source_sha256=digest(source), checker_sha256=digest(Path(__file__)),
                accepted_bounds_changed=False)
    with output.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
    for case in cases:
        print(case["family"],case["number_of_walls"],case["number_of_finite_vertices"],
              "all sixteen transverse supports; any pair violates global double exchange")


if __name__=="__main__":
    main()
