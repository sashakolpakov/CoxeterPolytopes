"""Construct mutually compatible perpendicular mirrors on second edges of the calibrated stars."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq, fmpq_mat
import numpy as np

from build_compact_radial_reflected_corners import digest, scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def candidates(family, shape, metric):
    gram = metric(family)
    inv = fmpq_mat([[fmpq(x.numerator,x.denominator) for x in row] for row in gram]).inv()
    inv = [[scalar(Q(str(inv[i,j]))) for j in range(9)] for i in range(9)]
    diag = [inv[i][i].sqrt() for i in range(9)]
    K = [[x/(diag[i]*diag[j]) for j,x in enumerate(row)] for i,row in enumerate(inv)]
    t = [scalar(Q(x)) if x is not None else None for x in shape["rational_tanh_lengths"]]
    if family=="D9":
        t[1] = K[0][1]/t[0]
    h = [(1-z*z).sqrt() for z in t]
    co = [scalar(Q(x)) for x in shape["rational_edge_direction_weights_before_normalization"]]
    proj = [sum(x*y for x,y in zip(row,co,strict=True)) for row in K]
    mag = sum(x*y for x,y in zip(co,proj,strict=True)).sqrt()
    proj = [x/mag for x in proj]
    C = arb(10000)
    S = (C*C-1).sqrt()
    germs = {}
    for i in range(9):
        for j in range(9):
            if i==j or (family=="D9" and {i,j}=={0,1}):
                continue
            k = K[i][j]
            b = (1-k*k).sqrt()
            # P and Y are the evaluations of the first neighbor p_i and
            # its unit tangent (u_j-k u_i)/b on each nonretained old wall.
            P = [-t[i]/(h[i]*diag[i]),arb(0)]
            Y = [k/(b*diag[i]),-1/(b*diag[j])]
            for z in range(9):
                if z!=i:
                    P.append((t[i]*K[i][z]-t[z])/(h[i]*h[z]))
                    Y.append((K[j][z]-k*K[i][z])/(b*h[z]))
            assert all(x+y<0 for x,y in zip(P,Y,strict=True))
            germs[i,j] = (P,Y)
    labels = sorted(germs)

    # A rational sinh(second length) specifies an exact unit normal.
    def test(i,j,q,central):
        k = K[i][j]
        b = (1-k*k).sqrt()
        c = (1+q*q).sqrt()
        P,Y = germs[i,j]
        if not all(q*x+c*y < -1 for x,y in zip(P,Y,strict=True)):
            return None
        # The spatial coefficients of q p_i+c y in the unit edge basis.
        spatial = {i:q*t[i]/h[i]-c*k/b,j:c/b}
        time = q/h[i]
        inward = sum(x*proj[l] for l,x in spatial.items())
        A,B = C*time-S*inward,S*time-C*inward
        H2 = 1+time*time-inward*inward
        if not (A>50 and 0<B<scalar(Q(101,100))*A and H2*2500<A*A):
            return None
        yp = (proj[j]-k*proj[i])/b
        endpoint_time = (C-S*t[i]*proj[i])*c/h[i]-S*q*yp
        if central and not endpoint_time<C:
            return None
        return (time,spatial,endpoint_time/C)

    def prod(u,v):
        return -u[0]*v[0]+sum(x*y*K[i][j] for i,x in u[1].items() for j,y in v[1].items())

    run = {}
    for central in (True,False):
        pool = {}
        if central:
            qs = np.linspace(.005,100.,20000)
        else:
            qs = np.array([10.**k for k in (1,2,3,4,5,6)])
        cs = np.sqrt(1+qs*qs)
        for i,j in labels:
            P,Y = germs[i,j]
            valid = np.all(np.array([float(x)*qs+float(y)*cs < -1.00000001
                            for x,y in zip(P,Y,strict=True)]),axis=0)
            if central:
                k = K[i][j]
                b = (1-k*k).sqrt()
                yp = (proj[j]-k*proj[i])/b
                valid &= float((1-S/C*t[i]*proj[i])/h[i])*cs-float(S/C*yp)*qs < .9999999
            hits = np.where(valid)[0]
            for a in hits[::-1]:
                exact = Q(round(float(qs[a])*1000),1000)
                wall = test(i,j,scalar(exact),central)
                if wall is not None:
                    pool[i,j] = (exact,wall)
                    break
        # Order by conflicts and keep only mutually ultraparallel new walls.
        bad = {u:set() for u in pool}
        for a,b in combinations(pool,2):
            if not prod(pool[a][1],pool[b][1]) < -1:
                bad[a].add(b)
                bad[b].add(a)
        selected = []
        left = set(pool)
        while left:
            a = min(left,key=lambda j:(len(left & bad[j]),j))
            selected.append(a)
            left -= bad[a]|{a}
        rows = [{"first_axis":i+1,"second_axis":j+1,"second_length_sinh":str(pool[i,j][0]),
                 "endpoint_midpoint_cosh_over_central":str(pool[i,j][1][2])}
                for i,j in sorted(selected)]
        run["inside_midpoint_ball" if central else "without_radius_bound"] = dict(
            individual_options=len(pool),simultaneous=len(rows),walls=rows)
    return dict(unfinished_germs=len(labels),**run)


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric
    p = ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    out = (ROOT/p.parse_args().out).resolve()
    if not __debug__ or out.exists() or out.parent!=ROOT/"results":
        raise ValueError("Use fresh research output and enable assertions")
    source = ROOT/"results/compact_nine_diameter_cap_stars_20261226.json"
    data = json.loads(source.read_bytes())
    assert data["checker_sha256"]==digest(ROOT/"scripts/construct_compact_nine_diameter_cap_stars.py")
    assert data["metric_source_sha256"]==digest(ROOT/"research/global_formulation/compact_diameter_pair.py")
    ctx.prec = 256
    cases = {}
    for family,row in data["endpoint_types"].items():
        cases[family] = r = candidates(family,row["pure_closer_shape"],metric)
        print(family,"inside",r["inside_midpoint_ball"]["simultaneous"],
              "unrestricted",r["without_radius_bound"]["simultaneous"],"of",r["unfinished_germs"],flush=True)
    out.write_text(json.dumps(dict(source_sha256=digest(source),checker_sha256=digest(Path(__file__)),
                                   cases=cases),indent=2)+"\n")


if __name__=="__main__":
    main()
