"""Price fixed-dimensional directional restrictions against the registered diameter moments."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from math import gcd, lcm
from pathlib import Path
import sys

from flint import fmpq_mat
import numpy as np
from scipy.optimize import linprog

from check_compact_diameter_interior_edge_probes import build_forms, rational, sqrt_upper
from solve_compact_distance_lp import ROOT, inherited_lock


def primitive(v):
    scale = lcm(*(a.denominator for a in v))
    z = tuple(int(a*scale) for a in v)
    d = gcd(*z)
    return tuple(a//d for a in z)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def axes(C):
    n = len(C)
    return [tuple(int(i==j) for j in range(n)) for i in range(n)]


def quadratic(C,v):
    return sum(a*dot(row,v) for a,row in zip(v,C,strict=True))


def controls(C):
    n = len(C)
    e = axes(C)
    rows = []
    # The unit height vector is obtained by dividing by sqrt(1-r^2).
    # For 0<=r<=1/11, its two opening upper bounds may be enlarged by 201/200.
    for i,cap,U in ((0,C[0],sqrt_upper(Q(79,64))*Q(201,200)),
                    (1,e[1],Q(21,50)*Q(201,200))):
        assert cap[i]>0 and cap[i]**2>U**2*C[i][i]
        row = [Q(0)]*n
        row[i] = -1
        for j in range(n):
            if i==j:
                continue
            def violates(k):
                c = cap[i]*k+cap[j]
                norm2 = C[i][i]*k*k + 2*C[i][j]*k+C[j][j]
                return c>=0 and c*c>=U*U*norm2
            assert not violates(0)
            den = 10**8
            lo,hi = 0,den
            while not violates(Q(hi,den)):
                hi *= 2
            while hi-lo>1:
                mid = (lo+hi)//2
                if violates(Q(mid,den)):
                    hi = mid
                else:
                    lo = mid
            row[j] = Q(hi,den)
        rows.append(primitive(row))
    # A guaranteed lower height against a unit edge gives linear homogeneous
    # cuts by taking the scalar product in the direction of any nonzero ray.
    for i,lower in [(0,Q(2928,10000)),(1,Q(313,1000))]:
        # The endpoint probe gives (C f)_i >= C_ii*lower.
        bound = C[i][i]*lower
        for v in e:
            den = sqrt_upper(quadratic(C,v))
            rows.append(primitive([C[i][j]-bound*dot(C[j],v)/den for j in range(n)]))
    return rows


def clip(rays, coeff, index):
    old = list(rays)
    signs = [dot(coeff,ray) for ray in old]
    if min(signs)>=0:
        return rays
    # Face incidences are exact. Two different extreme rays are adjacent
    # precisely when their smallest common face contains no third ray.
    masks = [rays[r] for r in old]
    result = {r:m|(1<<index) if s==0 else m for r,m,s in zip(old,masks,signs,strict=True) if s>=0}
    for i,s in enumerate(signs):
        if s<=0:
            continue
        for j,t in enumerate(signs):
            if t>=0:
                continue
            common = masks[i]&masks[j]
            if any(k not in (i,j) and (common&m)==common for k,m in enumerate(masks)):
                continue
            ray = primitive([s*b-t*a for a,b in zip(old[i],old[j],strict=True)])
            result[ray] = common|(1<<index)
    return result


def direction_tests(C,geom):
    e = axes(C)
    rays = {v:511^(1<<i) for i,v in enumerate(e)}
    constraints = list(geom)
    for i,row in enumerate(constraints):
        rays = clip(rays,row,9+i)
    # Refine each lower height at the violating rays. All inequalities
    # remain necessary without assuming the list describes the exact support.
    for _ in range(2):
        add = []
        for ray in rays:
            n = sqrt_upper(quadratic(C,ray))
            for i,k in [(0,Q(2928,10000)),(1,Q(313,1000))]:
                row = primitive([C[i][j]-C[i][i]*k*dot(C[j],ray)/n for j in range(9)])
                if dot(row,ray)<0 and row not in add:
                    add.append(row)
        # Bounded selection of tangent directions. Every omitted candidate
        # enlarges the outer cone; all original edges of the cone are kept.
        for row in add[:5]:
            rays = clip(rays,row,9+len(constraints))
            constraints.append(row)
    return list(rays),constraints


def price(C,cell,x):
    ixs = cell["f"]
    coord = cell["coord"]
    original,_ = build_forms(("D9","D9"),(C,C))
    hull,rows = direction_tests(C,controls(C))
    weights = {**original}
    caprows = {}
    for j,row in enumerate(rows):
        key = "homogeneous_opening_"+str(j)
        caprows[key] = {idx:Q(w,max(map(abs,row))) for idx,w in zip(ixs,row,strict=True) if w}
    weights.update(caprows)
    W = fmpq_mat([[rational(Q(vals.get(i,0))) for i in range(101)] for vals in weights.values()])
    M = fmpq_mat([[x[coord(i,j)] for j in range(101)] for i in range(101)])
    Y = W*M
    norms = [sqrt_upper(quadratic(C,v),10**8) for v in hull]
    D = np.asarray([[float(Q(x)/n) for x in v] for v,n in zip(hull,norms,strict=True)])
    # q is a rational majorant of the norm on every ray, hence on the cone.
    # Each proposal is rigorously repaired by the same additive rational shift.
    cuts = {}
    for k,label in enumerate(weights):
        load = [Q(str(Y[k,idx])) for idx in ixs]
        sz = max(map(abs,load))
        if not sz:
            continue
        opt = linprog([float(t/sz) for t in load],A_ub=-D,b_ub=-np.ones(len(hull)),
                      bounds=[(-100,100)]*9,method="highs")
        if not opt.success:
            continue
        coeff = [Q(round(t*10**6),10**6) for t in opt.x]
        shift = max([Q(0)]+[(n-dot(v,coeff))/sum(v) for v,n in zip(hull,norms,strict=True)])
        coeff = tuple(a+shift for a in coeff)
        if coeff in cuts:
            continue
        assert all(dot(v,coeff)>=n for v,n in zip(hull,norms,strict=True))
        cuts[coeff]=label
    weights2 = {**caprows,**{f"opening_sphere_{j}":{0:Q(-1),1:Q(1,11),**dict(zip(ixs,a,strict=True))}
                                for j,a in enumerate(cuts)}}
    N = fmpq_mat([[rational(Q(v.get(i,0))) for i in range(101)] for v in weights2.values()])
    tested = N*Y.transpose()
    out = []
    for i,k in enumerate(weights2):
        for j,l in enumerate(weights):
            v = tested[i,j]
            if v<0:
                out.append((float(v),k,l,str(v)))
    # Include the diagonal-cone test after weighting by each new factor.
    Y2 = N*M
    CM = fmpq_mat([[rational(a) for a in row] for row in C])
    for i,k in enumerate(weights2):
        for side in (cell["f"],cell["g"]):
            v = fmpq_mat([[Y2[i,j] for j in side]])
            t = Y2[i,0]**2-Y2[i,1]**2-(v*CM*v.transpose())[0,0]
            if t<0 or Y2[i,0]<0:
                out.append((float(t),k,"weighted_sphere_"+str(side[0]),str(t)))
    return dict(extreme_ray_count=len(hull),homogeneous_constraints=rows,
                norm_majorants={f"opening_sphere_{j}":list(map(str,a)) for j,a in enumerate(cuts)},
                tested_products=tested.nrows()*tested.ncols(),tested_weighted_cones=2*N.nrows(),
                negative_count=len(out),worst=[dict(row=k,weight=l,gap=v) for _,k,l,v in sorted(out)[:8]])


def main():
    inherited_lock()
    sys.set_int_max_str_digits(500000);sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_diameter_pair as pair,compact_nine_traces as traces,conic,solver_gate as gate
    p=ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args();out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or out.parent!=ROOT/"results":
        raise ValueError("Use a fresh output in results.")
    model=ROOT/"results/compact_distance_20261223/n9/radialSphere1sdp"
    mh=gate.file_digest(model/"model.json")
    gate.check_registered_input(mh,model/"registration/result.json")
    C=traces.trace_forms()[2]["D9"]
    cell=pair.cell("diameter_D9_D9",pair.metric("D9"),C,pair.metric("D9"),C,True,("D9","D9"))
    data={}
    for path in ("sphereSupported1","primal1"):
        rec=json.loads((model/path/"result.json").read_bytes())
        raw=json.loads((model/path/"original_point.exact.json").read_bytes())
        assert rec["model_sha256"]==mh and conic.digest_bytes(conic.canonical(raw))==rec["point_sha256"]
        point={k:rational(Q(v)) for k,v in raw.items()}
        data[path]=dict(point_sha256=rec["point_sha256"],**price(C,cell,point))
        print(path,data[path]["extreme_ray_count"],"rays;",len(data[path]["norm_majorants"]),"majorants;",
              data[path]["negative_count"],"negative tests",flush=True)
    with out.open("x") as f:
        json.dump(dict(cases=data,model_sha256=mh,checker_sha256=gate.file_digest(Path(__file__))),f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
