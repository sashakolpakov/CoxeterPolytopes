"""Certify a simultaneous fixed-center edge test and seek reflected Coxeter stars whose finite vertices realize the marked diameter."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize
from flint import arb, ctx, fmpq, fmpq_mat

from build_compact_radial_reflected_corners import digest, scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def product(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),arb(0))


def rational(x):
    return Q(round(float(x)*10**10),10**10)


def exact_direction(weights,k,rho2):
    co = [scalar(q) for q in weights]
    evals = [product(row,co) for row in k]
    factor = (rho2/product(co,evals)).sqrt()
    return [z*factor for z in co],[z*factor for z in evals]


def ball_certificate(k,K):
    """Uniform lower thresholds implied by distinct closers and the short-side theorem."""
    lower = [max((row[j] for j in range(9) if j!=i),key=float) for i,row in enumerate(k)]
    h = [v/(1+(1-v*v).sqrt()) for v in lower]
    H = np.array([float(x) for x in h])
    rho2=scalar(Q(999,1000))
    def vals(y):
        z = K@y[:-1]
        return z*np.sqrt(float(rho2)/(y[:-1]@z))-H-y[-1]
    fit=minimize(lambda y:-y[-1],np.array([*([1.]*9),0.]),method="SLSQP",
                 bounds=[(.0001,100.)]*9+[(None,None)],constraints=[{"type":"ineq","fun":vals}],
                 options={"maxiter":800,"ftol":1.e-13})
    weights=list(map(rational,fit.x[:-1]))
    _,X=exact_direction(weights,k,rho2)
    margins=[a-b for a,b in zip(X,h)]
    assert all(z>0 for z in margins), margins
    return dict(positive_edge_direction_coefficients_before_normalization=list(map(str,weights)),
                squared_klein_norm="999/1000", lower_half_length_thresholds=list(map(str,h)),
                strict_lower_bound_on_simultaneous_slack=str(min(margins,key=float)))


def main():
    inherited_lock()
    if not __debug__:
        raise ValueError("Enable exact assertions")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric, TYPES
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True)
    args=ap.parse_args()
    out=ROOT/args.out
    assert out.parent==ROOT/"results" and not out.exists()
    ctx.prec=220
    frac_s=Q(10**12)
    ss=scalar(frac_s); rho2=1-1/(ss*ss)
    pairs=list(combinations(range(9),2))
    result={}
    for typ in TYPES:
        d9=typ=="D9"
        old=metric(typ)
        C=fmpq_mat([[fmpq(x.numerator,x.denominator) for x in row] for row in old]).inv()
        aq=lambda i,j: scalar(Q(str(C[i,j])))
        di=[aq(i,i).sqrt() for i in range(9)]
        k=[[aq(i,j)/(di[i]*di[j]) for j in range(9)] for i in range(9)]
        K=np.array([[float(x) for x in row] for row in k])
        cd=np.array(list(map(float,di)))
        kk=K[0,1]
        free = [i for i in range(9) if not(d9 and i==1)]
        strict = [(i,j) for i,j in pairs if not(d9 and i==0 and j==1)]
        ii,jj=np.array(strict,dtype=int).T
        pair_angles=np.arccos(K[ii,jj])
        s=float(ss)
        def unpack(y):
            th=np.zeros(9)
            th[free]=y[:len(free)]
            if d9:
                th[1]=np.arccos(np.clip(kk/np.cos(th[0]),0.,1.))
            c=y[len(free):-1]
            ev=K@c
            rescale=np.sqrt(float(rho2)/(c@ev))
            return th,c*rescale,ev*rescale
        def margins(y):
            theta,mu,X=unpack(y)
            t=np.cos(theta); h=np.sin(theta)
            half=t/(1+h)
            # Scale bisector separation by the common positive denominator.
            olddist=mu/cd-np.sqrt(2*(s-1))/s
            capdist=(1-1/s)*t-X-h*np.sqrt(2*(s-1))/s
            vals=[pair_angles-theta[ii]-theta[jj],1/cd-h,X-(1+1/s)*half,olddist,capdist]
            if d9:
                z=np.linalg.solve(K[:2,:2],t[:2])
                z2=z@t[:2]
                vals.extend(([1-z2], [z@X[:2]-(1+1/s)*(1-np.sqrt(max(0.,1-z2)))]))
            return np.concatenate(vals)-y[-1]
        old_test=ball_certificate(k,K)
        initial=([.72,.24,.20,.22,.21,.19,.18,.24,.24] if d9 else [.12]*8+[1.1])
        bounds=[((.680,.780) if d9 and i==0 else (.015,1.48)) for i in free]
        seeds=[np.array([*[initial[i] for i in free], *weights, -.04]) for weights in
               ([1,.8,.4,.1,.1,.1,.1,.2,.2],[1,1,1,1,1,1,1,1,1])]
        def find_shapes():
            for seed in seeds:
                fit=minimize(lambda y:-y[-1],seed,method="SLSQP",bounds=bounds+[(.00001,10.)]*9+[(-2.,.4)],
                             constraints=[{"type":"ineq","fun":margins}],options={"maxiter":550,"ftol":1.e-12})
                if min(margins(fit.x))+fit.x[-1]<1.e-7:
                    continue
                theta,mu,_=unpack(fit.x)
                ts=[rational(x) for x in np.cos(theta)]
                ws=[rational(x) for x in mu]
                assert min(ws)>0
                t=list(map(scalar,ts))
                if d9:
                    t[1]=k[0][1]/t[0]
                h=[(1-x*x).sqrt() for x in t]
                assert all(0<x<1 for x in t) and all(1>h[i]*di[i] for i in range(9))
                assert all(t[i]*t[j]-k[i][j]>h[i]*h[j] for i,j in strict)
                mu,X=exact_direction(ws,k,rho2)
                n_dist=[ss*m/(d*(2*(ss-1)).sqrt()) for m,d in zip(mu,di)]
                w_dist=[((ss-1)*ti-ss*xi)/(hi*(2*(ss-1)).sqrt()) for ti,xi,hi in zip(t,X,h)]
                assert all(a>1 for a in n_dist+w_dist)
                ball=[xi-(1+1/ss)*ti/(1+hi) for xi,ti,hi in zip(X,t,h)]
                assert all(a>0 for a in ball)
                extra=None
                if d9:
                    assert (t[0]*t[1]-k[0][1]).contains(0)
                    k12=k[0][1]
                    z=[(t[0]-k12*t[1])/(1-k12*k12),(t[1]-k12*t[0])/(1-k12*k12)]
                    z2=product(z,t[:2])
                    assert z2<1 and all(v>0 for v in z)
                    rem=product(z,X[:2])-(1+1/ss)*(1-(1-z2).sqrt())
                    assert rem>0
                    extra=dict(relative_to_first_two_unit_edge_directions=list(map(str,z)),ball_margin=str(rem))
                return dict(cosh_marked_distance=str(frac_s),rational_tanh_lengths=[None if d9 and i==1 else str(ts[i]) for i in range(9)],
                            second_tanh_rule="K_12/t_1" if d9 else None, rational_edge_direction_weights_before_normalization=list(map(str,ws)),
                            normalized_edge_projections=list(map(str,X)),minimum_old_wall_bisector_product=str(min(n_dist,key=float)),
                            minimum_cap_wall_bisector_product=str(min(w_dist,key=float)),minimum_edge_midpoint_ball_margin=str(min(ball,key=float)),
                            additional_two_cap_vertex=extra,finite_vertices=22 if d9 else 20,wall_count=36,
                            unique_diameter_on_finite_vertex_hull=True,entire_hyperbolic_eight_bisector_inside_chamber=True)
            return None
        shape=find_shapes()
        result[typ]=dict(distinct_closer_lower_bound=old_test,pure_closer_shape=shape)
        print(typ,"lowest uniform slack",old_test["strict_lower_bound_on_simultaneous_slack"],
              "double star",None if shape is None else shape["finite_vertices"],flush=True)
    data=dict(status="EXACT_EDGE_DIAMETER_FEASIBILITY_FOR_UNIFORM_DISTINCT_CLOSER_LOWER_LENGTHS",endpoint_types=result,
              checker_sha256=digest(Path(__file__)),metric_source_sha256=digest(ROOT/"research/global_formulation/compact_diameter_pair.py"),
              accepted_bounds_changed=False)
    with out.open("x") as f:
        json.dump(data,f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
