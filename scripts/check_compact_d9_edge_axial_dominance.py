"""Test whether each registered D9 half-edge law can be coupled below its axial projection."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
import json
import sys

from flint import arb,ctx,fmpq_mat
from check_compact_d9_axial_atom_support import ROOT,PARENT,N,conic,gate,inherited_lock,rat,q,ball,outside,trace_forms
sys.path.insert(0,str(ROOT))
from research.global_formulation.compact_half_edge_support import power_moments,support


def schur_min(A,b):
    n=len(b)
    best=Q(0)
    for k in range(1,n+1):
        for S in combinations(range(n),k):
            H=fmpq_mat([[rat(A[i][j]) for j in S] for i in S])
            if H.det()<=0: continue
            v=fmpq_mat([[rat(b[i])] for i in S])
            val=q((v.transpose()*H.solve(v))[0,0])
            best=max(best,val)
    return best


def bernstein_average(s,lo,hi):
    # For k=0,...,4 the nonnegative Bernstein polynomials on the supported interval
    # partition unity. Express the positive weight denominator D(w)=(1+w^2)^2
    # in this basis with coefficients d_k. All evaluations here are exact.
    D=[Q(1),0,Q(2),0,Q(1)]
    dt=hi-lo
    Dshift=[sum(D[n]*comb(n,j)*lo**(n-j)*dt**j for n in range(j,5)) for j in range(5)]
    d=[sum(Dshift[j]*Q(comb(k,j),comb(4,j)) for j in range(k+1)) for k in range(5)]
    assert min(d)>0
    values=[]
    for k in range(5):
        P=[Q(0)]*5
        for i in range(k+1):
            for j in range(5-k):
                P[i+j]+=Q(comb(4,k)*comb(k,i)*comb(4-k,j),1)*(-lo)**(k-i)*hi**(4-k-j)*(-1)**j/dt**4
        avg=sum(P[i]*s[i] for i in range(5));shift=sum(P[i]*s[i+1] for i in range(5))
        assert avg>=0 and lo*avg<=shift<=hi*avg
        values.append((d[k]*avg,d[k]*shift))
    assert sum(z for z,u in values)==1
    return values


def price(raw,C,i,supports):
    x=lambda k:Q(raw[k])
    s=power_moments(Q(1),x(f"W_D9_{i}"),x(f"T_D9_{i}"),x(f"Y_D9_{i}"),
                    x(f"time_product_D9_{i}_{i}"),x(f"angle_third_D9_{i}"))
    W=x(f"W_D9_{i}")
    wlo,whi=supports["D9",i]
    # Inward unit dual projections x may exceed the half-edge upper bound.
    # All x<=1 and x0<=sqrt(79/128) by the pure first cap.
    xhi=outside(ball(Q(79,128)).sqrt(),True) if i==0 else Q(1)
    # The raw axial means have irrational normalization at some axes. Use outward rational bounds.
    first=sum(C[i][j]*x(f"flow_D9_height_{j}") for j in range(N))
    xb=ball(first)/ball(C[i][i]).sqrt()
    xlo,xup=outside(xb),outside(xb,True)
    x2=sum(C[i][j]*C[i][k]*x(f"flow_D9_square_{min(j,k)}_{max(j,k)}")
           for j in range(N) for k in range(N))/C[i][i]
    s6lo=schur_min([[s[j+k] for k in range(3)] for j in range(3)],s[3:6])
    h=[-s[j+2]+(wlo+whi)*s[j+1]-wlo*whi*s[j] for j in range(4)]
    s6hi=(wlo+whi)*s[5]-wlo*whi*s[4]-schur_min([[h[0],h[1]],[h[1],h[2]]],h[2:4])
    assert s6lo<=s6hi
    w2lo=s[2]+2*s[4]+s6lo;w2hi=s[2]+2*s[4]+s6hi
    # w<=x implies (x+w)(x-w) lies in [2 wlo, xhi+whi]*(x-w).
    price_low=x2-w2lo-2*wlo*(xlo-W)
    price_hi=(xhi+whi)*(xup-W)-x2+w2hi
    atoms=bernstein_average(s,wlo,whi)
    assert sum(z for v,z in atoms)==W
    best=None
    for j in range(101):
        cut=wlo+(whi-wlo)*Q(j,100)
        lower=sum(max(0,z-cut*v) for v,z in atoms)
        # By Cauchy and the upper chord on [wlo,xhi], since x>=wlo.
        rad=x2-2*cut*xlo+cut*cut
        assert rad>=0
        upper=min((xup-cut+outside(ball(rad).sqrt(),True))/2,
                  (xup-wlo)*(xhi-cut)/(xhi-wlo) if cut<=xhi else Q(0))
        slack=upper-lower
        if best is None or slack<best[0]:
            best=(slack,cut,lower,upper)
    return dict(half_edge_mean=W,axial_mean_interval=[xlo,xup],axial_square=x2,half_edge_square_interval=[w2lo,w2hi],
                lower_square_dominance_slack=price_low,upper_square_dominance_slack=price_hi,
                minimum_stop_loss_slack=best[0],stop_loss_cut=best[1],half_edge_stop_loss_lower=best[2],axial_stop_loss_upper=best[3])


def main():
    inherited_lock();ctx.prec=256;sys.set_int_max_str_digits(200000)
    p=ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out=(ROOT/a.out).resolve();assert __debug__ and out.is_relative_to(ROOT/"results") and not out.exists()
    rc=json.loads((PARENT/"result.json").read_bytes());raw=json.loads((PARENT/"original_point.exact.json").read_bytes())
    assert rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    C=trace_forms()[2]["D9"];bounds=support()
    results={i:price(raw,C,i,bounds) for i in range(N)}
    bad=[(i,k) for i,d in results.items() for k in ("lower_square_dominance_slack","upper_square_dominance_slack","minimum_stop_loss_slack") if d[k]<0]
    sources=[PARENT/"result.json",PARENT/"original_point.exact.json",Path(__file__),ROOT/"research/global_formulation/compact_d9_edge_axial_dominance.md",
             ROOT/"research/global_formulation/compact_half_edge_support.py",ROOT/"research/global_formulation/compact_half_edge_support.md",
             ROOT/"research/global_formulation/compact_d9_opening_rows.md"]
    conic.write_json(out,dict(status="EXACT_D9_EDGE_AXIAL_STOCHASTIC_DOMINANCE_PRICING",
        axes=results,violations=bad,parent_point_sha256=rc["point_sha256"],
        source_sha256={str(f.resolve().relative_to(ROOT)):gate.file_digest(f) for f in sources},accepted_bounds_changed=False))
    print("D9 axial/edge dominance violations",bad,"axis 2",[(k,float(results[1][k])) for k in
          ("lower_square_dominance_slack","upper_square_dominance_slack","minimum_stop_loss_slack")],flush=True)


if __name__=="__main__":main()
