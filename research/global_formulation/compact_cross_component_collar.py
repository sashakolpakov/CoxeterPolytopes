"""A simultaneous singleton–D6 edge collar at any fixed-nine transverse maximum."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import isqrt

from . import compact_mixed_singleton_owners as base

NOTE = "research/global_formulation/compact_cross_component_collar.md"
DIAGONALS = (2, 4, 6, 8, 3, 3)
SINGLE_CENTER, SINGLE_RADIUS = Q(21,100), Q(1,40)
DUAL_CENTER, DUAL_RADIUS = Q(39,100), Q(13,1000)


def scale(k):
    return Q(isqrt(10**8*DIAGONALS[k]),10**4)


def terms(i,k):
    for field, center in (("a",base.A),("b",base.A),(1,base.R)):
        yield base.EPS,{field:1,0:-center}
    for j,l in combinations(range(9),2):
        yield Q(1,10),{f"c{j}_{l}":1,0:-Q(int((j,l) in base.BONDS),2)}
    yield SINGLE_RADIUS,{f"x{i}":1,f"y{i}":1,0:-SINGLE_CENTER}
    yield DUAL_RADIUS,{f"x{k}":1/scale(k),f"y{k}":1/scale(k),0:-DUAL_CENTER}


def build(variables):
    blocks=[]
    for typ in combinations_with_replacement(base.TYPES,2):
        name="_".join(typ).replace(":","_")
        moment=base.moments(typ)
        for i in range(6,9):
            for k in range(6):
                row=defaultdict(Q,{moment(0,0):-1})
                for radius,form in terms(i,k):
                    for a,u in form.items():
                        for b,v in form.items():
                            row[moment(a,b)]+=Q(u*v)/radius**2
                row={m:c for m,c in row.items() if c}
                assert row.keys()<=variables
                blocks.append(dict(name=f"cross_component_collar_{name}_{i}_{k}",entries=[[row]]))
    return blocks


def proof():
    from flint import fmpq_mat
    G=fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in base.BONDS),2))
                 for j in range(6)] for i in range(6)])
    C=G.inv()
    assert tuple(int(C[j,j]) for j in range(6))==DIAGONALS
    assert all(C[k,j]>=0 for k in range(6) for j in range(6))
    # P_D<1 permits precisely one simple retained D6 bond, at diagonal 2 or 3.
    tails={Q(d,4) for d in DIAGONALS if d<4}
    assert tails=={Q(1,2),Q(3,4)} and min(DIAGONALS)*Q(1,2)>=1
    assert min(tails)*2>=1
    possible={p+s for p in tails for s in (Q(0),Q(1,4)) if p+s<1}
    assert possible==tails and min(tails)+Q(1,2)>=1
    # Strictly above the two release thresholds, the next cosine squares are
    # cos²(pi/5)=(3+sqrt(5))/8 and 1/2, respectively.
    assert (8*Q(163,250)-3)**2<5
    assert Q(163,250)/(1-Q(1,2))-1>Q(55,100)**2 and Q(1,2)/(1-Q(3,4))-1>Q(55,100)**2
    assert all(0<scale(k) and scale(k)**2<=DIAGONALS[k] for k in range(6))
    am,ap=base.A-base.EPS,base.A+base.EPS
    rm,rp=base.R-base.EPS,base.R+base.EPS
    difference=(2*base.EPS)**2+2*rp-2*rm**2
    A=2*am**2-2*rp*ap**2-(1+rp)*difference/2
    B=(1-rp)/2
    assert A>0 and B>0 and ap<1
    def ratio(y):return (A+B*y*y)/(4*ap**2)
    def cap(y):return 2*ap*y/(A+B*y*y)
    low,high=SINGLE_CENTER-SINGLE_RADIUS,SINGLE_CENTER+SINGLE_RADIUS
    dual=DUAL_CENTER+DUAL_RADIUS
    assert low>0 and A>B*max(high,dual)**2
    T,U=cap(high),cap(dual)
    x,z=Q(1,2),Q(98,100)
    assert T*T<x*x/(1+x*x) and U*U<z*z/(1+z*z)
    rho=ratio(low)
    assert 0<rho<1 and ratio(0)+rho>1
    assert x*x*Q(3,4)<Q(1,4) and x*z<Q(1,2)
    return dict(squared_endpoint_difference_upper=difference,
                singleton_coordinate=[low,high],other_unit_direction_upper=dual,
                singleton_tanh_upper=T,D6_tanh_upper=U,
                singleton_sinh_upper=x,D6_sinh_upper=z,possible_core_retention_costs=sorted(possible),
                singleton_mass_ratio_lower=rho,other_singleton_ratio_lower=ratio(0),
                exact_sinh_product_upper=x*z,geometric_sinh_product_lower=Q(1,2))
