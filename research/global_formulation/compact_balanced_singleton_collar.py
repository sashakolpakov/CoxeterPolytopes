"""A simultaneous constraint on all singleton allocations with small dispersion."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement

from . import compact_cross_component_collar as collar
from . import compact_mixed_singleton_owners as base
from .compact_distances import root


NOTE="research/global_formulation/compact_balanced_singleton_collar.md"
H=Q(224,10**6)
CENTRAL=Q(21815,10000)
WIDTH=Q(25,10000)
MU=Q(3682,10000)


def terms():
    for field,value in (("a",base.A),("b",base.A),(1,base.R)):
        yield 1/base.EPS**2,{field:1,0:-value}
    for i,j in combinations(range(9),2):
        yield Q(100),{f"c{i}_{j}":1,0:-Q(int((i,j) in base.BONDS),2)}
    yield 1/WIDTH**2,{0:-CENTRAL,"x3":1,"y3":1}
    yield 1/collar.DUAL_RADIUS**2,{0:-collar.DUAL_CENTER,
                                  "x0":1/collar.scale(0),"y0":1/collar.scale(0)}
    for i in (6,7,8):
        yield 1/H,{f"{tag}{j}":Q(i==j)-Q(1,3) for j in (6,7,8) for tag in ("x","y")}


def build(variables):
    blocks=[]
    for typ in combinations_with_replacement(base.TYPES,2):
        coord=base.moments(typ)
        name="_".join(typ).replace(":","_")
        row=defaultdict(Q,{coord(0,0):-1})
        for scale,form in terms():
            for i,a in form.items():
                for j,b in form.items():
                    row[coord(i,j)]+=scale*a*b
        row={k:v for k,v in row.items() if v}
        assert row.keys()<=variables
        blocks.append(dict(name="balanced_triplet_collar_"+name,entries=[[row]]))
    return blocks


def proof():
    prior=collar.proof()
    am,ap=base.A-base.EPS,base.A+base.EPS
    rm,rp=base.R-base.EPS,base.R+base.EPS
    J=prior["squared_endpoint_difference_upper"]
    A=2*am*am-2*rp*ap*ap-(1+rp)*J/2
    B=(1-rp)/2
    max_total=(2*ap)**2-2*rm**2-2*rm
    assert max_total-(CENTRAL-WIDTH)**2/8 < 3*MU**2
    def cap(s):return 2*ap*s/(A+B*s*s)
    def ratio(s):return (A+B*s*s)/(4*ap**2)
    D=root(2*H/3,True)
    assert A>B*(MU+D)**2 and MU>D
    T=cap(MU+D)
    xmax=Q(89,100)
    assert T*T<xmax*xmax/(1+xmax*xmax)
    assert cap(Q(1,10))<Q(21,100) and ratio(0)+ratio(Q(1,10))>1
    assert prior["D6_tanh_upper"]**2<Q(1,2)
    bounds=[]
    for j in range(128):
        low=D*(-128+2*j)/128
        high=D*(-126+2*j)/128
        closest=0 if low<=0<=high else min(abs(low),abs(high))
        rad=(H-Q(3,2)*closest**2)/2
        if rad<0:continue
        si,sj=MU+high,MU-low/2+root(rad,True)
        assert A>B*max(si,sj)**2
        u,v=cap(si),cap(sj)
        assert 0<u<1 and 0<v<1
        product2=u*u*v*v/(1-u*u)
        assert 3*product2<1,(j,product2)
        bounds.append(product2)
    assert len(bounds)>=126
    # The order-five squared cosine is >13/20, and the true cosine >.8.
    assert (8*Q(13,20)-3)**2<5 and xmax**4 < Q(13,20)
    clip=Q(6435,10000)
    assert (1+clip*clip)**2<2 and 2*clip*T<1
    norm=2*clip*clip
    K=2*clip*(MU+D)
    assert 0<norm<1 and K*(1-rp)<2*ap
    margin=(2*am**2-2*rp*ap**2)*norm+(1-rp)*K*K/2-2*ap*K-(1+rp)*J*norm/2
    assert margin>0
    return dict(singleton_variance_bound=H,D6_height_floor=CENTRAL-WIDTH,
                singleton_mean_upper=MU,singleton_coordinate_upper=MU+D,
                single_axis_tanh_upper=T,single_axis_sinh_upper=xmax,
                joint_branch_intervals=len(bounds),maximum_contact_product_squared=max(bounds),
                all_squared_contact_bounds=bounds,contact_product_squared_threshold=Q(1,3),
                long_tip_tanh_upper=prior["D6_tanh_upper"],compulsory_diagonal=clip,
                squared_Klein_norm=norm,sum_projection_upper=K,transverse_increase_lower=margin)
