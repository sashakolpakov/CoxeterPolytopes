"""Compulsory clipped points and a mixed three-wall vertex at two central D6 laws."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from . import compact_mixed_singleton_owners as base
from .compact_distances import root


NOTE = "research/global_formulation/compact_central_singleton_owners.md"
SINGLE = Q(7, 11)
D6 = tuple(base.T * Q(3, 11) * k for k in (2, 4, 6, 8, 4, 4))
CONFIGS = {
    "balanced2": ((Q(1, 3), Q(2, 3), Q(2, 3)), (Q(198,1000), Q(412,1000)),
                  (Q(432,1000), Q(742,1000)), (Q(48,100), Q(111,100))),
    "newSingletonWalls1": (base.O, (Q(295,1000), Q(381,1000)),
                           (Q(583,1000), Q(697,1000)), (Q(721,1000), Q(976,1000))),
}


def squares(o):
    for field, value in (("a", base.A), ("b", base.A), (1, base.R)):
        yield base.EPS, {field: 1, 0: -value}
    for tag in ("x", "y"):
        for k, value in enumerate(D6):
            yield base.EPS, {f"{tag}{k}": 1, 0: -value}
        yield base.EPS, {0: -base.T*SINGLE, **{f"{tag}{k}": v for k,v in enumerate(o,6)}}
    for i,j in combinations(range(9),2):
        yield Q(1,10), {f"c{i}_{j}": 1, 0: -Q(int((i,j) in base.BONDS),2)}


def build(parent):
    allowed = set(parent["variables"])
    out = []
    for typ in combinations_with_replacement(base.TYPES, 2):
        coord = base.moments(typ)
        for name, (o, _, __, ___) in CONFIGS.items():
            row = defaultdict(Q, {coord(0,0): -1})
            for radius, form in squares(o):
                for i, a in form.items():
                    for j, b in form.items():
                        row[coord(i,j)] += Q(a*b)/radius**2
            row = {k:v for k,v in row.items() if v}
            assert row.keys() <= allowed
            tag = "_".join(typ).replace(":", "_")
            out.append(dict(name=f"central_mixed_singletons_{name}_{tag}", entries=[[row]]))
    return out


def mixed_vertex_intervals():
    u, v = root(Q(17)), root(Q(17), True)
    zm,zp=(1+u)/8,(1+v)/8
    sm,sp=root(zm),root(zp,True)
    cm,cp=root(Q(3,4)+zm),root(Q(3,4)+zp,True)
    x6=(root(1/(1+4*zp)),root(1/(1+4*zm),True))
    x8=(root(zm/(1+zm)),root(zp/(1+zp),True))
    x7=((sm-x8[1]/2)/cp,(sp-x8[0]/2)/cm)
    assert x7[0]>0 and x8[0]>x7[1]/(2*cm)
    return [x6,x7,x8]


def control(name):
    o, (g0,g1), (u0,u1), (s0,s1) = CONFIGS[name]
    assert sum(v*v for v in o)==1
    am,ap=base.A-base.EPS, base.A+base.EPS
    rm,rp=base.R-base.EPS, base.R+base.EPS
    lm,lp=2*base.T*SINGLE-2*base.EPS,2*base.T*SINGLE+2*base.EPS
    z=[2*v for v in D6]
    gram_z=[z[k]-sum((z[j]/2 for j in range(6) if tuple(sorted((j,k))) in base.BONDS),Q(0))
            for k in range(6)]
    assert gram_z==[0,0,0,2*base.T*Q(3,11),0,0]
    energy=sum(a*b for a,b in zip(z,gram_z,strict=True))
    assert energy==4*base.T**2*(1-SINGLE**2)
    H=(2*ap)**2-2*rm**2-2*rm-energy+4*base.EPS*sum(map(abs,gram_z))-lm**2
    J=(2*base.EPS)**2+2*rp-2*rm**2
    assert 0<H<Q(201,10**6) and 0<J<Q(201,10**6)
    constant=2*am**2-2*rp*ap**2-(1+rp)*J/2
    quadratic=(1-rp)/2
    cap_bounds=[]
    for oi,g,u,s in zip(o,(g0,g1,g1),(u0,u1,u1),(s0,s1,s1),strict=True):
        rr=root((1-oi*oi)*H,True)
        lo,hi=lm*oi-rr,lp*oi+rr
        assert lo/(2*ap)>g and constant>quadratic*hi**2
        cap=2*ap*hi/(constant+quadratic*hi**2)
        assert 0<cap<u and u*u<s*s/(1+s*s)
        cap_bounds.append(dict(lower_g=g,upper_tanh=cap,coarse_tanh=u,coarse_sinh=s))
    assert all((v-base.EPS)/ap>Q(544,1000) for v in D6)
    assert g0/u0+g1/u1>1 and 2*g1/u1>1
    assert s0*s0*(1-g0/u0)**2/2 < Q(272,1000)**2
    assert s0*s0*Q(3,4)<1/(4*u1*u1)
    assert s1*s1*Q(3,4)<1/(4*u0*u0)
    assert (s0*s1)**2<Q(1,2)
    if name=="balanced2":
        assert s1*s1*Q(3,4)<1/(4*s0*s0)
    else:
        assert s1*s1/2<1/(4*s0*s0)
        assert u1*u1<Q(1,2) and s1<1
    clip=Q(6435,10000)
    assert (1+clip**2)**2<2 and 2*clip*u1<1
    tests={"pure_clipped": [(Q(0),Q(0)),(clip,clip),(clip,clip)]}
    if name=="newSingletonWalls1":
        tests["mixed_finite_vertex"]=mixed_vertex_intervals()
    margins={}
    for label,ranges in tests.items():
        nlo=sum(v[0]**2 for v in ranges)
        nhi=sum(v[1]**2 for v in ranges)
        assert 0<nlo<=nhi<1
        olo=sum(v[0]*oi for v,oi in zip(ranges,o,strict=True))
        ohi=sum(v[1]*oi for v,oi in zip(ranges,o,strict=True))
        perp=root((nhi-olo**2)*H,True)
        lo,hi=lm*olo-perp,lp*ohi+perp
        assert lo>0
        margin=(2*am**2-2*rp*ap**2)*nlo+(1-rp)*lo**2/2-(1+rp)*J*nhi/2-2*ap*hi
        assert margin>0,(name,label,margin)
        margins[label]=dict(coordinate_intervals=ranges, norm_squared_interval=[nlo,nhi],
                            projection_comparison_lower=margin)
    return dict(tanh_control=cap_bounds, residual_sum_norm_squared_upper=H,
                difference_norm_squared_upper=J, compulsory_point_margins=margins)
