"""An open set of marked first and second moments with no compact three-owner geometry."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from . import compact_mixed_singleton_owners as old
from .compact_central_singleton_owners import mixed_vertex_intervals
from .compact_distances import root


NOTE="research/global_formulation/compact_singleton_owner_neighborhood.md"
H=Q(6,10000)
GD=Q(3,5)
E=old.SINGLE*old.T
AP=old.A+old.EPS


def terms():
    for k,value in (("a",old.A),("b",old.A),(1,old.R)):
        yield 1/old.EPS**2,{0:-value,k:1}
    for i,j in combinations(range(9),2):
        yield Q(100),{0:-Q(int((i,j) in old.BONDS),2),f"c{i}_{j}":1}
    axial={f"{tag}{i}":oi for i,oi in enumerate(old.O,6) for tag in ("x","y")}
    yield 1/old.EPS**2,{0:-2*E,**axial}
    for j,oj in enumerate(old.O,6):
        perp={k:-oj*v for k,v in axial.items()}
        for tag in ("x","y"):
            perp[f"{tag}{j}"]+=1
        yield 1/H,perp
    for k,d in enumerate(old.D6):
        gap=2*d-2*AP*GD
        assert gap>0
        yield 1/gap**2,{0:-2*d,f"x{k}":1,f"y{k}":1}


def build(variables):
    out=[]
    for typ in combinations_with_replacement(old.TYPES,2):
        coord=old.moments(typ)
        expr=defaultdict(Q,{coord(0,0):-1})
        for scale,form in terms():
            for k,v in form.items():
                for j,w in form.items():
                    expr[coord(k,j)]+=scale*v*w
        expr={k:v for k,v in expr.items() if v}
        assert expr.keys()<=variables
        tag="_".join(typ).replace(":","_")
        out.append(dict(name=f"singleton_owner_neighborhood_{tag}",entries=[[expr]]))
    return out


def control():
    am=old.A-old.EPS
    rm,rp=old.R-old.EPS,old.R+old.EPS
    lm,lp=2*E-old.EPS,2*E+old.EPS
    J=(2*old.EPS)**2+2*rp-2*rm**2
    c=2*am**2-2*rp*AP**2-(1+rp)*J/2
    b=(1-rp)/2
    u=(Q(58,100),Q(69,100),Q(69,100))
    s=(Q(715,1000),Q(955,1000),Q(955,1000))
    modes=[]
    ratios=[]
    for k,oi in enumerate(old.O):
        rad=root((1-oi**2)*H,True)
        lo,hi=lm*oi-rad,lp*oi+rad
        assert c>b*hi**2 and lo>0
        cap=2*AP*hi/(c+b*hi**2)
        gift=(c+b*lo**2)/(4*AP**2)
        ratios.append(gift)
        assert 0<gift<1 and cap<u[k] and u[k]**2<s[k]**2/(1+s[k]**2)
        assert s[k]**2*(1-gift)**2/2 < (GD/2)**2
        modes.append(dict(axis=k+6,coordinate_interval=(lo,hi),cap_upper=cap,
                          tanh_upper=u[k],sinh_upper=s[k],height_over_tanh_lower=gift))
    assert all(ratios[i]+ratios[j]>1 for i,j in combinations(range(3),2))
    assert s[0]**2*Q(3,4)<1/(4*u[1]**2)
    assert s[1]**2*Q(3,4)<1/(4*u[0]**2)
    assert (s[0]*s[1])**2<Q(1,2) and u[1]**2<Q(1,2) and s[1]<1
    clip=Q(6435,10000)
    assert (1+clip**2)**2<2 and 2*u[1]*clip<1
    directions={"pure_clipped":[(Q(0),Q(0)),(clip,clip),(clip,clip)],
                "mixed_vertex":mixed_vertex_intervals()}
    margins={}
    for name,box in directions.items():
        nmin=sum(i**2 for i,j in box)
        nmax=sum(j**2 for i,j in box)
        ol=sum(i*oi for (i,j),oi in zip(box,old.O,strict=True))
        oh=sum(j*oi for (i,j),oi in zip(box,old.O,strict=True))
        assert 0<nmin<=nmax<1
        err=root((nmax-ol**2)*H,True)
        low,high=lm*ol-err,lp*oh+err
        assert low>0
        margin=(2*am**2-2*rp*AP**2)*nmin+(1-rp)*low**2/2-(1+rp)*J*nmax/2-2*AP*high
        assert margin>0
        margins[name]=margin
    return dict(axes=modes,residual_sum_norm_squared_upper=H,
                endpoint_difference_norm_squared_upper=J,compulsory_comparison_lower=margins)


def arc_control():
    from flint import fmpq_mat
    G=fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in old.BONDS),2))
                  for j in range(6)] for i in range(6)])
    C=G.inv()
    def inverse(v):
        return [sum(Q(str(C[i,j]))*v[j] for j in range(6)) for i in range(6)]
    def dot(v,w):
        return sum(a*b for a,b in zip(v,w,strict=True))
    prior=(Q(0),old.H1,Q(0),old.H3,Q(0),Q(0))
    coef=inverse(prior)
    assert [old.T*v for v in coef]==list(old.D6)
    h=[Q(1)]*6
    h[3]=-sum(coef[i] for i in (0,1,2,4,5))/coef[3]
    C_h=inverse(h)
    umax=Q(1,500)
    kmax=umax**2*dot(h,C_h)/dot(prior,coef)
    diffs=[4*old.T*(umax*abs(c)+kmax*abs(d)) for c,d in zip(C_h,coef,strict=True)]
    dcost=sum((v/(2*d-2*AP*GD))**2 for v,d in zip(diffs,old.D6,strict=True))
    gamma=old.R*(1-old.R)
    upper=2*gamma/H+dcost-1
    assert upper<0 and (1-kmax)*prior[3]+2*umax*h[3]>0 and (1-kmax)*prior[1]>0
    return dict(parameter_interval=[Q(0),umax],upper_D6_cost=dcost,
                fixed_singleton_radial_cost=2*gamma/H,active_row_upper=upper)
