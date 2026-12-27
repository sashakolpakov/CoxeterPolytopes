"""Three-owner obstruction independent of every singleton orientation and its covariance."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from . import compact_mixed_singleton_owners as two
from .compact_central_singleton_owners import mixed_vertex_intervals
from .compact_distances import root


NOTE="research/global_formulation/compact_singleton_rotation_sphere.md"
TIP=Q(55,100)
TIP_RADIUS=Q(6,1000)
CENTER=2*two.T*Q(24,11)
CENTER_RADIUS=Q(2,1000)


def build(variables):
    terms=[]
    for i,j in combinations(range(9),2):
        terms.append((Q(1,10),{0:-Q(int((i,j) in two.BONDS),2),f"c{i}_{j}":1}))
    for k,value in (("a",two.A),("b",two.A),(1,two.R)):
        terms.append((two.EPS,{0:-value,k:1}))
    for k,c,rr in ((0,TIP,TIP_RADIUS),(3,CENTER,CENTER_RADIUS)):
        terms.append((rr,{0:-c,f"x{k}":1,f"y{k}":1}))
    out=[]
    for typ in combinations_with_replacement(two.TYPES,2):
        coord=two.moments(typ)
        row=defaultdict(Q,{coord(0,0):-1})
        for radius,form in terms:
            for i,a in form.items():
                for j,b in form.items():row[coord(i,j)]+=Q(a*b)/radius**2
        row={k:v for k,v in row.items() if v}
        assert row.keys()<=variables
        out.append(dict(name="rotation_sphere_owners_"+"_".join(typ).replace(":","_"),entries=[[row]]))
    return out


def control():
    from flint import fmpq_mat
    G=fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in two.BONDS),2))
                  for j in range(6)] for i in range(6)])
    C=G.inv()
    assert tuple(int(C[i,i]) for i in range(6))==(2,4,6,8,3,3)
    assert all(2*C[k,j]>=C[3,j] for k in (4,5) for j in range(6))
    am,ap=two.A-two.EPS,two.A+two.EPS
    rm,rp=two.R-two.EPS,two.R+two.EPS
    J=(2*two.EPS)**2+2*rp-2*rm**2
    A=2*am**2-2*rp*ap**2-(1+rp)*J/2
    B=(1-rp)/2
    rad=(2*ap)**2-2*rm**2-2*rm-(CENTER-CENTER_RADIUS)**2/8
    assert 0<rad<Q(407,1000)
    def tcap(y):
        assert y>0 and A>B*y*y
        return 2*ap*y/(A+B*y*y)
    def xcap(y):
        v=tcap(y)
        assert 0<v<1
        return root(v*v/(1-v*v),True)
    def ratio(y):
        return (A+B*y*y)/(4*ap*ap)
    assert tcap(Q(1,10))<Q(21,100) and ratio(0)+ratio(Q(1,10))>1
    uy0=(TIP+TIP_RADIUS)/root(Q(2))
    x0=xcap(uy0)
    bot=Q(1,4)
    short=xcap(bot)
    assert (1+short*short)/2<Q(65,100) and Q(65,100)<(3+root(Q(5)))/8
    assert (1+short*short)/4<Q(1,2)
    assert short**2*Q(3,4)<Q(1,4) and x0*short<Q(1,2)
    peak=root(rad-2*bot**2,True)
    xmax=xcap(peak)
    assert 0<bot<peak<1
    # Any nonzero D6 contact must be simple on old 0, 4, or 5.
    # Two such contacts cannot fit, and only old 0 leaves room for a further simple singleton contact.
    budget=xmax*(1-ratio(bot))/2
    assert budget<(CENTER-CENTER_RADIUS)/(8*ap)
    assert budget<((TIP-TIP_RADIUS)+bot)/(4*ap)
    cover=256
    pair=heavy=double=Q(0)
    for i in range(cover):
        l=bot+(peak-bot)*i/cover
        h=bot+(peak-bot)*(i+1)/cover
        other2=rad-bot*bot-l*l
        both2=(rad-l*l)/2
        if other2<bot*bot:continue
        assert both2>=bot*bot
        other=root(other2,True)
        both=root(both2,True)
        xx=xcap(h)
        pair=max(pair,xx*xcap(other))
        heavy=max(heavy,xx*tcap(other))
        double=max(double,2*xx**2*tcap(both)**2)
    assert pair<Q(11,10) and heavy<1 and double<1
    assert pair**2*Q(3,4)<1
    # If a projected pure rectangular pair has edge-sine product m >= 1/sqrt(2),
    # it contains a comparison at squared norm n0, for m<=1 and for 1<m<=1.1.
    n0=Q(827,1000)
    lo=1/root(Q(2),True)
    assert 2*lo/(1+lo)>n0 and (1+Q(11,10))/(2*Q(11,10))>n0
    def obstruction(n, mass):
        K=root(n*mass,True)
        assert (1-rp)*K<2*ap
        gain=(2*am**2-2*rp*ap**2)*n+(1-rp)*K**2/2-2*ap*K-(1+rp)*J*n/2
        assert gain>0,(n,mass,gain)
        return gain
    common=obstruction(n0,rad)
    v=mixed_vertex_intervals()
    mixed_min=sum(a*a for a,b in v)
    mixed_max=sum(b*b for a,b in v)
    assert n0<mixed_min<=mixed_max<1
    assert tcap(Q(2,5))**2<Q(1,2)
    chain=obstruction(Q(11,15),rad-Q(2,5)**2)
    z=(1+root(Q(13)))/8
    assert tcap(Q(37,100))**2<z/(Q(3,4)+z) and 3*Q(37,100)**2>rad
    return dict(radial_squared_upper=rad,small_D6_sinh_upper=x0,short_sinh_upper=short,
                all_singleton_sum_lower=bot,all_singleton_sum_upper=peak,
                pair_product_upper=pair,heavy_contact_test_upper=heavy,double_arrow_test_upper=double,
                slices=cover,common_norm_squared_test=n0,common_transverse_gap_lower=common,
                chain_transverse_gap_lower=chain,mixed_triple_squared_norm_interval=[mixed_min,mixed_max])
