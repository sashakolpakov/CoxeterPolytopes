"""A common open set for central and two-node transverse marks with O97 orientation."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import compact_mixed_singleton_owners as two
from . import compact_singleton_owner_neighborhood as near
from .compact_central_singleton_owners import mixed_vertex_intervals
from .compact_distances import root


NOTE="research/global_formulation/compact_unified_singleton_owners.md"
H=Q(48,100000)
GD=Q(48,100)
AXIAL=Q(1,250)
Q1=Q(85,363)
CENTERS=tuple(Q(n,100) for n in (60,120,170,218,110,110))
TARGET=2*two.T*Q(7,11)


def build(variables):
    terms=list(near.terms())
    # First three scalar pins and all 36 numbered marked bond pins.
    common=terms[:39]
    assert len(terms)==49 and terms[39][1][0]==-2*near.E
    linear={0:-TARGET}
    for tag in ("x","y"):
        for i,oi in enumerate(two.O,6):
            linear[f"{tag}{i}"]=oi
        for i,coeff in ((0,-Q1/2),(1,Q1),(2,-Q1/2)):
            linear[f"{tag}{i}"]=coeff
    new=[*common,(1/AXIAL**2,linear)]
    for _,form in terms[40:43]:
        new.append((1/H,form))
    for k,h in enumerate(CENTERS):
        assert h>2*near.AP*GD
        new.append((1/(h-2*near.AP*GD)**2,{0:-h,f"x{k}":1,f"y{k}":1}))
    out=[]
    for typ in combinations_with_replacement(two.TYPES,2):
        coord=two.moments(typ)
        row=defaultdict(Q,{coord(0,0):-1})
        for scale,form in new:
            for i,a in form.items():
                for j,b in form.items():
                    row[coord(i,j)]+=scale*a*b
        row={k:v for k,v in row.items() if v}
        assert row.keys()<=variables
        out.append(dict(name="unified_singleton_owners_"+"_".join(typ).replace(":","_"),entries=[[row]]))
    return out


def control():
    am,ap=two.A-two.EPS,near.AP
    rm,rp=two.R-two.EPS,two.R+two.EPS
    J=(2*two.EPS)**2+2*rp-2*rm**2
    c=2*am**2-2*rp*ap**2-(1+rp)*J/2
    b=(1-rp)/2
    limit=TARGET+AXIAL
    assert 0<limit<1 and Q1>0
    def cap(height):
        assert height>0 and c>b*height**2
        t=2*ap*height/(c+b*height**2)
        assert 0<t<1
        return t,root(t*t/(1-t*t),True)
    def ratio_lower(height):
        return (c+b*height**2)/(4*ap**2)
    critical=Q(1,10)
    assert cap(critical)[0]<Q(21,100)
    assert ratio_lower(0)+ratio_lower(critical)>1
    oi,oj=two.O[:2]
    residual=root((1-oi**2)*H,True)
    bound6=limit*oi+residual
    bound7=limit*oj+root((1-oj**2)*H,True)
    t6,s6=cap(bound6)
    t7,s7=cap(bound7)
    assert 4*s6**2*Q(3,4)*t7**2<1
    assert s7**2*Q(3,4)<1
    assert s7**2*Q(1,2)*t7**2<Q(1,2)
    worst6=Q(0)
    for i in range(96):
        l,h=bound6*i/96,bound6*(i+1)/96
        ss=cap(h)[1]
        worst6=max(worst6,ss**2*(1-ratio_lower(l))**2/2)
    assert worst6<(GD/2)**2
    transverse=1-oj**2-(oi*oj)**2/(1-oi**2)
    assert transverse>0
    max_product=max_arrow=Q(0)
    for i in range(96):
        l,h=-residual+2*residual*i/96,-residual+2*residual*(i+1)/96
        min_abs=max(Q(0),l,-h)
        avail=H-min_abs**2/(1-oi**2)
        if avail<0:continue
        rj=-oi*oj*l/(1-oi**2)+root(avail*transverse,True)
        tk,sk=cap(limit*oi+h)
        tj,sj=cap(limit*oj+rj)
        max_product=max(max_product,(sk*sj)**2)
        max_arrow=max(max_arrow,3*sj**2*tk**2)
    assert max_product<Q(1,2) and max_arrow<1
    clip=Q(6435,10000)
    assert 2*clip*t7<1 and (1+clip**2)**2<2
    boxes={"pure":[(Q(0),Q(0)),(clip,clip),(clip,clip)],"mixed":mixed_vertex_intervals()}
    margins={}
    for name,box in boxes.items():
        nlo=sum(l*l for l,h in box)
        nhi=sum(h*h for l,h in box)
        olo=sum(o*l for o,(l,h) in zip(two.O,box,strict=True))
        ohi=sum(o*h for o,(l,h) in zip(two.O,box,strict=True))
        assert 0<nlo<=nhi<1
        K=limit*ohi+root((nhi-olo**2)*H,True)
        assert (1-rp)*K<2*ap
        margin=(2*am**2-2*rp*ap**2)*nlo+(1-rp)*K**2/2-2*ap*K-(1+rp)*J*nhi/2
        assert margin>0
        margins[name]=margin
    return dict(axial_upper=limit,residual_upper=H,
                cap_extrema=[(t6,s6),(t7,s7)],upper_squared_D6_cost_at_6=worst6,
                upper_squared_sinh_products_6_big=max_product,upper_arrow_to_6_ratio=max_arrow,
                comparison_margins=margins,conditional_coordinate_slices=96)
