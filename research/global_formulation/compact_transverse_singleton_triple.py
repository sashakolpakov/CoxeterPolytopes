"""A common-closing-wall alternative for all three isolated-axis neighbours."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement

from . import compact_diameter_pair as pair
from . import compact_transverse_neighbour_cut as fork

NOTE="research/global_formulation/compact_transverse_singleton_triple.md"
AXES=(6,7,8)
T=(1-fork.R0)/2
DELTA=Q(1,10000)
DIFF=Q(1,20)


def location(narrow):
    return (2*T/9,Q(1,10)) if narrow else (4*T/9,Q(3,250))


def build(parent):
    rows=[]
    allowed=set(parent["variables"])
    for types in combinations_with_replacement(pair.TYPES,2):
        m=fork.moments(types)
        for small in AXES:
            data=defaultdict(Q,{m(0,0):-1})
            def square(rad,form):
                for i,x in form.items():
                    for j,y in form.items():
                        data[m(i,j)]+=x*y/(rad*rad)
            for k,v in (("a",fork.A0),("b",fork.A0),(1,fork.R0)):
                square(DELTA,{0:-v,k:1})
            for i,j in combinations(range(9),2):
                near=Q(int((i,j) in fork.BONDS),2)
                square(Q(1,10),{0:-near,f"c{i}_{j}":1})
            for i in AXES:
                x,y=f"x{i}",f"y{i}"
                mu,rad=location(small==i)
                square(rad,{0:-mu,x:1,y:1})
                square(DIFF,{x:1,y:-1})
            e={k:v for k,v in data.items() if v}
            assert set(e)<=allowed
            tag="_".join(types).replace(":","_")
            rows.append(dict(name=f"transverse_three_singleton_edges_{tag}_shortest_{small}",entries=[[e]]))
    return rows


def proof():
    # Finite orders 3,3,4 give energy exactly 1. Three positive singleton
    # contacts above 1 have energy >= 1/2+13/20, unless a D6 contact is positive.
    assert Q(1,2)+Q(13,20)>1+Q(1,14)
    assert Q(3,4)+Q(1,2)>1+Q(1,14)
    al,ah=fork.A0-DELTA,fork.A0+DELTA
    rh=fork.R0+DELTA
    caps=[]
    for narrow in (True,False):
        mu,rad=location(narrow)
        upper=mu+rad
        # Numerator <=2 a+ T. The denominator >= A+B T², with T=X+Y.
        A=2*al*al-2*rh*ah*ah-(1+rh)*DIFF*DIFF/2
        B=(1-rh)/2
        assert A>0 and A>B*upper*upper
        cap2=(2*ah*upper/(A+B*upper*upper))**2
        assert cap2<Q(1,5),(narrow,cap2)
        caps.append(cap2)
    var=fork.R0*(1-fork.R0)
    expected=var*(Q(8,9)/Q(1,10)**2+2*Q(5,9)/Q(3,250)**2+2/DIFF**2)-1
    assert expected<0
    return dict(squared_caps=caps,squared_tanh_of_sinh_half=Q(1,5),
                positive_wall_overlap_floor=Q(1,4),
                maximum_common_wall_sinh_square=Q(1,14),balanced_active_price=expected)


def single_edge_rows(parent,kappa,tau):
    """Use the common-vector floor on every axis, then specialize on the full Gram event."""
    assert 0<kappa<=tau==Q(21,100)
    rows=[]
    allowed=set(parent["variables"])
    for types in combinations_with_replacement(pair.TYPES,2):
        m=fork.moments(types)
        tag="_".join(types).replace(":","_")
        penalty=defaultdict(Q)
        for i,j in combinations(range(9),2):
            v=f"c{i}_{j}"
            near=Q(int((i,j) in fork.BONDS),2)
            penalty[m(v,v)]+=42
            penalty[m(0,v)]-=84*near
            penalty[m(0,0)]+=42*near*near
        for i in range(9):
            for local,threshold in ((False,kappa),(True,tau)):
                data=penalty.copy() if local else defaultdict(Q)
                data[m("b",f"x{i}")]+=2
                data[m("a",f"y{i}")]+=2
                data[m(1,"W")]-=threshold
                e={k:v for k,v in data.items() if v}
                assert set(e)<=allowed
                group="four_component" if local else "any_link"
                rows.append(dict(name=f"transverse_single_edge_{tag}_{group}_{i}",entries=[[e]]))
    assert len(rows)==54
    return rows
