"""Five reciprocal diameter moments in each endpoint occupation."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import conic
from .compact_diameter_pair import TYPES
from .compact_nine_strict import RADIUS

DESCRIPTION="research/global_formulation/compact_diameter_reciprocal.md"
UPPER=Q(1,11)


def new_blocks(tag):
    mass,mean,square=(tag+k for k in ("_0_0","_0_1","_1_1"))
    cosh,radius=tag+"_cosh",tag+"_cosh_squared"
    m,a,d,b,t=({k:Q(1)} for k in (mass,mean,square,cosh,radius))
    def difference(x,y):
        return conic.plus(conic.times(UPPER,x),conic.times(-1,y))
    w,x,y=difference(b,m),difference(m,a),difference(a,d)
    return (cosh,radius),[dict(name=tag+"_reciprocal",entries=[[t,b,m],[b,m,a],[m,a,d]]),
                          dict(name=tag+"_reciprocal_interval",entries=[[w,x],[x,y]])]


def build(parent):
    meta=deepcopy(parent["metadata"])
    assert meta["threshold"]==meta["upper_dimension"]==9
    assert "diameter_marginal_flow_D9_mass" in meta["equality_labels"]
    names=set(parent["variables"])
    total={RADIUS:Q(-1)}
    variables,blocks=[],[]
    for l,r in combinations_with_replacement(TYPES,2):
        tag="diameter_"+l.replace(":","_")+"_"+r.replace(":","_")
        assert all(tag+k in names for k in ("_0_0","_0_1","_1_1"))
        new,cones=new_blocks(tag)
        assert not names.intersection(new)
        variables.extend(new)
        total[new[1]]=Q(1)
        blocks.extend(cones)
    meta["actual_polytope_lift"]=DESCRIPTION
    meta["equality_labels"].append("diameter_mean_squared_cosh")
    meta["uniform_strengthening_level"]+=1
    meta["moment_coordinates"]["marked_vertex"].extend([[[k],k] for k in variables])
    return conic.model([*parent["variables"],*variables],[*parent["blocks"],*blocks],
                       [*parent["equations"],total],meta),dict(added_variables=6,added_equations=1,added_orders=[3,2]*3)


def controls(fixture):
    F,_,dot,_,_,_,rays,norms,_=fixture.example()
    a,b=32,33
    assert norms[a]==norms[b]
    cs=-dot(rays[a],rays[b])/norms[a]
    inv=F(1)/cs
    names,blocks=new_blocks("pair")
    factor=cs*UPPER-1
    assert factor.sign()>0
    point={"pair_0_0":F(1),"pair_0_1":inv,"pair_1_1":inv*inv,names[0]:cs,names[1]:cs*cs}
    checks=0
    for block,v,m in zip(blocks,([cs,F(1),inv],[F(1),inv]),(F(1),factor),strict=True):
        for i,row in enumerate(block["entries"]):
            for j,form in enumerate(row):
                assert sum((point[k]*c for k,c in form.items()),F(0))==v[i]*v[j]*m
                checks+=1
    return dict(ordered_pairs=[[a,b],[b,a]],cosh=cs.encoded(),rank_one_entries_checked=checks,
                strict_interval_factor=factor.encoded())
