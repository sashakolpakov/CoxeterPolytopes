"""One interval-complete cap on the 601 rotation, including every admissible parameter."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import compact_singleton_owner_neighborhood as near
from . import compact_mixed_singleton_owners as old


NOTE="research/global_formulation/compact_full_rotation_neighborhood.md"
CENTERS=tuple(Q(n,100) for n in (74,140,178,207,107,107))


def build(variables):
    inherited=list(near.terms())
    prefix,tail=inherited[:-6],inherited[-6:]
    terms=list(prefix)
    for k,((_,previous),center) in enumerate(zip(tail,CENTERS,strict=True)):
        assert previous=={0:-2*old.D6[k],f"x{k}":1,f"y{k}":1}
        gap=center-2*near.AP*near.GD
        assert gap>0
        terms.append((1/gap**2,{0:-center,f"x{k}":1,f"y{k}":1}))
    blocks=[]
    for typ in combinations_with_replacement(old.TYPES,2):
        coord=old.moments(typ)
        row=defaultdict(Q,{coord(0,0):-1})
        for scale,form in terms:
            for k,a in form.items():
                for j,b in form.items():
                    row[coord(k,j)]+=scale*a*b
        row={k:v for k,v in row.items() if v}
        assert row.keys()<=variables
        tag="_".join(typ).replace(":","_")
        blocks.append(dict(name=f"singleton_owner_full_rotation_{tag}",entries=[[row]]))
    return blocks


def arc_control():
    from flint import fmpq_mat
    G=fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in old.BONDS),2))
                  for j in range(6)] for i in range(6)])
    C=G.inv()
    def inverse(v):
        return [sum(Q(str(C[i,j]))*v[j] for j in range(6)) for i in range(6)]
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y,strict=True))
    prior=[0,old.H1,0,old.H3,0,0]
    w=inverse(prior)
    tangent=[Q(1)]*6
    tangent[3]=-sum(w[i] for i in (0,1,2,4,5))/w[3]
    direction=inverse(tangent)
    assert dot(w,tangent)==0 and tangent[3]<0
    k=dot(direction,tangent)/dot(w,prior)
    umax=Q(1,24)
    assert k>0 and (1-k*umax**2)*prior[3]+2*umax*tangent[3]<0
    slices=[]
    gamma=old.R*(1-old.R)
    for n in range(32):
        l,h=umax*n/32,umax*(n+1)/32
        kl,kh=k*l*l,k*h*h
        cost=2*gamma/near.H
        for center,a,b in zip(CENTERS,w,direction,strict=True):
            lo=(1-kh)*a+min(2*l*b,2*h*b)
            hi=(1-kl)*a+max(2*l*b,2*h*b)
            assert lo>0
            sm,sp=2*old.T*lo/(1+kh),2*old.T*hi/(1+kl)
            maxdiff=max(abs(sm-center),abs(sp-center))
            cost+=maxdiff**2/(center-2*near.AP*near.GD)**2
        assert cost<1,(n,cost)
        slices.append(cost-1)
    return dict(closed_cover_interval=[Q(0),umax],slices=32,all_signed_price_upper=slices,
                uniform_active_row_upper=max(slices),centers=CENTERS,
                branch_b3_numerator_at_upper=(1-k*umax**2)*prior[3]+2*umax*tangent[3])


def central_candidate(original,u=Q(1,1000)):
    from flint import fmpq_mat
    from . import compact_rotated_d6_mark as rot
    G=fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in old.BONDS),2))
                  for j in range(6)] for i in range(6)])
    C=G.inv()
    def inverse(v):
        return [sum(Q(str(C[i,j]))*v[j] for j in range(6)) for i in range(6)]
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y,strict=True))
    prior=[0,0,0,Q(3,11),0,0]
    w=inverse(prior)
    h=[Q(1)]*6
    h[3]=-sum(w[i] for i in (0,1,2,4,5))/w[3]
    k=u*u*dot(h,inverse(h))/dot(prior,w)
    H=[((1-k)*b+2*u*v)/(1+k) for b,v in zip(prior,h,strict=True)]
    X=inverse(H)
    singleton=Q(7,11)
    assert dot(h,w)==0 and dot(H,X)+singleton**2==1
    assert min(old.T*e for e in H)>old.R/6
    assert min(old.T*singleton*e-Q(1,100) for e in old.O)>old.R/6
    def mean(v):
        if rot.special(v):
            i=int(v[1])
            if i>=6:return old.T*singleton*old.O[i-6]
            return old.T*(X if v[0] in "xy" else H)[i]
        if v==0:return Q(1)
        if v==1:return old.R
        if v in ("a","b"):return old.A
        assert v.startswith("c")
        i,j=map(int,v[1:].split("_"))
        return Q(int((i,j) in old.BONDS),2)
    out=dict(original)
    seen=[]
    for typ,cell,(coords,_,__,___) in rot.mark.cells():
        if not original[cell["coord"](0,0)]:continue
        seen.append(typ)
        assert original[cell["coord"](0,0)]==1
        for key,(v,w) in coords.items():
            if not(rot.special(v) or rot.special(w)):continue
            m=mean(v)*mean(w)
            if rot.special(v) and rot.special(w) and (v[0] in "lx")==(w[0] in "lx"):
                i,j=int(v[1]),int(w[1])
                if min(i,j)>=6:
                    m+=old.R*(1-old.R)*(Q(i==j)-old.O[i-6]*old.O[j-6])/2
            out[key]=m
    assert seen==[("D9","D9")]
    return out
