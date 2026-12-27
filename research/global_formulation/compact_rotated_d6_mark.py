"""Rational interior D6 height law with unchanged endpoint energies in fixed H9."""

from fractions import Fraction as Q

from . import compact_diameter_transverse_mark as mark
from .compact_mixed_singleton_owners import A, R, T, H1, H3, O, SINGLE, BONDS


def special(v):
    return isinstance(v,str) and len(v)==2 and v[0] in "lmxy" and v[1].isdigit()


def rotated_heights(u=Q(1,1000)):
    from flint import fmpq_mat
    G=fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in BONDS),2))
                  for j in range(6)] for i in range(6)])
    C=G.inv()
    def inv_times(v):
        return tuple(sum(Q(str(C[i,j]))*v[j] for j in range(6)) for i in range(6))
    def dot(v,w):
        return sum(a*b for a,b in zip(v,w,strict=True))
    old=(Q(0),H1,Q(0),H3,Q(0),Q(0))
    Cold=inv_times(old)
    tangent=[Q(1)]*6
    tangent[3]=-sum(Cold[i] for i in (0,1,2,4,5))/Cold[3]
    assert dot(Cold,tangent)==0
    oldnorm=dot(old,Cold)
    k=Q(u)**2*dot(tangent,inv_times(tangent))/oldnorm
    new=tuple(((1-k)*b+2*Q(u)*z)/(1+k) for b,z in zip(old,tangent,strict=True))
    Cnew=inv_times(new)
    assert dot(new,Cnew)==oldnorm and oldnorm+SINGLE**2==1
    assert min(t*T for t in new)>R/6
    return new,Cnew


def candidate(parent_point,u=Q(1,1000)):
    """Return a full rational vector; the caller checks it on its frozen input."""
    heights,coordinates=rotated_heights(u)
    gamma=R*(1-R)
    def mean(v):
        if special(v):
            i=int(v[1])
            if i>=6:
                return SINGLE*T*O[i-6]
            return T*(coordinates if v[0] in "xy" else heights)[i]
        if v==0:return Q(1)
        if v==1:return R
        if v in ("a","b"):return A
        assert isinstance(v,str) and v.startswith("c")
        i,j=map(int,v[1:].split("_"))
        return Q(int((i,j) in BONDS),2)
    def moment(v,w):
        value=mean(v)*mean(w)
        if special(v) and special(w) and (v[0] in "lx")==(w[0] in "lx"):
            i,j=int(v[1]),int(w[1])
            if min(i,j)>=6:
                value+=gamma*(Q(i==j)-O[i-6]*O[j-6])/2
        return value
    out=dict(parent_point)
    active=[]
    for typ,cell,(coords,_,__,___) in mark.cells():
        mass=parent_point[cell["coord"](0,0)]
        if not mass:continue
        assert mass==1
        active.append(typ)
        for key,(v,w) in coords.items():
            if special(v) or special(w):
                out[key]=moment(v,w)
    assert active==[("D9","D9")]
    # All singleton fluctuations have magnitude at most sqrt(gamma)<1/100.
    assert gamma<Q(1,10000) and min(SINGLE*T*w-Q(1,100) for w in O)>R/6
    return out
