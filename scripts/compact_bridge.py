"""Necessary extension of a dotted pair across its compact flag polygon.

See check_compact_fork.py for the two complementary energy budgets.
No rank search or job entry point is provided here.
"""
from fractions import Fraction as Q
from functools import lru_cache

from check_compact_chain_singleton import one, zero, half, down, up
from check_compact_projection import lo, hi


@lru_cache(maxsize=1024)
def support_cap(z,J):
    """Upper bound for the squared cosine comparison on this dual cone."""
    if z.early:
        assert max(J)<=z.k
        return up((hi(z.budget)+z.lam*hi(max(J)))**2)
    assert min(J)>=z.k
    # |W|^2 / W_1^2 lies between the common prefix length and the rank.
    # The bound is convex in this quantity.
    return up(max((z.budget+z.lam**2*t)**2/(4*z.lam**2*t)
                  for t in (min(min(J),z.r-1),z.r)))


@lru_cache(maxsize=4096)
def contact_min(z,I,extra,h):
    """Lower bound when the new side has positive projected contact.

    Even if the unprojected contact is zero there may be a positive
    Schur correction. Keep the cost of one contributing retained node.
    """
    bound = half/hi(h)
    for k in range(0 if z.isolated else 1,z.r+1):
        if k in I:
            continue
        corr = sum(z.correction(I,l,k) for l in extra)/Q(4)
        if corr<=0:
            continue
        r = one-z.correction(I,k,k)/4
        if r>0:
            bound = min(bound,corr/hi(h*r))
    return down(bound)


@lru_cache(maxsize=4096)
def fixed_data(z,I,E,a,b):
    p = support_cap(z,I)
    if p>=1:
        return None
    H = up(4*p/(1-p)**2)
    c = z.subinverse(I)
    gaps = (contact_min(z,I,E[0],a),contact_min(z,I,E[1],b))
    loss = []
    for t in I:
        J = tuple(sorted(set(I+z.neighbours(t))))
        if (z.early and max(J)>z.k) or (not z.early and min(J)<z.k):
            loss.append(zero)
        else:
            q = support_cap(z,J)
            loss.append(down(((1-q)/(1+q))**2) if q<1 else zero)
    return H,(c[0][0],c[1][1]),gaps,tuple(loss)


def possible(z,I,E,aa,bb,gram,lower,upper):
    """Can there be a side between these two disjoint opposite edges?

    aa, bb are the lower and upper box data of the two opposite walls.
    The diagonal of gram is the squared length after clearing every
    old wall except I. [lower,upper] bounds the projected negative
    product before normalization. Only this strictly dotted case is used.
    """
    a,b = gram[0][0],gram[1][1]
    assert a>0 and b>0 and upper**2>a*b and lower>=1
    data = fixed_data(z,I,E,a,b)
    if data is None:
        return True
    H,diag,gaps,required = data
    # Normalized projected heights s,t and product -g. The squared time
    # of the positively oriented unit common perpendicular B0 is
    # (s^2+2gst+t^2)/(g^2-1)-1, decreasing in g.
    s,t = aa[0][2],aa[1][2]
    h2 = (down(aa[0][1]/a),down(aa[1][1]/b))
    g2 = up(upper*upper/(a*b))
    delta = g2-1
    g = lo(g2)
    heights = tuple(lo(h) for h in h2)
    s0sq = down((sum(h2)+2*g*heights[0]*heights[1])/delta-1)
    if s0sq<=0:
        return True
    if s0sq+max(h2)>H:
        return False
    # For C,D the normalized opposite walls, write the bridge as
    # lambda B0 + A(C+gD)/delta + B(gC+D)/delta. A,B are its
    # projected contacts with C,D. lambda >= 1. Each positive term
    # supplies its own upper bound on old contact divided by time.
    coeff = tuple(z.coeff(I,v[0]) for v in bb)
    q = []
    for j in range(2):
        x,y = coeff[0][j],coeff[1][j]
        base,first,second = zero,zero,zero
        for G in (lower,upper):
            d = G*G-a*b
            den = b*s*s+2*G*s*t+a*t*t-d
            if den<=0:
                return True
            # Convex numerator and positive concave denominator, and
            # two linear-fractional functions, all in the raw product G.
            base = max(base,(diag[j]*d+b*x*x+2*G*x*y+a*y*y)/den)
            first = max(first,(b*x+G*y)/(b*s+G*t))
            second = max(second,(G*x+a*y)/(G*s+a*t))
        cap = None
        d = lower*lower-a*b
        if d>0:
            cap = up(diag[j]+(b*x*x+2*lower*x*y+a*y*y)/d)
        q.append((up(hi(base)),up(first),up(second),cap))

    def branch(A,B,far):
        # far=None means a bridge meeting both. Otherwise far indexes
        # the projected wall disjoint from this bridge.
        m2 = None
        for i,contact in enumerate((A,B)):
            if i==far:
                continue
            if contact>=1:
                return False
            # Distance to that finite polygon vertex is at most H
            # in squared hyperbolic sine. Bound the bridge height.
            m = hi((H-h2[i])*(1-contact**2))-contact*heights[i]
            if m<=0:
                return False
            m2 = up(m*m) if m2 is None else min(m2,up(m*m))
        # Evaluate the lower bound at the upper end of g, rounding
        # the numerator down. It decreases with g for A,B>=0.
        lam2 = down(1+(A*A+B*B+2*g*A*B)/delta)
        initial = lo(lam2*s0sq)
        height = initial+((A+g*B)*heights[0]+(B+g*A)*heights[1])/delta
        if height*height>m2:
            return False
        frac = min(one,down(initial/hi(m2)))
        for needed,(base,u,v,cap) in zip(required,q,strict=True):
            bound = max(base,u if A else zero,v if B else zero)
            ratio = up(base*frac+bound*(1-frac))
            # Actual old contact >1, so the projected normalized
            # contact squared X must exceed one. Re-release all old
            # neighbours of this node. If the squared-length ratio is
            # w>=1, its foot has loss <= w(1-w/X)/height^2.
            X = up(ratio*ratio*m2)
            if not A and not B and cap is not None:
                X = min(X,cap)
            if X<=1:
                return False
            bound_loss = ratio*ratio*(Q(1,4) if X>=2 else (X-1)/(X*X))
            if bound_loss<needed:
                return False
        return True

    # A side meeting both projected walls, or distinct first and last
    # sides. In the latter case check existence at each end separately.
    p,qmin = gaps
    if any(branch(A,B,None) for A in (zero,p) for B in (zero,qmin)):
        return True
    return (any(branch(A,one,1) for A in (zero,p)) and
            any(branch(one,B,0) for B in (zero,qmin)))
