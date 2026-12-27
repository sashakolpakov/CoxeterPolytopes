"""Rational interval enclosures for compact chamber inequalities."""
from fractions import Fraction as Q
from check_compact_projection import lo, hi
from check_compact_three_small import sits
from check_compact_component import ceil, floor, weight, S


class I:
    """Closed interval. Square root and trigonometric endpoints round out."""
    __slots__ = ('l','u')

    def __init__(self,l,u=None):
        self.l = Q(l)
        self.u = self.l if u is None else Q(u)
        if self.u<self.l:
            raise ValueError((l,u))

    def __repr__(self):
        return f'[{float(self.l):.8f},{float(self.u):.8f}]'

    def __add__(self,y):
        if isinstance(y,I):
            return I(self.l+y.l,self.u+y.u)
        return I(self.l+y,self.u+y)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.u,-self.l)

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return y+(-self)

    def __mul__(self,y):
        if not isinstance(y,I):
            return I(self.l*y,self.u*y) if y>=0 else I(self.u*y,self.l*y)
        if self.l>=0 and y.l>=0:
            return I(self.l*y.l,self.u*y.u)
        t = (self.l*y.l,self.u*y.u,self.l*y.u,self.u*y.l)
        return I(min(t),max(t))
    __rmul__ = __mul__

    def inv(self):
        if self.l<=0:
            raise ZeroDivisionError(self)
        return I(1/self.u,1/self.l)

    def __truediv__(self,y):
        if isinstance(y,I):
            return self*y.inv()
        return self*(Q(1)/y)

    def __rtruediv__(self,y):
        return self.inv()*y

    def __pow__(self,y):
        if y!=2:
            raise ValueError(y)
        if self.l>=0:
            return I(self.l**2,self.u**2)
        if self.u<=0:
            return I(self.u**2,self.l**2)
        return I(0,max(self.l**2,self.u**2))

    def root(self):
        if self.l<0:
            raise ValueError(self)
        if self.u==0:
            return I(0)
        return I(lo(self.l),hi(self.u))

    def hull(self,y):
        return I(min(self.l,y.l),max(self.u,y.u))

    def overlap(self,y):
        if self.u<y.l or y.u<self.l:
            return None
        return I(max(self.l,y.l),min(self.u,y.u))

    def round(self):
        return I(Q(floor(self.l),S),Q(ceil(self.u),S))

    def bisect(self):
        m = (self.l+self.u)/2
        return I(self.l,m),I(m,self.u)

    def width(self):
        return self.u-self.l

    def allowed(self,positive=False):
        if positive and self.u<Q(1,2):
            return False
        return sits(self.l,self.u)


def bond(m):
    return I(weight(m,lo),weight(m,hi)) if m else I(0)


def tangent(h,q):
    if isinstance(q,I):
        return I(h.l/(1+h.l-q.l),h.u/(1+h.u-q.u))
    return I(h.l/(1+h.l-q),h.u/(1+h.u-q))
