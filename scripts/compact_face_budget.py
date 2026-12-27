"""Face projections of one fixed centre as additional Gram constraints.

The held rank-two normal set has label >=4. Borcherds' theorem makes
its compact codimension-two face Coxeter. Compact radius floors in
dimensions seven and eight then give a common distance budget.
"""
from fractions import Fraction as Q
from functools import lru_cache
from compact_wall import I,O,Z,S,Local,lo,hi,nnroot,angle,low,up
from compact_wall_refine import Refine
from compact_wall_pairs import Faces
from compact_polygon import Polygon


def savings(n):
    return {9:Q('.505'),10:Q('.595')}[n]


def slopes(k):
    return (1,k,Q(2),Q(1,2))


def available(x,g,h):
    return hi(max(Z,x*(1+g*g-2*g*h)))


class Heavy(Local):
    def __init__(self,name,energy,last):
        r = int(name[1:])
        super().__init__(name,r,energy,last)
        self.budget = self.E-savings(r)
        assert self.budget>0

    def face(self,w):
        kind = w.cell.kind
        z = I(w.cell.z0,w.cell.z1)
        for i,label in kind.retained+((kind.i,kind.label),):
            if abs(label)<4:
                continue
            h = angle(label).l
            for t in slopes(h):
                y = list(w.native)
                y[i] -= t*z
                u = available(self.budget,t,h)
                yield self.row(y,w.height.l-z.u*u)

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if w is not None:
            w.rows += tuple(self.face(w))
        return w


class HeavyRefine(Refine):
    @lru_cache(32768)
    def joint(self,u,v):
        rows = super().joint(u,v)
        if not rows or self.overlap(u,v):
            return rows
        l,h = self.polygon.interval(u,v)
        if 2*l<=S or h is None:
            return rows
        # At a finite heavy label use the Coxeter face. For a dotted
        # product use the feasible timelike sum of the two normals.
        a,b = u.wall,v.wall
        z,r = I(a.cell.z0,a.cell.z1),I(b.cell.z0,b.cell.z1)
        if z.l<=0 or r.l<=0:
            return rows
        A,B = Q(l,S),Q(h,S)
        out = []
        for t in (O,) if B>=1 else slopes(A):
            loss = available(self.D.budget,t,A)
            if B>=1:
                loss = max(loss,hi(2*(B-1)))
            Y = tuple(x/z+t*y/r for x,y in zip(a.native,b.native))
            rhs = (a.height/z+t*b.height/r).l-loss
            out.append(self.D.row(Y,rhs))
        return rows+tuple(out)
