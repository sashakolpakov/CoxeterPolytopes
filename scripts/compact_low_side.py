"""Whole compact triangle retained next to a spherical component.

See research/global_formulation/compact_face_distances.md.
"""
from fractions import Fraction as Q
from functools import lru_cache
from compact_wall import I,O,Z,S,Local,Range,up,low,nnroot,angle,angle2,lo,hi,T,J_lower
from compact_singleton_axis import bands
from check_compact_common_walls import low_dihedrals

def triangle_cases():
    return [d for d in low_dihedrals() if not d.w]


def axis_price(f,c,cap):
    # c=(s-B*t)/A. Either c itself or (1-f)/c gives a feasible
    # displacement on the main axis, at the SAME triangle vertex.
    if c.u<=0:
        return O
    u = min(max(Z,c.l),(1-f.u)/c.u)
    if not u:
        return Z
    b = 1-hi(max(Z,1-f.l-u*u))-hi(f.u*cap)
    # For b>0 the secant is increasing beyond the test point by
    # convexity and the upper bound on the projection in the triangle.
    return max(Z,b/u)


class Low(Local):
    def __init__(self,name,energy,last,d,start,stop):
        assert not d.w and 0<d.energy<=start<=stop<energy<=1
        self.side = d
        self.f = tuple(I(a,b) for a,b in zip(d.t,d.upper,strict=True))
        self.t = tuple(f.root() for f in self.f)
        self.wall_height = I(d.h,d.H).root()
        self.kappa = angle(d.k)
        self.upper = stop
        self.total = energy
        r = int(name[1:])
        super().__init__(name,r+2,energy-start,last)
        self.choices = [(Z,Z)]
        levels = {3:(3,4,5),4:(3,),5:(3,)}.get(d.k,())
        for m in levels:
            q = angle2(m)/(1-angle2(d.k))
            self.choices.append((q.l,q.u))

    def external(self,extra):
        return self.choices

    @lru_cache(100000)
    def radial(self,i,E,foreign):
        q = self.retained(i,E)[2]
        w = I(*foreign)
        scale = 1-q-w
        heights = []
        for j in range(2 if w.u else 1):
            u = w.root()/self.t[j]
            for g in (*bands(),None):
                if not w.u and g is not None and not g.u:
                    continue
                a = (u+(g if g is not None else I(1))/self.wall_height)**2
                if a.l*(1-self.E)**2>4*self.E*scale.u:
                    continue
                l = lo(self.d[i].l/(a.u+scale.u)) if g is not None else Z
                h = hi(self.d[i].u/(a.l+max(Z,scale.l)))
                heights.append((l,h))
        return heights

    def ranges(self,i,split):
        for r in super().ranges(i,split):
            intervals = self.radial(i,r.kind.retained,r.foreign)
            parts = []
            for a,b in sorted((max(a,r.z0),min(b,r.z1)) for a,b in intervals
                              if b>=r.z0 and a<=r.z1):
                if parts and a<=parts[-1][1]+Q(1,1000):
                    parts[-1][1] = max(parts[-1][1],b)
                else:
                    parts.append([a,b])
            for a,b in parts:
                yield Range(r.kind,a,b,r.foreign)

    def make(self,cell,mode=1):
        i = cell.kind.i
        z = I(cell.z0,cell.z1)
        w = I(*cell.foreign)
        B = z*w.root()
        q = self.retained(i,cell.kind.retained)[2]
        sigma = I(max(Z,1-q.u-w.u),1-q.l-w.l)
        h = self.d[i]-sigma*z**2
        if h.u<=0 or h.l>self.limit*self.d[i].u:
            return
        s = nnroot(h)
        A = self.R[i]
        bounds = []
        for j in range(2 if w.u else 1):
            # Test each possible contact to the old dihedral group.
            v = (s-B/self.t[j])*self.wall_height
            if v.u<0 or (z.l>0 and not (v/z).allowed(positive=not w.u)):
                continue
            if w.u and s.u*self.t[j].u<B.l:
                continue
            c = [(s-(1 if j==k else self.kappa)*B*t)/A for k,t in enumerate(self.t)]
            b = max(axis_price(f,m,self.upper) for f,m in zip(self.f,c,strict=True))
            if b*b>=self.E:
                continue
            top = s.u-B.l*J_lower(self.f[j].l)
            if A.l*b>=top:
                continue
            bounds.append((b,top))
        if not bounds:
            return
        W = super().make(cell,mode)
        if W is None:
            return
        b = min(x for x,y in bounds)
        top = max(y for x,y in bounds)
        v = list(W.low)
        v[i] = max(v[i],b)
        W.low = tuple(v)
        W.rows += (self.row(self.axes[i],b),self.row(tuple(-a for a in W.native),-top))
        return W
