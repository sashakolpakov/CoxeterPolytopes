"""Exact height and contact transfer from another pure common wall.

The anchor need only close a subset of the small component. Other
directions enter the calculation through their shadow inequalities.
"""
from functools import lru_cache
from fractions import Fraction as Q
from compact_wall import I,S,Local,angle2,low,up,lo,hi,T,J_lower,nnroot,Range,O,Z
from compact_singleton_axis import bands
from compact_low_side import axis_price
from compact_vertical_prices import orthogonal
from check_compact_anchors import all_anchors


class Outside(Local):
    def __init__(self,name,energy,last,small,start,stop):
        assert 0<start<=stop<energy<=1 and not small.external.u
        self.rest = small
        self.upper = stop
        self.total = energy
        self.J = small.J
        self.t = tuple(f.root() for f in small.f)
        self.H = small.h.root()
        self.out = tuple(range(small.r))
        self.cone = [[small.C[i][j]/(small.C[i][i]*small.C[j][j]).root()
                          if i!=j else I(1) for j in self.out] for i in self.out]
        self.prices = tuple(J_lower(f.l if k in self.J else 1/f.u) for k,f in enumerate(small.f))
        self.targets = {(Z,Z):[0]}
        for j in self.out:
            d = small.C[j][j]
            assert d.l*Q(3,4)>=1
            for m in (3,4,5):
                v = d*angle2(m)
                if v.l<1:
                    self.targets.setdefault((v.l,v.u),[]).append(j)
        self.maxtangent = hi(T(stop))
        self.shift = hi(stop)
        n = int(name[1:])+small.r
        super().__init__(name,n,energy-start,last)

    @lru_cache(None)
    def external(self,extra):
        return tuple(self.targets)

    @lru_cache(65536)
    def radial(self,i,E,foreign):
        q = self.retained(i,E)[2]
        Q0 = I(*foreign)
        c = 1-q-Q0
        if c.u<=0:
            return ()
        out = []
        for j in self.targets[foreign]:
            u = Q0.root()/self.t[j]
            maxj = self.t[j].u if j in self.J else self.maxtangent
            for g in (*bands(),None):
                if not Q0.u and g is not None and not g.u:
                    continue
                a = (u+(g if g is not None else I(1))/self.H)**2
                if a.l*(1-self.E)**2>4*self.E*c.u:
                    continue
                if g is not None and a.u*maxj**2<Q0.l:
                    continue
                v = lo(self.d[i].l/(a.u+c.u)) if g is not None else Z
                w = hi(self.d[i].u/(a.l+max(Z,c.l)))
                out.append((v,w))
        return out

    def ranges(self,i,split):
        for r in super().ranges(i,split):
            q = self.radial(i,r.kind.retained,r.foreign)
            parts = []
            for a,b in sorted((max(a,r.z0),min(b,r.z1)) for a,b in q
                              if b>=r.z0 and a<=r.z1):
                if parts and a<=parts[-1][1]+Q(1,1000):
                    parts[-1][1] = max(parts[-1][1],b)
                else:
                    parts.append([a,b])
            for a,b in parts:
                yield Range(r.kind,a,b,r.foreign)

    def make(self,cell,mode=1):
        i = cell.kind.i
        q = self.retained(i,cell.kind.retained)[2]
        w = I(*cell.foreign)
        z = I(cell.z0,cell.z1)
        B = z*w.root()
        c = I(max(Z,1-q.u-w.u),1-q.l-w.l)
        h = self.d[i]-c*z**2
        if h.u<=0 or h.l>self.limit*self.d[i].u:
            return
        s = nnroot(h)
        A = self.R[i]
        intervals = []
        for j in self.targets[cell.foreign]:
            g = (s-B/self.t[j])*self.H
            if g.u<0 or (z.l and not (g/z).allowed(positive=not w.u)):
                continue
            if B.l>s.u*(self.t[j].u if j in self.J else self.maxtangent):
                continue
            b = Z
            for k in self.J:
                f,t = self.rest.f[k],self.t[k]
                W = B*self.cone[j][k]
                v = (s-W*t)/A
                b = max(b,axis_price(f,v,self.upper))
                # In the plane on i,k the auxiliary wall is pure.
                # Its coefficient in direction k before normalization is W.
                D = hi(1-q.l-w.l+w.u*self.cone[j][k].u**2)
                G = max(0,(s.l*t.l-W.u)/z.u)
                if not w.u and G>=0:
                    G = max(G,Q(1,2)/self.H.u*t.l)
                tip = min(S,low(G/(D*hi(1-f.l))))
                corner = min(S,low(w.root().l*self.cone[j][k].l/D))
                step = S//200
                b = max(b,orthogonal(up(self.shift),tip//step*step,corner//step*step))
            top = s.u-B.l*self.prices[j]
            if b*b<self.E and A.l*b<top:
                intervals.append((b,top))
        if not intervals:
            return
        W = super().make(cell,mode)
        if not W:
            return
        bound = min(a for a,b in intervals)
        top = max(b for a,b in intervals)
        v = list(W.low)
        if v[i]<bound:
            v[i] = bound
            W.low = tuple(v)
            W.rows += (self.row(self.axes[i],bound),)
        W.rows += (self.row([-a for a in W.native],-top),)
        return W
