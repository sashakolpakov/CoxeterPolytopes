"""The same opposite singleton distance in all component inequalities.

The old components consist of one prescribed spherical type and A1.
In the short regime the singleton opposite misses the large component
and its hyperbolic distance controls every other wall spectrum at once.
"""
from fractions import Fraction as Q
from functools import lru_cache
from compact_wall import I,O,Z,S,Local,Range,up,low,nnroot,angle,angle2,lo,hi,T,J_lower

short = Q('.077')


@lru_cache(None)
def bands():
    return (I(0),)+tuple(angle(k) for k in (3,4,5,6,7,8,9,10))+(
        I(angle(11).l,1),)


def intersect(x,y):
    return I(max(x.l,y.l),min(x.u,y.u)) if x.u>=y.l and y.u>=x.l else None


def compare(s,t,v):
    # Homogeneous point (1,s,t) with s along i, t along the singleton.
    if s.u<=0:
        return 0
    loss = hi(max(Z,1-s.l*s.l-t.l*t.l))
    return max(Z,(1-loss-v*t.u)/s.u)


class Single(Local):
    def __init__(self,name,energy,last,left,right,vlo=Z,vhi=Q('.28')):
        # energy is an upper cap on the *total*, including the singleton.
        assert 0<=left<right<=Q('.52') and 0<=vlo<vhi<=Q('.28')
        t = self.t = I(left,right)
        self.v = I(max(vlo,J_lower(left*left)),min(right,vhi,hi(short)))
        self.delta = 1-t**2
        self.root = self.delta.root()
        self.r = int(name[1:])
        self.total = energy
        # A short singleton is pure as every nonzero contact costs >=1/3.
        assert short*(3+short)/(1+short)**2<Q(1,3) and T(short)<Q('.52')**2
        x = min(short,self.v.u**2)
        self.vmax = T(x)
        self.recip = lo(1+3*T(x))-hi(3*T(x))
        super().__init__(name,self.r+1,energy-self.v.l**2,last)
        self.strong = True
        self.layer = 0

    @lru_cache(None)
    def external(self,extra):
        q = [I(0),angle2(3),angle2(4),angle2(5)]
        if not extra:
            q += [angle2(k) for k in range(6,10)]+[I(angle2(10).l,1)]
        return [(x.l,x.u) for x in q]

    @lru_cache(100000)
    def radial(self,i,E,foreign):
        # s/z=(beta+g*sqrt(1-t^2))/t. The limiting upper end
        # for the last band includes arbitrarily large dotted products.
        q = self.retained(i,E)[2]
        w = I(*foreign)
        b = w.root()
        t = self.t
        out = []
        for g in (*bands(),None):
            if not b.u and g is not None and not g.u:
                continue
            l = b.l+(g.l if g is not None else O)*self.root.l
            u = (b.u+g.u*self.root.u) if g is not None else None
            scale = 1-q-w
            h = l*l/t.u**2
            if h*(1-self.E)**2>4*self.E*scale.u:
                continue
            M = h+max(Z,scale.l)
            if not M:
                continue
            upper = hi(self.d[i].u/M)
            lower = lo(self.d[i].l/(u*u/t.l**2+scale.u)) if u is not None and t.l else Z
            out.append((lower,upper))
        return out

    def ranges(self,i,split):
        # A cell covers a native label and a foreign cost. The range
        # contraction accounts for all products with the singleton.
        for r in super().ranges(i,split):
            intervals = self.radial(i,r.kind.retained,r.foreign)
            boxes = sorted((max(a,r.z0),min(b,r.z1)) for a,b in intervals
                           if b>=r.z0 and a<=r.z1)
            if not boxes:
                continue
            # Keep the hull unless a gap separates the two cheapest bands.
            parts = []
            for a,b in boxes:
                if parts and a<=parts[-1][1]+Q(1,1000):
                    parts[-1][1] = max(parts[-1][1],b)
                else:
                    parts.append([a,b])
            for a,b in parts:
                yield Range(r.kind,a,b,r.foreign)


    @lru_cache(131072)
    def reciprocal(self,q,w,g):
        # Lower bounds on X_i incorporating cost and the two
        # contacts to the old and new singleton walls.
        if w:
            L = lo(w)+g*self.root.l
            c = min(Q(3),max(Z,1-q-w)/(L*L))
            v = c*min(self.t.u**2,self.vmax)
        else:
            assert g>=Q(1,2)
            c = max(1/(1-self.vmax),(1-q)/(g*g)-1)
            assert 1<=c<=3
            v = c*self.vmax
        return lo(1+v)-hi(v)

    def make(self,cell,mode=1):
        i = cell.kind.i
        t,v = self.t,self.v
        R,f,q = self.retained(i,cell.kind.retained)
        z = I(cell.z0,cell.z1)
        w = I(*cell.foreign)
        B = z*w.root()
        sigma = I(max(Z,1-q.u-w.u),1-q.l-w.l)
        h = self.d[i]-sigma*z**2
        if h.u<=0 or h.l>self.limit*self.d[i].u:
            return
        s = nnroot(h)
        a = s*t-B
        if a.u<0:
            return
        g = I(max(0,a.l),a.u)
        den = z*self.root
        if not den.u:
            return
        contact_low = g.l/den.u
        if den.l:
            contact = g/den
            if not contact.allowed(positive=not w.u):
                return
        if not w.u or contact_low>0:
            contact_low = max(Q(1,2),contact_low)
            if contact_low>Q(1,2):
                contact_low = max(contact_low,lo(Q(1,2)))
        # N2 is the projected squared norm after clearing the
        # old native nodes except i. det has sign 1-G^2.
        N2 = z**2*(1-q)
        det = self.delta*N2-g**2
        A = self.R[i]
        B1 = s-B*t
        if B1.u<=0:
            return
        extra = []
        if det.u>0:
            c = I(max(Z,B1.l),B1.u)/A
            if c.l**2+t.l**2<1:
                extra.append(compare(c,t,v.u))
        if det.l<0:
            k = Z
            if B1.l>0:
                k = compare(A*self.delta/B1,t,v.u)
            n = s*g+t*N2
            if n.l>0:
                k = max(k,compare(A*g/n,(B*g+N2)/n,v.u))
            extra.append(k)
        if not extra:
            return
        b = max(self.recip,min(extra),self.reciprocal(q.l,w.l,contact_low))
        if b*b>=self.E:
            return
        W = super().make(cell,mode)
        if W is None:
            return
        bound = W.height.u-B.l*v.l
        if bound<=0:
            return
        lo_x = list(W.low)
        lo_x[i] = max(b,lo_x[i])
        W.low = tuple(lo_x)
        W.rows += (self.row(self.axes[i],b),self.row(tuple(-a for a in W.native),-bound))
        return W
