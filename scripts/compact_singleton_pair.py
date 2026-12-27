"""Two projected walls at a singleton, including contacts to the large type."""
from fractions import Fraction as Q
from functools import lru_cache
from compact_wall import Local,I,lo,hi,up,low,O,Z,S,T,J_lower,angle,angle2,nnroot
from compact_singleton_axis import Single,compare,short
from compact_vertical_prices import orthogonal


def attach(typ):
    # For a retained rank-eight or rank-nine diagram a multiple
    # contact would create a cycle. All finite labels are covered.
    r = int(typ[1:])
    D = Local(typ,r+1,O)
    yield None,0
    for i in D.old:
        for k in (3,4,5):
            if D.d[i].l*angle2(k).l<1:
                yield i,k
        assert D.d[i].l*Q(3,4)>1


def domains(typ,cap,a,b,steps):
    # The singleton spatial coefficient R is positive. Its contact
    # has squared norm W. Then t^2>W and W<e(3+e)/(1+e)^2.
    r = int(typ[1:])
    assert r in (8,9) and 0<=a<b<1 and a*a<cap<=1
    D = Local(typ,r+1,O)
    for j,k in attach(typ):
        w = D.d[j]*angle2(k) if k else I(0)
        if w.l>=b*b*(3+b*b)/(1+b*b)**2:
            continue
        L = max(a,lo(w.l))
        U = hi(T(b*b))
        if L>=U:
            continue
        step = (U-L)/steps
        for m in range(steps):
            t = I(L+step*m,L+step*(m+1))
            vl,vu = max(a,J_lower(t.l*t.l)),min(t.u,b)
            assert vl<=vu
            if vl*vl>=cap:
                continue
            y = (w*(1-t**2)/(1-w)).root()
            lower = J_lower(min(1,y.l*y.l/(t.u*t.u)))
            if vl+y.l*lower>=t.u:
                continue
            yield j,k,w,t,I(vl,vu)


class Shared(Local):
    # One pair of height intervals in a complete rank-(n-1)+1 mixture.
    # All opposite walls use the same attached node j, ratio y and t.
    external = Single.external

    def __init__(self,name,cap,last,d):
        self.j,self.k,self.w,self.t,self.v = d
        self.total = cap
        self.root = (1-self.t**2).root()
        self.Rs = ((1-self.w)/(1-self.t**2)).root()
        self.y = (self.w*(1-self.t**2)/(1-self.w)).root()
        assert self.Rs.u>=1
        r = int(name[1:])
        super().__init__(name,r+1,cap-self.v.l**2,last)
        self.tilt = tuple(self.K[self.j][i]*self.y if self.k else I(0) for i in self.old)
        self.common = ()
        self.forced = tuple(J_lower(min(1,(v.l/self.t.u)**2)) for v in self.tilt)
        if self.k:
            self.common = (self.row([-x*self.y.l for x in self.axes[self.j]],self.v.l-self.t.u),)

    @lru_cache(100000)
    def radial(self,i,E,foreign):
        return Single.radial(self,i,E,foreign)

    def ranges(self,i,split):
        # The unanchored singleton has a faster radial contraction.
        if self.k:
            yield from super().ranges(i,split)
            return
        q = self.retained
        from compact_wall import Range
        for r in super().ranges(i,split):
            boxes = self.radial(i,r.kind.retained,r.foreign)
            parts = []
            for a,b in sorted((max(a,r.z0),min(b,r.z1)) for a,b in boxes
                              if b>=r.z0 and a<=r.z1):
                if parts and a<=parts[-1][1]+Q(1,1000):
                    parts[-1][1] = max(parts[-1][1],b)
                else:
                    parts.append([a,b])
            for a,b in parts:
                yield Range(r.kind,a,b,r.foreign)

    def make(self,cell,mode=1):
        i = cell.kind.i
        t,v,tilt = self.t,self.v,self.tilt[i]
        A = self.R[i]
        z = I(cell.z0,cell.z1)
        w = I(*cell.foreign)
        B = z*w.root()
        R,f,q = self.retained(i,cell.kind.retained)
        sigma = I(max(Z,1-q.u-w.u),1-q.l-w.l)
        h = self.d[i]-sigma*z**2
        if h.u<=0 or h.l>self.limit*self.d[i].u:
            return
        s = nnroot(h)
        # Contact of the actual normals, then the projected contact.
        foreign = (self.C[i][self.j]+z*f[self.j])/self.R[self.j]*self.y if self.k else 0
        a = s*t-foreign-B
        if a.u<0 or not z.u:
            return
        if z.l and not (a*self.Rs/z).allowed(positive=not self.k and not w.u):
            return
        actual = (a.l*self.Rs.l/z.u) if a.l>0 else Z
        if a.l>0 or (not self.k and not w.u):
            actual = max(actual,Q(1,2))
            if actual>Q(1,2):
                actual = max(actual,lo(Q(1,2)))
        ra = s*t-A*tilt-B
        if ra.u<0:
            return
        value = max(ra.l,actual*z.l/self.Rs.u)
        if value>ra.u:
            return
        G = I(value,ra.u)
        N,M = (1-q)*z**2,1+tilt**2-t**2
        det = N*M-G**2
        compare_to = []
        if det.u>0:
            den = A-B*tilt
            assert den.l>0
            X,Y = (s-B*t)/den,(t*A-tilt*s)/den
            if X.u>0 and Y.u>0:
                X,Y = I(max(0,X.l),X.u),I(max(0,Y.l),Y.u)
                if X.l**2+Y.l**2<1:
                    compare_to.append(compare(X,Y,v.u))
        if det.l<0:
            best = Z
            for x0,y0 in ((M,G),(G,N)):
                den = x0*s+y0*t
                if den.l>0:
                    X,Y = (x0*A+y0*tilt)/den,(x0*B+y0)/den
                    best = max(best,compare(X,Y,v.u))
            compare_to.append(best)
        if not compare_to:
            return
        nr = hi(1-q.l)
        mr = hi(M.u)
        tip = min(S,low(max(G.l/z.u,actual/self.Rs.u)/(nr*mr)))
        side = min(S,low(w.root().l/nr))
        side2 = min(S,low(tilt.l/mr))
        step = S//200
        b = max(self.forced[i],min(compare_to),orthogonal(up(v.u),tip//step*step,max(side,side2)//step*step))
        if b*b>=self.E or A.l*b>=s.u-B.l*v.l:
            return
        W = super().make(cell,mode)
        if not W:
            return
        v0 = [max(x,y) for x,y in zip(self.forced,W.low,strict=True)]
        v0[i] = max(b,v0[i])
        W.rows += self.common
        W.rows += tuple(self.row(self.axes[j],x) for j,x in enumerate(v0) if x>W.low[j])
        W.rows += (self.row([-a for a in W.native],B.l*v.l-s.u),)
        W.low = tuple(v0)
        return W
