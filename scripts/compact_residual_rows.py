"""Signed Schur-complement bounds for actual wall distances.

All forms refer to the original interior point and all Gram products use
the original normals, possibly projected off a common set of old normals.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from compact_wall import I,S,Z,O,up,low,hi,lo,encl,angle
from compact_wall_refine import Refine
from compact_contact_strips import Contract
from compact_face_budget import HeavyRefine


def residual(diag,interval,cost=O):
    # Diagonal of f, then one or two columns of products:
    # one held normal has (u,r) with r=-<c,f>;
    # two have (u,v,g,r,t) with g=-<c,d>.
    if len(interval)==2:
        u,r = interval
        if u.l<=0:
            return
        a = r.l/u.u
        h = diag.u-a*r.l
        l = diag.l-r.u*r.u/u.l
        return (a,),hi(max(Z,cost*h,-l))
    u,v,g,r,t = interval
    dl = u.l*v.l-g.u**2
    if dl<=0 or u.l<=0 or v.l<=0:
        return
    dh = u.u*v.u-g.l**2
    a = (v.u*r.l+g.l*t.l)/dh
    b = (u.u*t.l+g.l*r.l)/dh
    A = (v.l*r.u+g.u*t.u)/dl
    B = (u.l*t.u+g.u*r.u)/dl
    h = diag.u-a*r.l-b*t.l
    l = diag.l-A*r.u-B*t.u
    return (a,b),hi(max(Z,cost*h,-l))


class Schur:
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.stats = [0,0,0]

    @lru_cache(80000)
    def native_gap(self,u,v):
        interval = self.polygon.interval(u,v)
        if not interval or interval[1] is None:
            return
        return I(Q(interval[0],S),Q(interval[1],S))

    @lru_cache(80000)
    def record(self,u,M):
        # Return the unscaled projected diagonal and a lower affine
        # bound for its F-value. Positivity lets us divide the
        # scaled distance by the larger endpoint of z.
        w = u.wall
        k = w.cell.kind
        z = w.cell.z1
        if not z:
            return
        if not M:
            return 1-I(*w.cell.foreign),(),w.height.l/z,tuple(x.u/z for x in w.native)
        C = self.D.inverse(M)
        old = tuple((j,m) for j,m in u.sig if M&(1<<j))
        if any(m==-1 for j,m in old):
            return
        G = tuple(sum((angle(m)*C[j][i] for j,m in old),I(0)) for i in self.D.old)
        delta = 1-I(*w.cell.foreign)-sum((angle(m)*G[j] for j,m in old),I(0))
        # F(d)>0 and the removed old coefficients give nonnegative F.
        return delta,G,w.height.l/z,tuple(x.u/z-y.l for x,y in zip(w.native,G))

    @lru_cache(16384)
    def mixed(self,u,v,M):
        g = self.native_gap(u,v)
        if g is None or not M:
            return g
        first = self.record(u,M)
        if not first:
            return
        G = first[1]
        return g+sum((angle(m)*G[j] for j,m in v.sig if M&(1<<j)),I(0))

    def row(self,parts,weights,L):
        r = sum(c*d[2] for c,d in zip(weights,parts,strict=True))-L
        if r<=0:
            return
        V = tuple(up(sum(a*b for a,b in zip(weights,y,strict=True))) for y in zip(*(d[3] for d in parts)))
        return V,low(r)

    @lru_cache(32768)
    def joint(self,u,v):
        rows = super().joint(u,v)
        if rows is None or self.overlap(u,v):
            return rows
        D = self.D
        masks = {0,D.chain[u.i]&D.chain[v.i]}
        if D.schur_masks>1:
            base = D.chain[u.i]&D.chain[v.i]
            for j,m in (*u.sig,*v.sig):
                if base&(1<<j):
                    masks.add(1<<j)
                    masks.add(base^(1<<j))
        out = []
        for M in masks:
            U,V = self.record(u,M),self.record(v,M)
            if not U or not V:
                continue
            g = self.mixed(u,v,M)
            if g is None:
                continue
            for p,q in ((U,V),(V,U)):
                ans = residual(p[0],(q[0],g),D.E)
                if ans is None:
                    continue
                a,L = ans
                if L==0:
                    return
                w = self.row((p,q),(O,*a),L)
                if w:
                    out.append(w)
        self.stats[0] += len(out)
        return rows+tuple(out)

    @lru_cache(32768)
    def three(self,u,v,w):
        D = self.D
        t = (u,v,w)
        if any(self.overlap(i,j) for i,j in combinations(t,2)):
            return ()
        masks = {0}
        if D.schur_masks:
            masks.add(D.chain[u.i]&D.chain[v.i]&D.chain[w.i])
        rows = []
        for M in masks:
            parts = [self.record(i,M) for i in t]
            if not all(parts):
                continue
            gaps = [self.mixed(t[(i+1)%3],t[(i+2)%3],M) for i in range(3)]
            if any(g is None for g in gaps):
                continue
            for i in range(3):
                j,k = (i+1)%3,(i+2)%3
                P,U,V = parts[i],parts[j],parts[k]
                ans = residual(P[0],(U[0],V[0],gaps[i],gaps[k],gaps[j]),D.E)
                if ans is None:
                    continue
                a,L = ans
                w = self.row((P,U,V),(O,*a),L)
                if w:
                    rows.append(w)
        self.stats[1] += 1
        self.stats[2] += len(rows)
        return tuple(rows)

    def eliminate(self,cells,level=0):
        if len(cells)<3 or not self.D.triplets:
            return super().eliminate(cells,level)
        D = self.D
        cells = self.contact.bundle(cells)
        if not cells:
            return True
        W = [self.state(c) for c in cells]
        if not all(W):
            return True
        rows = [row for u in W for row in u.wall.rows]
        for u,v in combinations(W,2):
            p = self.joint(u,v)
            if p is None:
                return True
            rows.extend(p)
        if D.estimate(rows,self.steps,D.E)>=D.E:
            return True
        for u,v,w in combinations(W,3):
            rows.extend(self.three(u,v,w))
        if D.estimate(rows,2*self.steps,D.E)>=D.E:
            return True
        return super().eliminate(cells,level)


class Unrestricted(Schur,Contract,Refine):
    pass


class Connected(Schur,Contract,HeavyRefine):
    pass


class DistanceCap:
    """Add a bound for F on all actual wall normals in this component."""
    def old_budget(self):
        h = self.height_cap
        if not h:
            return ()
        return tuple((tuple(-S*int(i==j) for j in self.old),low(-h)) for i in self.old)

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if not w:
            return
        if self.height_cap:
            x = self.outside_cap
            cost = self.height_cap+hi(x*cell.foreign[1])
            w.rows += (self.row(w.native,w.height.l-cell.z1*cost),)
            w.rows += self.old_budget()
        return w


class ForeignFace:
    """Heavy bonds with the old component or the opposite singleton."""
    def make(self,cell,mode=1):
        from compact_face_budget import savings,slopes,available
        w = super().make(cell,mode)
        if not w:
            return
        reserve = self.total-savings(self.n)
        assert reserve>0
        z = I(cell.z0,cell.z1)
        beta = I(*cell.foreign).root()
        t,v = self.t,self.v
        D = hi(v.u**2)
        A = z.u*beta.u*D
        native = list(w.native)
        rows = []
        k = cell.kind
        for i,m in k.retained+((k.i,k.label),):
            if abs(m)<4:
                continue
            g = angle(m).l
            for a in slopes(g):
                y = list(native)
                y[i] -= a*z
                b = available(reserve,a,g)
                rows.append(self.row(y,w.height.l-A-z.u*b))
        def mark(g,d):
            if g.l<=Q(1,2):
                return
            for a in (O,) if g.u>=1 else slopes(g.l):
                b = available(reserve,a,g.l)
                if g.u>=1:
                    b = max(b,hi(2*(g.u-1)))
                price = w.height.l-A+(z*(a*d-b)).l
                rows.append(self.row(native,price))
        mark(beta,v)
        if z.l and not getattr(self,'k',0):
            g = (w.height*t/z-beta)/self.root
            d = I(max(Z,t.l-v.u),t.u-v.l)/self.root
            mark(g,d)
        w.rows += tuple(rows)
        return w
