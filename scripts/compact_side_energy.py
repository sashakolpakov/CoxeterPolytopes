"""Charge a shared side height in every row of the original tangent-space Gram test."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cached_property
from compact_wall import O,Z,I,S,lo,hi,low,up,Local
from compact_active_set import active
from compact_light_end import Metric
from compact_low_side import Low
from compact_singleton_pair import Shared
from compact_vertical_prices import Vertical


@dataclass(frozen=True)
class Linked:
    # If the outer test only uses the native space it gets the
    # valid projection with y set to an upper bound.
    axis: tuple
    other: int
    value: int
    high: Q

    @cached_property
    def native(self):
        assert self.other>=0
        return self.value+(-self.other*self.high//1)

    def __iter__(self):
        yield self.axis
        yield self.native

    def full(self):
        return self.axis+(self.other,),self.value


def price(D,original):
    # y = norm of the component opposite the large component.
    # x.n_i and y are all nonnegative. The original Gram majorant
    # gives a new one by appending an orthogonal unit vector.
    n = D.r
    assert n<14 and D.E<=D.total<=1 and 0<=D.bottom<=D.top<=1
    G = [row+[0] for row in D.dmin]+[[0]*n+[S]]
    lifted = active(Metric(G,False))
    fixed = [((0,)*n+(S,),low(D.bottom)),((0,)*n+(-S,),-up(D.top))]
    D.together = 0

    def estimate(rows,steps=28,limit=O):
        rows = tuple(rows)
        val = original(rows,steps,limit)
        if val>=min(limit,D.E) or not any(isinstance(t,Linked) for t in rows):
            return val
        L = list(fixed)
        for a in rows:
            if isinstance(a,Linked):
                L.append(a.full())
            else:
                h,c = a
                L.append((h+(0,),c))
        if lifted(L,steps,D.total)>=D.total:
            D.together += 1
            return D.E
        return val
    return estimate


def opposite(c,f):
    # Let t be the fixed coordinate at the base of a second projection.
    # f encloses t^2 and c encloses the other coordinate for intersection.
    if c.l<=0 or c.u<=0 or f.u>=1:
        return Z
    return min(c.l,(1-f.u)/c.u)


class Moments:
    def add_point(self,W,u,b,left,right):
        # u is the native displacement, b the other displacement.
        # left and right bound their squares from below.
        if not u or not b:
            return
        cost = 1-hi(max(Z,1-left-right))
        if cost<=0:
            return
        a = tuple(up(u*t.u) for t in self.axes[W.cell.kind.i])
        row = Linked(a,up(b),low(cost),self.top)
        W.rows += (row,)

    def terrace(self,W,times,paid):
        """Project the old vertex onto the new side first, then off d and A."""
        s = W.height
        i = W.cell.kind.i
        z = I(W.cell.z0,W.cell.z1)
        if isinstance(self,Low):
            H = self.wall_height
            a = min(t.l for t in times)
            b = max(t.u for t in times)
            product = (s-paid/I(a,b))*H
        else:
            t, = times
            root = (1-t**2).root()
            H = t/root
            product = (s*t-paid)/root
        if product.u<0:
            return False
        l = max(Z,product.l)
        if l or not W.cell.foreign[1]:
            l = max(l,z.l/2)
        if l>product.u:
            return False
        g = I(l,product.u)
        T = s+H*g
        side = hi(1+H.l**2)
        # In scaled units the projected wall is d+G+g c.
        # Use no old walls, the retained walls and small subsets
        # of a minimal obstruction. No sufficiency of this list
        # is required. All calculations have the same upper cap.
        masks = {0,self.chain[i]}
        for m in W.cell.kind.bad:
            for j in self.old:
                if m&(1<<j):
                    masks.add(m^(1<<j))
        for mask in sorted(masks):
            if mask and not any(mask&(1<<j) for j,a in W.beta):
                continue
            C = self.inverse(mask)
            B = [(j,a) for j,a in W.beta if mask&(1<<j)]
            G = [sum((c*C[k][j] for k,c in B),I(0)) for j in self.old]
            h = z**2-sum((c*G[j] for j,c in B),I(0))-g**2
            coef = g.l
            loss = hi(max(Z,-h.l))
            if h.u>0:
                # Projecting onto the whole spherical intersection
                # already gives a bound of sqrt(e*h).
                r = hi(self.total*h.u)
                if T.l:
                    a = lo(1+T.l**2/h.u)
                    value = T.u/(1+lo(1+T.u**2/h.u))
                    value += h.u*H.u**2/(2*T.l*a)
                    # The gain in the next line is valid on this
                    # branch only for the second of these upper bounds.
                    if value<r:
                        r = value
                        coef += max(Z,h.l)*H.l/T.u
                loss = max(loss,r)
            rhs = s.l+coef*H.l-loss
            if rhs>0:
                u = tuple(up(a.u-b.l) for a,b in zip(W.native,G))
                W.rows += (Linked(u,up(paid.u+coef*side),low(rhs),self.top),)
        return True

    def across(self,W):
        if not self.mark or W.cell.foreign[1]:
            return
        # c is the pure side opposite. Optionally project off its
        # simple neighbour. The selected large wall d misses all
        # the old side normals. The negative product is H*s.
        if isinstance(self,Low):
            H = self.wall_height
            sites = (O,Q(3,4)) if self.side.key[1]==(3,) else (O,)
        else:
            H = self.t/self.root
            sites = (O,)
        s = W.height
        z = I(W.cell.z0,W.cell.z1)
        g = H*s
        for sigma in sites:
            b = Z
            if 2*g.l>z.u:
                k = self.n-(2 if sigma==1 else 3)
                b = {6:Q('.448'),7:Q('.607'),8:Q('.6975')}[k]
            # If d projected off these normals is spacelike, apply
            # the corresponding face radius. Otherwise normalize the
            # timelike projection as a point of the chamber.
            h = z**2-g**2/sigma
            loss = hi(max(Z,-h.l,(self.total-b)*h.u))
            cost = s.l+g.l*H.l/sigma-loss
            if cost>0:
                q = (H**2+sigma).root()
                W.rows += (Linked(tuple(up(a.u) for a in W.native),
                                 up(g.u*q.u/sigma),low(cost),self.top),)

    def make(self,cell,mode=1):
        W = super().make(cell,mode)
        if not W:
            return
        self.across(W)
        i = cell.kind.i
        A = self.R[i]
        V = W.height/A
        paid = I(cell.z0,cell.z1)*I(*cell.foreign).root()
        times = self.other_times
        if not isinstance(self,Low):
            # One cell may already rule out a large part of the
            # possible interval for the singleton tangent.
            C = self.contact
            m,_ = C.supports(C.geom(cell.kind,cell.foreign),low(cell.z0),up(cell.z1))
            if not m:
                return
            a,b = (m&-m).bit_length()-1,m.bit_length()
            t = I(Q(C.grid[a][0],S),Q(C.grid[b][0],S))
            times = (t,)
            if C.costs[a]>self.bottom**2:
                W.rows += (Linked((0,)*self.r,S,low(lo(C.costs[a])),self.top),)
        if getattr(self,"stepside",False) and not self.terrace(W,times,paid):
            return
        for t in times:
            f = t**2
            # The whole rectangle down to zero in both directions
            # is feasible, by the edges at the old vertex, the
            # comparison point and convexity in Klein coordinates.
            # For a foreign component contact at j the cosine to
            # a specified direction is in [0,1]. Taking the entire
            # range gives a common lower bound on the displacement.
            c = (W.height-I(0,paid.u)*t)/A
            u = opposite(c,f)
            self.add_point(W,u,t.l,u*u,f.l)
            if not paid.u:
                y = opposite(t,V**2)
                self.add_point(W,V.l,y,V.l**2,y*y)
        # Only for singleton or dihedral chambers carrying the
        # global marked height estimate. Native plus foreign projections.
        if self.mark:
            W.rows += (Linked(tuple(up(a.u) for a in W.native),up(paid.u),
                           low(W.height.l-cell.z1*Q(11,20)),self.top),)
        return W


class Triangle(Moments,Low):
    def __init__(self,name,energy,last,d,a,b):
        assert 5<=int(name[1:])<=12
        super().__init__(name,energy,last,d,a,b)
        self.other_times = self.t
        self.bottom,self.top = lo(a),hi(b)
        self.mark = self.n in (9,10)


class Singleton(Moments,Shared):
    def __init__(self,name,energy,last,entry):
        super().__init__(name,energy,last,entry)
        assert not self.w.u
        self.other_times = (self.t,)
        self.bottom,self.top = self.v.l,self.v.u
        self.mark = self.n in (9,10)


class Small(Moments,Vertical):
    def __init__(self,name,energy,last,a,b,tlo,thi):
        super().__init__(name,energy,last,a,b,tlo,thi)
        self.other_times = (self.t,)
        self.bottom,self.top = self.v.l,self.v.u
        self.total = energy
        self.mark = self.n in (9,10)


def regression():
    # One lower bound in a two-dimensional face accounts for the
    # whole norm. Standalone it gives only X >= .1.
    class Data:
        r = 1
        dmin = [[S]]
        E,total = Q('.35'),Q('.4')
        bottom,top = Q('.2'),Q('.8')
    data = Data()
    solve = price(data,active(Metric([[S]],False)))
    row = Linked((S,),S,9*S//10,data.top)
    assert tuple(row)==((S,),S//10)
    assert solve([row])==data.E and data.together==1
    row = Linked((S,),S,8*S//10,data.top)
    assert solve([row])<data.E and data.together==1
