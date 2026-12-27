"""Common singleton distance ranges before any further subdivision.

Each bin represents a closed interval. Every product bound is rounded
outwards at fixed scale, including endpoints shared by two bins.
"""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from compact_contact_strips import Strip,ContractedFaces,LocalRefine,mask_range
from compact_wall import Range,S,low,up,lo,hi,J_lower
from compact_singleton_axis import bands


def first_true(n,test):
    # n denotes an empty successful suffix.
    a,b = -1,n
    while a+1<b:
        k = (a+b)//2
        if test(k):
            b = k
        else:
            a = k
    return b


class Radial(Strip):
    def __init__(self,D,slots):
        super().__init__(D)
        assert self.single and not getattr(D,'k',0) and slots>0
        self.count = slots
        self.all = (1<<slots)-1
        a,b = low(D.t.l),up(D.t.u)
        assert 0<=a<b<=S
        t = [a+(b-a)*k//slots for k in range(slots+1)]
        self.grid = tuple((x,isqrt(S*S-x*x)) for x in t)
        self.costs = tuple(J_lower(Q(x*x,S*S))**2 for x in t)
        labels = [tuple((low(g.l),up(g.u))) for g in bands()]
        labels[-1] = labels[-1][0],None
        self.labels = labels
        self.anchors = [0,0,0]

    @lru_cache(65000)
    def geom(self,k,foreign):
        u = super().geom(k,foreign)
        # hi(0) uses a positive rounding allowance even for exact zero.
        # In a singleton slot Q=0 is an exact absence of contact.
        if foreign[1]==0:
            u.prefix = (0,0)
        return u

    @lru_cache(240000)
    def supports(self,u,x,X):
        a,b = u.prefix
        d,D = u.lower(X),u.upper(x)
        if D<=0:
            return 0,()
        s,t = isqrt(d*S),isqrt(D*S)+1
        N = self.count
        mask = 0
        covers = []
        def lower(k):
            z,r = self.grid[k+1]
            return t*z*S>=x*(a*S+g*r)
        def upper(k):
            z,r = self.grid[k]
            return s*z*S>X*(b*S+G*(r+1))
        for g,G in self.labels:
            if G==0 and not b:
                continue
            l = first_true(N,lower)
            if l==N:
                break
            h = first_true(N,upper) if G is not None else N
            if h<=l:
                continue
            m = (1<<h)-(1<<l)
            mask |= m
            covers.append((g,G,m))
        return mask,tuple(covers)

    @lru_cache(180000)
    def arc(self,u,k,g,upper):
        # z^2=D_i t^2 / ((1-q-Q)t^2 + (beta+g sqrt(1-t^2))^2).
        t,r = self.grid[k]
        if not t or g is None:
            assert not upper
            return 0
        d,b,c = u.d[upper],u.prefix[not upper],u.c[not upper]
        h = b*S+g*(r+int(not upper))
        den = c*t*t*S+h*h
        assert den>0
        return isqrt(d*t*t*S**3//den)+int(upper)

    def pair(self,u,v,x,X,y,Y):
        if not self.supports(u,x,X)[0]&self.supports(v,y,Y)[0]:
            self.anchors[0] += 1
            return
        return super().pair(u,v,x,X,y,Y)

    def anchored(self,cells,mask=None):
        if mask is None:
            mask = self.all
        parts = []
        for c in cells:
            u = self.geom(c.kind,c.foreign)
            possible,terms = self.supports(u,low(c.z0),up(c.z1))
            mask &= possible
            if not mask:
                self.anchors[1] += 1
                return
            parts.append((u,terms))
        narrowed = []
        for c,(u,terms) in zip(cells,parts,strict=True):
            low0,high0 = up(c.z1),low(c.z0)
            for g,G,m in terms:
                v = m&mask
                if not v:
                    continue
                l,h = (v&-v).bit_length()-1,v.bit_length()
                low0 = min(low0,self.arc(u,l,G,False))
                high0 = max(high0,self.arc(u,h,g,True))
            a,b = max(c.z0,Q(low0,S)),min(c.z1,Q(high0,S))
            if a>b:
                return
            if a>c.z0 or b<c.z1:
                self.anchors[2] += 1
                c = Range(c.kind,a,b,c.foreign)
            narrowed.append(c)
        return tuple(narrowed),mask

    def bundle(self,cells,count=6):
        mask = self.all
        for j in range(3):
            q = self.anchored(cells,mask)
            if not q:
                return
            a,m = q
            a = super().bundle(a,count)
            if not a:
                return
            if m==mask and a==cells:
                return a
            cells,mask = a,m
        return cells

    def price(self,cells):
        mask = self.all
        for c in cells:
            u = self.geom(c.kind,c.foreign)
            mask &= self.supports(u,low(c.z0),up(c.z1))[0]
        if not mask:
            return Q(1)
        return max(self.D.v.l**2,self.costs[(mask&-mask).bit_length()-1])


class SharedTimes(ContractedFaces):
    def __init__(self,D,*args,**kwargs):
        super().__init__(D,*args,**kwargs)
        C = self.contact
        self.bins = [[C.supports(C.geom(u.wall.cell.kind,u.wall.cell.foreign),u.z,u.Z)[0]
                      for u in p] for p in self.states]

    def prune(self,masks):
        if not masks:
            return None
        while masks:
            masks = super().prune(masks)
            if not masks:
                return
            common = self.contact.all
            for i,M in enumerate(masks):
                a = 0
                for k in mask_range(M):
                    a |= self.bins[i][k]
                common &= a
            if not common:
                return
            test = tuple(sum(1<<k for k in mask_range(M) if common&self.bins[i][k])
                         for i,M in enumerate(masks))
            if test==masks:
                return masks
            masks = test

    def energy(self,masks,more=()):
        b = super().energy(masks,more)
        C = self.contact
        m = C.all
        for i,M in enumerate(masks):
            if M and not M&(M-1):
                m &= self.bins[i][M.bit_length()-1]
        if not m:
            return Q(1)
        # Express the lower bound with the original vertical cap.
        return b+max(0,C.costs[(m&-m).bit_length()-1]-C.D.v.l**2)


class Anchored(LocalRefine):
    def eliminate(self,cells,level=0):
        cells = self.contact.bundle(cells)
        if not cells:
            return True
        limit = self.D.total-self.contact.price(cells)
        if limit<=0:
            return True
        W = [self.state(c) for c in cells]
        if not all(W):
            return True
        rows = [row for u in W for row in u.wall.rows]
        if self.D.estimate(rows,self.steps,limit)>=limit:
            return True
        return super().eliminate(cells,level)
