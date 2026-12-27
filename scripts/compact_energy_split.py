"""Use two quadratic inequalities in the same vector on a B or D diagram."""
from fractions import Fraction as Q
from functools import lru_cache
from compact_wall import Local,I,O,Z,S,hi,lo,low,up,T
from compact_light_end import Metric
from compact_row_choice import accelerator


class Oriented(Local):
    """Number the diagram from the ordinary end or the other end."""
    def __init__(self,name,n,energy,last,k,L,p,side,slices):
        r = int(name[1:])
        assert name[0] in 'BD' and 2<=k<=r-2 and energy>=p>0
        assert L>0 and slices>0 and side in ('left','right')
        base = Local(name,n,energy,last)
        self.__dict__.update(base.__dict__)
        self.k,self.L,self.p,self.left = k,L,p,side=='left'
        self.slices = slices
        if name[0]=='D':
            order = list(range(r-1,2,-1))+[0,1,2]
        else:
            order = list(range(r))
        if not self.left:
            order.reverse()
        self.order = order
        # Rebuild the old Gram, inverse, duals and energy form in
        # the chosen order before any opposite-wall calculation.
        self.edges = [(order.index(i),order.index(j),m) for i,j,m in base.edges]
        self.tree = [[] for _ in self.old]
        for i,j,m in self.edges:
            self.tree[i].append((j,m))
            self.tree[j].append((i,m))
        self.bonds = self.interactions = tuple((min(i,j),max(i,j)) for i,j,m in self.edges)
        self.C = tuple(tuple(base.C[i][j] for j in order) for i in order)
        self.d = tuple(base.d[i] for i in order)
        self.R = tuple(base.R[i] for i in order)
        self.axes = tuple(tuple(base.axes[i][j] for j in order) for i in order)
        self.K = tuple(tuple(base.K[i][j] for j in order) for i in order)
        self.dmin = self.energy_gram()
        same = self.inverse(self.all)
        for i in self.old:
            for j in self.old:
                x,y = same[i][j],self.C[i][j]
                assert x.l==y.l and x.u==y.u
        self.prefix_cap = []
        for j in self.old:
            # Coordinates run from 1 to r in the proof.
            if self.left:
                q = (hi(p)+L*hi(Q(j+1,2)))**2 if j<k else O
            else:
                t = r-j
                if name[0]=='D':
                    t = min(t,r-1)
                def cost(m):
                    return (p+L*L*m/2)**2/(2*L*L*m)
                q = max(cost(t),cost(r)) if t>=k else O
            self.prefix_cap.append(min(self.E,q))
        assert self.prefix_cap==sorted(self.prefix_cap)
        self.qmax = [T(t) for t in self.prefix_cap]
        self.sqrt = I(lo(2),hi(2))
        # Column of the new linear row at coefficient S_0.
        self.stats = [0,0,0]

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if not w:
            return
        if any(a*a>=b for a,b in zip(w.low,self.prefix_cap,strict=True)):
            return
        if any(w.h.l>=self.qmax[i]*w.axis[i].u**2 for i in w.forced):
            return
        return w

    def end(self,a):
        # Upper bound sqrt(2)*a, for either sign of the integer.
        return -((-(a*(self.sqrt.u if a>=0 else self.sqrt.l)))//1)

    @lru_cache(75000)
    def transform(self,row):
        y,b = row
        k = self.k
        if self.left:
            # A functional supported on the first k spatial coordinates.
            last = ([*y[k-1:-2],2*y[-2],2*y[-1]] if self.kind[0]=='D'
                    else [*y[k-1:-1],self.end(y[-1])])
            z = max(last)
            w = (0,*y[:k-1],z)
            return tuple(w[i+1]-w[i] for i in range(k)),(2*b-self.L*z)//1
        # First k spatial coordinates have a common coefficient m.
        a = y[::-1]
        m = max(-((-a[i-1])//i) for i in range(1,k+1))
        w = (k*m,*a[k:])
        v = [w[i]-w[i-1] for i in range(1,len(w)-1)]
        if self.kind[0]=='D':
            v[-1] += w[-1]
            v.append(w[-1]-w[-2])
        else:
            v.append(self.end(w[-1])-w[-2])
        return (m,*v),2*b

    def additional(self,native):
        """A lower bound under the chosen strict quadratic cap.

        Only the value >= E carries an extra conclusion. The other
        values remain certified lower bounds for the original energy.
        """
        k,L = self.k,self.L
        length = k if self.left else self.r-k+1
        H = [[S*int(i==j) for j in range(length)] for i in range(length)]
        if not self.left:
            H[0][0] = k*S
            ends = [hi(2*k*self.E)*j/self.slices for j in range(self.slices+1)]
            regions = []
            for i in range(self.slices):
                a,b = ends[i:i+2]
                c = (a+b)/2-k*L
                cap = 2*self.p+k*L**2+(c*c-a*b)/k
                pos = (S,)+(0,)*(length-1)
                neg = (-S,)+(0,)*(length-1)
                regions.append((c,cap,[(pos,low(a-c)),(neg,low(c-b))]))
            regions.sort(key=lambda t:abs(t[0]+k*L-hi(2*k*self.E)*Q(3,4)))
        G = Metric(H,True)
        def bound(rows,steps=28,limit=O):
            rows = tuple(rows)
            ordinary = native(rows,steps,limit)
            self.stats[0] += 1
            if ordinary>=min(limit,self.E):
                return ordinary
            changed = tuple(self.transform(y) for y in rows)
            if self.left:
                test = 2*self.p
                if G.estimate(changed,steps,test)<test:
                    return ordinary
            else:
                for c,test,slab in regions:
                    if test<=0:
                        continue
                    block = [(v,(t-c*v[0])//1) for v,t in changed]
                    self.stats[1] += 1
                    if G.estimate(block+slab,steps,test)<test:
                        return ordinary
            self.stats[2] += 1
            return self.E
        return bound
