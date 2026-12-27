"""Project a single point relative to several walls sharing one retained set.

The linear rows below are sufficient consequences of the Gram tests.
A proposed multiplier never removes a cell without an exact comparison.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache

from compact_wall import I,S,O,Z,lo,hi,low,up
from compact_contact_strips import Contract
from compact_wall_refine import Refine
from compact_moved_rows import Moved
from compact_face_budget import HeavyRefine


def positive_solve(gram,heights):
    # Return the nonnegative solution if the symmetric Z-matrix is
    # positive definite. No numerical inverse or eigenvalue estimate.
    n = len(heights)
    a = [list(row)+[h] for row,h in zip(gram,heights)]
    for j in range(n):
        if a[j][j]<=0:
            return
        for k in range(j+1,n):
            w = -a[k][j]/a[j][j]
            if w:
                for h in range(j+1,n+1):
                    a[k][h] += w*a[j][h]
    ans = [Z]*n
    for j in reversed(range(n)):
        v = (a[j][n]-sum(a[j][k]*ans[k] for k in range(j+1,n)))/a[j][j]
        assert v>=0
        ans[j] = v
    return tuple(ans)


def contact(U,r,h):
    # In the actual gram G <= U, so G*q<=s if q solves U*q=h<=s.
    q = positive_solve(U,h)
    if not q:
        return
    x = sum(a*b for a,b in zip(q,h))
    d = sum(q[i]*q[j]*r[i][j] for i in range(len(q)) for j in range(len(q)))
    if d<=0:
        return
    assert d<=x
    b = 1+x-hi(1+2*x-d)
    if b>0:
        yield q,b


def rays(U,r,h):
    # Eliminate one normal against the others. If even the upper
    # enclosure has nonpositive Schur complement, the result is
    # feasible without p. Matrix comparisons have entrywise order.
    n = len(U)
    for i in range(n):
        t = [j for j in range(n) if i!=j]
        G = [[U[a][b] for b in t] for a in t]
        q = positive_solve(G,[-U[i][a] for a in t])
        if q is None or U[i][i]+sum(U[i][a]*w for a,w in zip(t,q))>0:
            continue
        q = q[:i]+(O,)+q[i:]
        d = sum(q[a]*q[b]*r[a][b] for a in range(n) for b in range(n))
        assert d<=0
        v = sum(a*b for a,b in zip(h,q))-hi(-d)
        if v>0:
            yield q,v


class Clusters:
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.tests = [0,0,0]

    @lru_cache(32000)
    def entry(self,u,M):
        w = u.wall
        if not w.cell.z0:
            return
        z = I(w.cell.z0,w.cell.z1)
        if M:
            v,d,g = self.projected(w,M)
            a = d/z**2
        else:
            v = w.native
            a = 1-I(*w.cell.foreign)
        return w.height.l/z.u,tuple(y.u for y in (c/z for c in v)),a

    @lru_cache(60000)
    def product(self,u,v,M):
        C = self.polygon.interval(u,v)
        if C is None or C[1] is None:
            return
        a,b = C
        g = I(Q(a,S),Q(b,S))
        if M:
            G = self.projected(u.wall,M)[2]
            z = I(u.wall.cell.z0,u.wall.cell.z1)*I(v.wall.cell.z0,v.wall.cell.z1)
            g += sum((c*G[i] for i,c in v.wall.beta if M&(1<<i)),I(0))/z
        return -g

    @lru_cache(24000)
    def group(self,part,M):
        if any(self.overlap(u,v) for u,v in combinations(part,2)):
            return ()
        data = [self.entry(u,M) for u in part]
        if not all(data):
            return ()
        H,V,A = zip(*data)
        n = len(part)
        G = [[None]*n for _ in part]
        for i,u in enumerate(part):
            G[i][i] = A[i]
            for j in range(i):
                w = self.product(part[j],u,M)
                if w is None:
                    return ()
                G[i][j] = G[j][i] = w
        U = [[w.u for w in row] for row in G]
        R = [[w.l for w in row] for row in G]
        out = []
        self.tests[0] += 1
        for t,method in enumerate((contact,rays),1):
            for q,d in method(U,R,H):
                B = tuple(up(sum(x*y for x,y in zip(q,col))) for col in zip(*V))
                out.append((B,low(d)))
                self.tests[t] += 1
            if out:
                break
        return tuple(out)

    def eliminate(self,cells,level=0):
        if len(cells)<3:
            return super().eliminate(cells,level)
        cells = self.contact.bundle(cells)
        if not cells:
            return True
        W = [self.state(c) for c in cells]
        if not all(W):
            return True
        D = self.D
        rows = [y for u in W for y in u.wall.rows]
        for u,v in combinations(W,2):
            extra = self.joint(u,v)
            if extra is None:
                return True
            rows.extend(extra)
        if D.estimate(rows,self.steps,D.E)>=D.E:
            return True
        for n in range(3,min(D.degree,len(W))+1):
            before = len(rows)
            for part in combinations(W,n):
                rows.extend(self.group(part,0))
                if D.masked:
                    M = D.all
                    for u in part:
                        M &= D.chain[u.i]
                    if M and any(M&(1<<j) for u in part for j,m in u.sig):
                        rows.extend(self.group(part,M))
            if len(rows)>before and D.estimate(rows,self.steps,D.E)>=D.E:
                return True
        return super().eliminate(cells,level)


class Joined(Clusters,Contract,Refine):
    pass


class Held(Clusters,Contract,HeavyRefine):
    pass


class Walk(Clusters,Contract,Moved):
    pass
