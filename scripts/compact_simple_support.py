"""Small support inequalities from simultaneous simply laced walls.

No all-simple induced subdiagram can fail to be spherical in a compact
Coxeter polytope. Use old-to-new bonds and the actual product interval.
"""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from compact_wall import S,I,Z,O,hi,lo,up,low,bits
from compact_corner_products import positive_solve
from compact_nested_faces import TwoFaces
from compact_contact_strips import LocalRefine


@lru_cache(32768)
def test_gram(n,m,edges):
    """A simple Gram upper bound on n old and m new normals."""
    N = n+m
    G = [[Q(int(i==j)) for i in range(N)] for j in range(N)]
    for i,j in edges:
        G[i][j] = G[j][i] = Q(-1,2)
    q = positive_solve(G,[Z]*n+[O]*m)
    if q is None:
        return
    # q^tGq = q^t (0,1) and q is nonnegative.
    return q[:n],q[n:],sum(q[n:])


class Systems:
    def __init__(self,D):
        self.D = D
        self.tests = [0,0,0]

    @lru_cache(30000)
    def normals(self,sig,contacts):
        D = self.D
        permitted = D.all
        for s in sig:
            for i,j in s:
                if j!=3:
                    permitted &= ~(1<<i)
        old = [permitted]
        for i,j,k in D.edges:
            if k!=3 and permitted>>i&1 and permitted>>j&1:
                old = [a&~(1<<b) for a in old for b in (i,j)]
        ans = []
        for a in old:
            h = set(i for s in sig for i,j in s if a>>i&1)
            keep = sorted(i for p in D.parts(a) if h.intersection(p) for i in p) if h else []
            n = len(keep)
            if n+len(sig)>D.n:
                return
            ix = {j:k for k,j in enumerate(keep)}
            edges = [(ix[i],ix[j]) for i,j,k in D.edges if i in ix and j in ix]
            edges += [(k+n,ix[i]) for k,s in enumerate(sig) for i,j in s if i in ix]
            edges += [(i+n,j+n) for i,j in contacts]
            cert = test_gram(n,len(sig),tuple(sorted(edges)))
            if not cert:
                return
            oldpart,newpart,cost = cert
            ans.append((tuple(zip(keep,oldpart)),newpart,cost))
        return tuple(ans)

    @lru_cache(45000)
    def support(self,W,contacts):
        self.tests[0] += 1
        sets = self.normals(tuple(w.sig for w in W),contacts)
        if not sets:
            self.tests[1] += 1
            return
        D = self.D
        if any(w.Q or not w.wall.cell.z0 for w in W):
            return ()
        # Every new wall used in these particular rows is pure in D.
        rows = []
        for old,q,cost in sets:
            if not old and not contacts:
                continue
            s = Z
            co = [Z]*D.r
            for w,v in zip(W,q,strict=True):
                a = w.wall
                z = I(a.cell.z0,a.cell.z1)
                s += v*a.height.l/z.u
                co = [x+v*(y/z).u for x,y in zip(co,a.native,strict=True)]
            for j,b in old:
                co[j] -= b
            loss = hi(D.chamber*cost)
            if s>loss:
                rows.append(D.row(co,s-loss))
                self.tests[2] += 1
        return tuple(rows)


class SimpleTest:
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.ade = Systems(self.D)

    @lru_cache(90000)
    def contact_kind(self,u,v):
        # Return one when a simple bond is forced, zero as a lower
        # bound, and -1 when the all-simple test need not apply.
        if self.overlap(u,v):
            return -1
        limits = self.polygon.interval(u,v)
        if not limits:
            return -1
        l,h = limits
        if h is None:
            return -1
        a,b = 0,0
        if u.Q and v.Q:
            if u.common_axis:
                a = low(lo(u.P*v.P))
            b = up(hi(u.Q*v.Q))
        if h-a>=S*7071//10000:
            return -1
        return int(l>b)

    @lru_cache(40000)
    def joint(self,u,v):
        rows = super().joint(u,v)
        if rows is None:
            return
        k = self.contact_kind(u,v)
        if k<0:
            return rows
        extra = self.ade.support((u,v),((0,1),) if k else ())
        if extra is not None:
            return rows+extra

    def eliminate(self,cells,level=0):
        if self.D.degree<3 or len(cells)<3:
            return super().eliminate(cells,level)
        W = [self.state(c) for c in cells]
        if not all(W):
            return True
        rows = []
        for n in range(3,min(len(W),self.D.degree)+1):
            for K in combinations(W,n):
                edges = []
                for i,j in combinations(range(n),2):
                    k = self.contact_kind(K[i],K[j])
                    if k<0:
                        break
                    if k:
                        edges.append((i,j))
                else:
                    support = self.ade.support(K,tuple(edges))
                    if support is None:
                        return True
                    rows.extend(support)
        if rows:
            for w in W:
                rows.extend(w.wall.rows)
            for u,v in combinations(W,2):
                extra = self.joint(u,v)
                if extra is None:
                    return True
                rows.extend(extra)
            if self.D.estimate(rows,self.steps,self.D.E)>=self.D.E:
                return True
        return super().eliminate(cells,level)


class SphericalPairs(SimpleTest,TwoFaces):
    pass


class LocalSimple(SimpleTest,LocalRefine):
    pass
