"""Linear inequalities at actual replacement vertices, in the original variables.

The only unknown on the right of every returned row is x at the original
point. The moved functional need not take its maximum at the new vertex.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from compact_wall import I,O,Z,S,Local,lo,hi,up,low,encl,nnroot,bits
from compact_wall_refine import Refine


@lru_cache(None)
def sectors(k,m):
    # Parameterize the slope by ((1-t),t); the first normalized
    # coefficient decreases, the second increases on the interval.
    K = Q(k,10**6)
    L = Q(2)*K/(1+K)
    assert L>Q(1,2)
    lam = hi(L)
    eta = hi(1-L)
    def upper(j):
        a,b = Q(m-j,m),Q(j,m)
        return a/lo(a*a+b*b+2*K*a*b)
    return [(eta,lam*upper(j),lam*upper(m-j-1)) for j in range(m)]


class Vertex:
    def __init__(self,D,states,mask,gap=None):
        # Input consists of independent local walls, projected off
        # the old retained set. This test uses no foreign contacts.
        self.D = D
        self.cells = states
        self.R = mask
        self.active = tuple(bits(mask))
        self.t = m = len(states)
        self.index = tuple(range(m))
        self.ok = False
        if any(a.Q for a in states):
            return
        assert m in (1,2)
        C = self.C = D.inverse(mask)
        G,H,V = [],[],[]
        for state in states:
            w = state.wall
            x = [encl(sum((z*C[j][k] for j,z in w.beta),I(0))) for k in D.old]
            G.append(x)
            H.append(encl(w.charge-sum((z*x[j] for j,z in w.beta),I(0))))
            V.append([a-b for a,b in zip(w.native,x,strict=True)])
        if m==1:
            if H[0].l<=0:
                return
            J = [[encl(1/H[0])]]
        else:
            a,b = H
            c = encl(gap+sum((z*G[0][j] for j,z in states[1].wall.beta),I(0)))
            if a.l<=0 or b.l<=0 or a.l*b.l<=c.u**2:
                return
            det = a*b-c**2
            J = [[encl(b/det),encl(c/det)],[encl(c/det),encl(a/det)]]
        self.J,self.G,self.V = J,G,V
        self.s = [v.wall.height for v in states]
        self.alpha = [encl(sum((a*t for a,t in zip(row,self.s)),I(0))) for row in J]
        self.time = encl((1+sum((a*t for a,t in zip(self.alpha,self.s)),I(0))).root())
        self.ok = True
        self.cache = {}

    def dual(self,i):
        # A dual vector is represented by its part on old normals
        # and coefficients of the projected new normals.
        if i in self.cache:
            return self.cache[i]
        if i>=0:
            A = self.C[i]
            B = [encl(sum((self.G[t][i]*self.J[t][k] for t in self.index),I(0))) for k in self.index]
            N = self.C[i][i]+sum((self.G[t][i]*B[t] for t in self.index),I(0))
        else:
            j = ~i
            A,B = [I(0)]*self.D.r,self.J[j]
            N = self.J[j][j]
        result = A,B,N.root()
        self.cache[i] = result
        return result

    def cosine(self,i,j):
        U,V,R = self.dual(i)
        M,W,T0 = self.dual(j)
        if j<0:
            a = V[~j]
        else:
            a = U[j]+sum((self.G[t][j]*V[t] for t in self.index),I(0))
        return max(Z,a.l/(R.u*T0.u))

    def line(self,i,j,eta,a,b):
        # 1+alpha.F(projected walls) <= C(eta+a F(Ui)+b F(Uj)).
        D = self.D
        U,V,R = self.dual(i)
        M,W,T0 = self.dual(j)
        C = self.time.u
        x,y = C*a/R.l,C*b/T0.l
        rhs = 1-C*eta
        co = [x*u.u+y*w.u for u,w in zip(U,M,strict=True)]
        for k in self.index:
            c = x*V[k].u+y*W[k].u-self.alpha[k].l
            rhs -= c*(self.s[k].u if c>=0 else self.s[k].l)
            co = [b-c*(v.l if c>=0 else v.u) for b,v in zip(co,self.V[k],strict=True)]
        return tuple(up(v) for v in co),low(rhs)

    def alternatives(self,i,j,steps):
        # An actual old bond always has correlation >=1/2, even
        # when inversion used a coarser enclosure.
        k = self.cosine(i,j)
        k = max(500000,(k*10**6)//1)
        assert k<10**6
        return tuple(self.line(i,j,*p) for p in sectors(k,steps))

    def cut(self,group,steps):
        # If a tie on this whole group is impossible, one of the
        # listed bonds has two distinct opposites at the moved vertex.
        return [self.alternatives(i,j,steps) for i,j in group]

    def possible(self,group,rows,steps,attempts):
        for block in self.cut(group,steps):
            for line in block:
                if self.D.estimate(rows+[line],attempts,self.D.E)<self.D.E:
                    return True
        return False

    def groups(self):
        """Each set of bonds needs at least one distinct opposite."""
        D = self.D
        graph = {i:[] for i in (*self.active,*(~j for j in self.index))}
        def connect(i,j,simple):
            graph[i].append((j,simple))
            graph[j].append((i,simple))
        for i,j,m in D.edges:
            if i in graph and j in graph:
                connect(i,j,m==3)
        for t,state in enumerate(self.cells):
            i = state.i
            for j,label in state.sig:
                if j in self.active:
                    connect(~t,j,label==3)
                    # At this replacement vertex the opposite for
                    # the new normal is n_i. If one minimal native
                    # obstruction remains after the other deletion,
                    # n_i cannot also close that old direction.
                    mask = (self.R|(1<<i))^(1<<j)
                    if any(b&mask==b for b in state.wall.cell.kind.bad):
                        yield ((~t,j),)
        def paths(prefix,simple):
            if len(prefix)==5 and prefix[0]<prefix[-1]:
                yield tuple(zip(prefix,prefix[1:]))
            if len(prefix)==7:
                if simple and prefix[0]<prefix[-1]:
                    yield ((prefix[2],prefix[3]),(prefix[3],prefix[4]))
                return
            for j,k in graph[prefix[-1]]:
                if j not in prefix:
                    yield from paths(prefix+[j],simple and k)
        for i in graph:
            yield from paths([i],True)

    def verify(self,rows,steps,attempts,limit=0):
        if not self.ok:
            return True
        a = self.D
        # Detect a compulsory tie of five or an interior triple.
        # All groups are necessary. Stopping early can only weaken
        # this test, as no information passes to the next group.
        groups = sorted(set(self.groups()),key=lambda t:(len(t),t))
        for h,g in enumerate(groups):
            if limit and h>=limit:
                break
            if not self.possible(g,rows,steps,attempts):
                return False
        return True


def vertex_single(D,a):
    return Vertex(D,(a,),D.chain[a.i])


def vertex_pair(D,u,v,checker):
    if u.Q or v.Q or checker.overlap(u,v):
        return
    g = checker.polygon.interval(u,v)
    if not g:
        return
    low0,high0 = u.gap(v)
    h,H = g
    L,R = max(Z,Q(low0,S**2)),Q(high0,S**2)
    z = I(u.wall.cell.z0,u.wall.cell.z1)*I(v.wall.cell.z0,v.wall.cell.z1)
    L = max(z.l*Q(h,S),L)
    if H is not None:
        R = min(R,z.u*Q(H,S))
    if R<L:
        return
    return Vertex(D,(u,v),D.chain[u.i]&D.chain[v.i],I(L,R))


class Moved(Refine):
    def __init__(self,D,steps=72,depth=40,labels=32,old_sets=1):
        super().__init__(D,steps,depth,labels,old_sets)
        self.examined = self.closed = 0

    def review(self,q,rows):
        if not q or not q.ok or q.time.l<self.D.min_time:
            return True
        self.examined += 1
        ok = q.verify(list(rows),self.D.fan,self.D.move_steps,self.D.move_groups)
        if not ok:
            self.closed += 1
        return ok

    @lru_cache(10000)
    def check_first(self,u):
        return self.review(vertex_single(self.D,u),u.wall.rows)

    @lru_cache(10000)
    def joint(self,u,v):
        rows = super().joint(u,v)
        if rows is None:
            return
        if not self.check_first(u) or not self.check_first(v):
            return
        D = self.D
        if not rows or u.Q or v.Q:
            return rows
        if getattr(D,'move_pairs',0) and max(u.i,v.i)>=D.move_pairs:
            return rows
        combined = list(rows)+list(u.wall.rows)+list(v.wall.rows)
        if D.estimate(combined,D.move_steps,D.E)>=D.E:
            return
        if self.review(vertex_pair(D,u,v,self),combined):
            return rows
