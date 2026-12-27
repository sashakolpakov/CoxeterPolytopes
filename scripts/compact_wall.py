"""Exact local geometry with the distance of each opposite wall left free.

All connected old spherical types of ranks 3..14, and all Coxeter labels.
No forest is selected. The comparison rows use one native vector per
component of the original farthest vertex. See compact_wall_prices.md.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from check_compact_projection import lo,hi,J_lower,T
from check_compact_component import diagrams,weight,outer
from check_compact_common_walls import gram_inverse,weights,diagonal
from compact_interval import I

S = 10**8
O,Z,H = Q(1),Q(),Q(1,2)


def up(x):
    return -((-x*S)//1)


def low(x):
    return x*S//1


def enclose(l,h):
    return I(Q(low(l),S),Q(up(h),S))


def encl(v):
    return enclose(v.l,v.u)


def nnroot(v):
    return I(lo(max(Z,v.l)),hi(max(Z,v.u)))


def bits(m):
    while m:
        k = (m&-m).bit_length()-1
        yield k
        m ^= 1<<k


@lru_cache(None)
def angle(m):
    if not m:
        return I(0)
    if m==3:
        return I(H)
    if m<0:
        assert m<=-7
        return I(weight(-m,lo),O)
    return I(weight(m,lo),weight(m,hi))


@lru_cache(None)
def angle2(m):
    if m in (3,4,6):
        return I(Q({3:1,4:2,6:3}[m],4))
    return angle(m)**2


@lru_cache(None)
def small_label(m):
    return min(7,abs(m))


@dataclass(frozen=True)
class Profile:
    i: int
    label: int
    retained: tuple
    cuts: tuple
    bad: tuple


@dataclass(frozen=True)
class Range:
    kind: Profile
    z0: Q
    z1: Q
    foreign: tuple = (Z,Z)

    def split(self):
        c = (self.z0+self.z1)/2
        return (Range(self.kind,self.z0,c,self.foreign),
                Range(self.kind,c,self.z1,self.foreign))


@dataclass(eq=False)
class Wall:
    cell: Range
    native: tuple
    beta: tuple
    charge: I
    outside: I
    height: I
    h: I
    axis: tuple
    low: tuple
    forced: tuple
    possible: tuple
    rows: tuple


class Local:
    def __init__(self,kind,n,energy=O,last=8):
        self.r = r = int(kind[1:])
        assert 3<=r<=n<=14 and 6<=last<=100
        self.kind,self.n,self.E,self.limit = kind,n,Q(energy),T(Q(energy))
        self.labels = tuple(range(3,last+1))+(-last-1,)
        self.old = tuple(range(r))
        self.all = (1<<r)-1
        self.edges = tuple(dict(diagrams(r))[kind[0]])
        self.simple = all(m==3 for _,_,m in self.edges)
        self.tree = [[] for _ in self.old]
        for i,j,m in self.edges:
            self.tree[i].append((j,m))
            self.tree[j].append((i,m))
        self.C = self.inverse(self.all)
        self.d = [self.C[i][i] for i in self.old]
        self.R = [nnroot(v) for v in self.d]
        self.axes = tuple(tuple(encl(z/self.R[i]) for z in self.C[i]) for i in self.old)
        self.K = tuple(tuple(I(1) if i==j else encl(self.axes[i][j]/self.R[j])
                     for j in self.old) for i in self.old)
        self.bonds = tuple((i,j) for i,j,m in self.edges)
        self.interactions = self.bonds
        self.angle = False
        self.chain = [self.all^(1<<i) for i in self.old]
        self.dmin = self.energy_gram()

    @lru_cache(None)
    def inverse(self,mask):
        idx = list(bits(mask))
        result = [[I(0) for j in self.old] for i in self.old]
        edges = [(idx.index(i),idx.index(j),m) for i,j,m in self.edges if i in idx and j in idx]
        C = gram_inverse(len(idx),edges,lo)
        D = C if self.simple else gram_inverse(len(idx),edges,hi)
        for a,i in enumerate(idx):
            for b,j in enumerate(idx):
                result[i][j] = enclose(C[a][b],D[a][b])
        return result

    def energy_gram(self):
        # Loewner upper enclosure for the Gram of the old normals.
        M = [[S*int(i==j) for j in self.old] for i in self.old]
        for i,j,m in self.edges:
            a,b = low(angle(m).l),up(angle(m).u)
            M[i][j] = M[j][i] = -a
            M[i][i] += b-a
            M[j][j] += b-a
        return M

    @lru_cache(None)
    def parts(self,mask):
        pieces = []
        while mask:
            i = next(bits(mask))
            pending = [i]
            mask ^= 1<<i
            group = [i]
            while pending:
                for j,m in self.tree[pending.pop()]:
                    if mask&(1<<j):
                        group.append(j)
                        pending.append(j)
                        mask ^= 1<<j
            pieces.append(tuple(sorted(group)))
        return tuple(pieces)

    @lru_cache(None)
    def diagonal(self,mask,i):
        edges = [(a,b,m) for a,b,m in self.edges if mask&(1<<a) and mask&(1<<b)]
        return I(diagonal(i,edges,lo),diagonal(i,edges,hi))

    @lru_cache(None)
    def status(self,mask,contact):
        # Sign of 1 minus the squared projection on the retained old span.
        # Only used for finite labels. A cycle makes the graph nonspherical.
        # -2 is affine, -1 indefinite, 1 spherical. For any cycle use
        # equality only for an isolated chordless cycle all of label three.
        A = dict(contact)
        q = I(0)
        for group in self.parts(mask):
            hits = [k for k in group if k in A]
            if len(hits)>1:
                if len(contact)!=2 or any(m!=3 for _,m in contact):
                    return -1
                if any(m!=3 for i,j,m in self.edges if i in group and j in group):
                    return -1
                if all(sum(j in group for j,m in self.tree[i])+int(i in A)==2 for i in group):
                    return -2
                return -1
            if hits:
                k = hits[0]
                q += angle2(A[k])*self.diagonal(mask,k)
        if q.u<1:
            return 1
        if q.l>1:
            return -1
        if q.l==q.u==1:
            return -2
        raise ArithmeticError('unresolved spherical class',self.kind,mask,contact,q)

    @lru_cache(None)
    def bad_sets(self,i,contact):
        # In a compact chamber every minimal nonspherical subset is Lanner.
        # Discover all minimal subsets by deleting each member of the first.
        todo = [self.all]
        seen = set()
        found = set()
        while todo:
            mask = todo.pop()
            if mask in seen or not mask&(1<<i):
                continue
            seen.add(mask)
            sign = self.status(mask,tuple(t for t in contact if mask&(1<<t[0])))
            if sign==1:
                continue
            if sign==-2:
                return ()
            a = mask
            for j in bits(mask^(1<<i)):
                b = a^(1<<j)
                sign = self.status(b,tuple(t for t in contact if b&(1<<t[0])))
                if sign==-2:
                    return ()
                if sign==-1:
                    a = b
            if a.bit_count()>4:
                return ()
            found.add(a)
            todo.extend(mask^(1<<j) for j in bits(a^(1<<i)))
        return tuple(sorted(found))

    def profiles(self,i):
        # Each old component surviving deletion of i gets at most one
        # contact of the retained spherical diagram.
        mask = self.chain[i]
        choices = [[None]+[(j,m) for j in group for m in self.labels
                           if self.diagonal(mask,j).l*angle2(m).l<1]
                   for group in self.parts(mask)]
        for selected in product(*choices):
            E = tuple(v for v in selected if v)
            small = tuple((k,small_label(m)) for k,m in E)
            if self.status(mask,small)!=1:
                continue
            for label in (0,*self.labels,-1):
                if label==-1:
                    bad = (1<<i,)
                else:
                    contact = small+(((i,small_label(label)),) if label else ())
                    if self.simple and all(m==3 for _,m in contact):
                        continue
                    bad = self.bad_sets(i,tuple(sorted(contact)))
                if not bad:
                    continue
                cuts = self.all
                for A in bad:
                    cuts &= A
                yield Profile(i,label,E,tuple(bits(cuts)),bad)

    @lru_cache(None)
    def retained(self,i,E):
        C = self.inverse(self.chain[i])
        R = sum((angle(m)*self.C[k][i] for k,m in E),I(0))/self.d[i]
        f = tuple(sum((angle(m)*C[k][j] for k,m in E),I(0)) for j in self.old)
        q = sum((angle2(m)*self.diagonal(self.chain[i],k) for k,m in E),I(0))
        return R,f,q

    @lru_cache(None)
    def external(self,extra):
        if self.r==self.n:
            return ((Z,Z),)
        small = tuple((a,b) for a,b,c in outer(self.n-self.r))
        if extra:
            return small
        return small+tuple((Q(k,32),Q(k+1,32)) for k in range(24,32))

    def ranges(self,i,split):
        for k in self.profiles(i):
            R,f,q = self.retained(i,k.retained)
            if k.label==-1:
                u = 1/(1+R.l)
                intervals = [(u*j/split,u*(j+1)/split) for j in range(split)]
            else:
                u = 1/(angle(k.label)+R)
                intervals = [(u.l,u.u)]
            for a,b in self.external(bool(k.retained)):
                if a+q.l>=1:
                    continue
                # Native cuts are determined by the unscaled old diagram.
                for z,w in intervals:
                    yield Range(k,z,w,(a,b))

    @staticmethod
    def row(Y,b):
        # x.n_j >= 0 allows every coefficient to be rounded up.
        return tuple(up(t.u if isinstance(t,I) else t) for t in Y),low(b)

    def make(self,cell,mode=1):
        k = cell.kind
        i,m,E = k.i,k.label,k.retained
        z = I(cell.z0,cell.z1)
        Qf = I(*cell.foreign)
        R,f,q = self.retained(i,E)
        zz = z**2
        sigma = I(max(Z,1-q.u-Qf.u),1-q.l-Qf.l)
        h = self.d[i]-sigma*zz
        if h.u<=0 or max(h.l,Qf.l*zz.l)>min(h.u,self.limit*self.d[i].u):
            return
        # h = s^2 in units of the scaled normal and is above z^2 Qf.
        h = I(max(Z,h.l,Qf.l*zz.l),min(h.u,self.limit*self.d[i].u))
        if h.u<=zz.l*Qf.l:
            return
        if Qf.l:
            # Apply (3b) after releasing only axis i and all external
            # directions. At a cut, X_i < sqrt((h-Qf*z^2)/D_i).
            fmin = h.l/self.d[i].u
            wmin = J_lower(fmin)**2
            if h.u-zz.l*Qf.l<=self.d[i].l*wmin:
                return
            if Qf.l*(1+self.E)**2>=(1-q.l)*self.E*(3+self.E):
                return
        s = nnroot(h)
        A = tuple(encl(self.C[i][j]+z*f[j]) for j in self.old)
        a = tuple(encl(A[j]/self.R[j]) for j in self.old)
        m2 = tuple(self.d[i] if j==i else a[j]**2 for j in self.old)
        beta = {j:z*angle(t) for j,t in E}
        if m:
            b = 1-z*R
            if m==-1:
                lower,upper = z.l,O
            else:
                t = z*angle(m)
                lower,upper = t.l,t.u
            beta[i] = I(max(lower,b.l),min(upper,b.u))
        beta = tuple(sorted(beta.items()))
        forced,possible = [],[]
        rows,mins = [],[]
        for j in self.old:
            M = m2[j]
            can = j in k.cuts and self.limit*M.u>=h.l
            must = j==i or (not Qf.u and j in k.cuts) or M.l>self.limit*h.u
            if must and not can:
                return
            if can:
                possible.append(j)
            if must:
                forced.append(j)
            t = min(h.l/M.u if can else O,M.l/h.u if not must else O)
            if t>self.limit:
                return
            b = J_lower(t)
            mins.append(b)
            rows.append(self.row(self.axes[j],b))
        # Strict interior condition (3b) for this scaled normal.
        top = hi(max(Z,h.u-zz.l*Qf.l))
        if sum(c.l*self.R[j].l*mins[j] for j,c in beta)>=top:
            return
        rows.append(self.row(tuple(-x for x in A),-top))
        res = Wall(cell,A,beta,zz*(1-Qf),Qf*zz,s,h,a,tuple(mins),
                   tuple(forced),tuple(possible),tuple(rows))
        if mode:
            res.rows += tuple(self.perpendicular(res))
            res.rows += tuple(self.meeting(res))
            res.rows += tuple(self.shadows(res))
        return res

    @lru_cache(None)
    def maximal(self,bad):
        # Complements of minimal hitting sets of the native bad subsets.
        covers = {0}
        for mask in bad:
            choices = {a|(1<<j) for a in covers for j in bits(mask)}
            covers = {a for a in choices if not any(a!=b and a&b==b for b in choices)}
        return tuple(sorted(self.all^d for d in covers if d.bit_count()>=2))

    def meeting(self,W):
        for mask in self.maximal(W.cell.kind.bad):
            C = self.inverse(mask)
            G = tuple(sum((c*C[i][j] for i,c in W.beta if mask&(1<<i)),I(0))
                      for j in self.old)
            t = sum((c*G[i] for i,c in W.beta if mask&(1<<i)),I(0))
            d = W.charge-t
            s = W.height.l
            if not s:
                continue
            rhs = s
            if d.u>0:
                rhs = s/(1+hi(d.u/(d.u+s*s)))
            if d.l<0:
                rhs = min(rhs,s-hi(-d.l))
            yield self.row(tuple(a-g for a,g in zip(W.native,G)),rhs)

    def perpendicular(self,W):
        # Every minimal native Lanner subdiagram and the new wall
        # give two timelike test points, including the dotted case.
        for mask in W.cell.kind.bad:
            C = self.inverse(mask)
            G = tuple(sum((c*C[i][j] for i,c in W.beta if mask&(1<<i)),I(0))
                      for j in self.old)
            t = sum((c*G[i] for i,c in W.beta if mask&(1<<i)),I(0))
            # Actual t>charge. Only upper bounds on the two losses are used.
            if t.u<=0:
                continue
            loss = max(Z,t.u-W.charge.l)
            X = tuple(a-g for a,g in zip(W.native,G))
            yield self.row(X,W.height.l-hi(loss))
            ratio = min(O,W.charge.l/t.u)
            X = tuple(a-ratio*g for a,g in zip(W.native,G))
            yield self.row(X,W.height.l-hi(W.charge.u*(1-ratio)))

    def shadows(self,W):
        # For forced cut i and non-cut j use the actual linear comparison
        # on the projected point (3a), keeping both direction coefficients.
        for i in W.forced:
            A = W.axis[i]
            if not A.l or not W.height.l:
                continue
            for j in self.old:
                if j in W.possible:
                    continue
                B,K = W.axis[j],self.K[i][j]
                if not B.u:
                    continue
                d = W.h-B**2
                if d.l<=0:
                    continue
                # alpha = B/A, t=s/A.  Multiply by A^2 to avoid division.
                v = A*B-K*W.h
                L = A-K*B
                loss = max(Z,L.u**2-(1-K.u**2)*d.l)
                rhs = W.height.l*L.l-hi(loss*d.u)
                if rhs>0:
                    yield self.row(tuple(d.u*u+v.u*w for u,w in
                                         zip(self.axes[i],self.axes[j])),rhs)

    @lru_cache(65536)
    def image(self,y):
        return tuple(sum(v*t for v,t in zip(row,y)) for row in self.dmin)

    def estimate(self,rows,steps=28,limit=O):
        # Nonnegative integer row multipliers, with a rational final bound.
        # Coefficient and Gram scales are S. Multiplier scale is S.
        rows = tuple(dict.fromkeys(rows))
        B = [self.image(y) for y,c in rows]
        N = [sum(a*b for a,b in zip(y,g)) for (y,c),g in zip(rows,B)]
        products = {}
        residual = [S**3*c for y,c in rows]
        U = [0]*len(rows)
        score = 0
        threshold = -((-limit*S**5)//1)
        for _ in range(steps):
            largest = 0
            for j,(r,d) in enumerate(zip(residual,N)):
                if not d:
                    if r>0:
                        return O
                    continue
                if r<=0 and not U[j]:
                    continue
                a = max(-U[j],(r+d//2)//d)
                gain = a*(2*r-a*d)
                if gain>largest:
                    largest,p,k = gain,j,a
            if largest<=0:
                break
            U[p] += k
            score += largest
            if score>=threshold:
                break
            if p not in products:
                products[p] = [sum(a*t for a,t in zip(y,B[p])) for y,c in rows]
            residual = [a-k*t for a,t in zip(residual,products[p])]
        return Q(score,S**5)

    @lru_cache(None)
    def pair_line(self,i,j):
        a = angular(self.K[i][j].l)
        return self.row([x+y for x,y in zip(self.axes[i],self.axes[j])],a)

    def all_rows(self,W):
        rows = list(W.rows)
        for i in W.forced:
            for j in self.old:
                if i!=j and j not in W.possible:
                    rows.append(self.pair_line(min(i,j),max(i,j)))
        return tuple(dict.fromkeys(rows))

    @lru_cache(None)
    def axis_targets(self):
        scopes = [(i,) for i in self.old]+list(self.interactions)
        return [(I,tuple(up(sum(self.axes[i][k].u for i in I)) for k in self.old))
                for I in scopes]


@lru_cache(None)
def angular(K,sub=256):
    assert 0<K<1
    first = 2-hi(2*(1-K))
    a = lo(K)
    best = first
    for j in range(sub):
        x,y = a+(1-a)*j/sub,a+(1-a)*(j+1)/sub
        # The bounding radius is increasing on [sqrt(K),1].
        loss = ((1-K)/(1+K) if x*x<=K else
                (1-x*x)*(x*x-K*K)/((1-K*K)*x*x))
        best = min(best,(1+K)*(1-hi(loss))/y)
    return best


def support(Y,rows,minimum=0):
    # y.x >= b and x.n_j >= 0 give Y.x >= b min_{y_j>0} Y_j/y_j.
    value = minimum
    for y,b in rows:
        if b<=0:
            continue
        test = min((b*v//u for u,v in zip(y,Y) if u>0),default=10*S)
        value = max(value,test)
    return value


def ceiling(choices):
    return min(t for t in choices)


def common(D,pools):
    rows = []
    for I0,Y in D.axis_targets():
        best = 0
        for i in I0:
            b = ceiling(support(Y,w.rows) for w in pools[i])
            best = max(best,b)
        rows.append((Y,best))
    return rows


def initial_pools(D,split):
    pools = [[] for i in D.old]
    for i in D.old:
        for cell in D.ranges(i,split):
            w = D.make(cell)
            if w is not None:
                w.rows = D.all_rows(w)
                pools[i].append(w)
    return pools


def caps(D,pools,rounds,steps):
    b = Z
    for r in range(rounds):
        if not all(pools):
            return O,[]
        common_rows = common(D,pools)
        u = D.estimate(common_rows,max(steps,60),D.E)
        print('step',r,'states',list(map(len,pools)),'common',round(float(u),7),
              'axes',[round(v/S,4) for y,v in common_rows],flush=True)
        if u>=D.E:
            return u,common_rows
        changed = 0
        best = []
        for i in D.old:
            scored = [(D.estimate(common_rows+list(W.rows),steps,D.E),W) for W in pools[i]]
            keep = [(v,w) for v,w in scored if v<D.E]
            changed += len(scored)-len(keep)
            if not keep:
                return D.E,common_rows
            keep.sort(key=lambda t:t[0])
            best.append(keep[0][0])
            pools[i] = [w for v,w in keep]
        print('min by axis',[round(float(t),6) for t in best],flush=True)
        b = max(b,max(best),u)
        if not changed:
            break
    return b,common_rows
