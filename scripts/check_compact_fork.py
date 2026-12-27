"""Two complementary energy estimates on a flag D component, with or without A1.

For k=4 (k=5 in width four) and A_k=sum_{a<=k} x_a use

  prefix = sum_{a<=k} (x_a-lambda)^2 + e_singleton,
  fork   = 2 lambda A_k - k lambda^2 + sum_{k<a<=r} x_a^2.

The sum is the actual energy. Every fork comparison uses a vector constant
on the first k entries. A proof needs BOTH estimates at matching parameters.
An unresolved closed box is reported as an error. No numerical solver.

Use --part both for a single rank and parameter pair. For multiple tests
repeat --case RANK[+1],PRICE[,SLOPE[,WIDTH[,PART]]]. An open prefix does
not skip a requested fork. Any open test makes the whole invocation fail.
At width four, first try the three-wall tests and release the fourth
opposite on every remaining box. Both stages allow the five-node prefix.
The optional --bridge test at width three uses compact_bridge.possible.
The optional --lookahead compares two more edges at each surviving
replacement vertex. Their opposites need no additional weight variables.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product

from check_compact_chain_singleton import Front, dot, down, up, half, one, zero
from check_compact_projection import lo, hi


S = 10**8
SS = S*S


def floor(x):
    return x.numerator//x.denominator


def ceiling(x):
    return -floor(-x)


def phi(loss):
    """Lower bound on x.W/|W| for a ray with 1-|y|^2 <= loss."""
    if loss >= 1:
        return zero
    assert loss >= 0
    u = min(one, hi(loss))
    return down(lo((1-u)/(1+u)))


def subseq(v,indices):
    return tuple(v[i] for i in indices)


def combine(weights, rows):
    return tuple(dot(weights, col) for col in zip(*rows, strict=True))


class Fork(Front):
    def __init__(self, rank, isolated, side, slope, price, width, depth,
                 release=10, bridge=False, lookahead=False):
        super().__init__(rank, isolated)
        self.r = rank
        self.m = rank-2
        self.early = side == 'prefix'
        self.I = (tuple(range(1,width+1)) if self.early
                  else tuple(range(rank-width+1,rank+1)))
        self.lam = slope
        self.budget = price if self.early else 1-price
        self.depth = depth
        self.k = width+1
        self.release = release
        self.lookahead = lookahead and not self.early
        assert 0 < self.budget < 1 and slope > 0
        assert (rank,isolated) in ((10,True),(11,True),(11,False),(12,False))
        assert width in (3,4)
        self.bridge = None
        if bridge:
            if width!=3:
                raise ValueError('--bridge requires width three')
            from compact_bridge import possible
            self.bridge = possible
        self.count = 0

    @lru_cache(maxsize=256)
    def gram(self,i,j):
        if i>j:
            return self.gram(j,i)
        if i==0:
            return Q(j==0)
        if j<=self.m:
            return Q(2*i)
        if i<=self.m:
            return Q(i)
        return Q(self.r if i==j else self.m,2)

    def neighbours(self,i):
        if i>self.m:
            return (self.m,)
        left = () if i==1 else (i-1,)
        return left+((i+1,) if i<self.m else (i+1,i+2))

    def patterns(self,i):
        # At most one contact on each connected piece after deletion.
        if i<self.m:
            blocks = [range(1,i),range(i+1,self.r+1)]
        elif i==self.m:
            blocks = [range(1,i),(self.r-1,),(self.r,)]
        else:
            blocks = [tuple(j for j in range(1,self.r+1) if j!=i)]
        if self.isolated:
            blocks.append((0,))
        for labels in product(*[(None,*block) for block in blocks]):
            yield tuple(j for j in labels if j is not None)

    @lru_cache(maxsize=512)
    def subinverse(self,I):
        return self.inverse(tuple(tuple(self.gram(i,j) for j in I) for i in I))

    @lru_cache(maxsize=8192)
    def projection(self,I,j):
        col = tuple(self.gram(i,j) for i in I)
        v = tuple(dot(row,col) for row in self.subinverse(I))
        assert min(v)>=0
        return v

    @lru_cache(maxsize=8192)
    def correction(self,I,j,k):
        return self.gram(j,k)-dot(self.projection(I,j),
                                  tuple(self.gram(i,k) for i in I))

    @lru_cache(maxsize=50000)
    def coeff(self,I,row):
        return combine(tuple(b for _,b in row),[self.projection(I,j) for j,_ in row])

    @lru_cache(maxsize=8192)
    def axis(self,i,extra):
        return super().axis(i,extra)

    @lru_cache(maxsize=16384)
    def singleton_cost(self,I,E,left,right):
        if not self.early or not self.isolated:
            return zero
        # Below .13 the singleton opposite is pure: a D contact costs
        # >=1/2, requiring h_f>=1.  With alpha=1/(4s_f^2) each
        # s_i^2 - 1_{if}/4 equals alpha or exceeds 4 alpha.
        spans = [(self.point(i,t,a)[1]-Q(0 in t,4),
                  self.point(i,t,b)[1]-Q(0 in t,4))
                 for i,t,a,b in zip(I,E,left,right,strict=True)]
        alpha = min(b for _,b in spans)
        for a,b in sorted(spans,reverse=True):
            if alpha<a:
                alpha = min(alpha,b/4)
        # A decrease can enter an earlier forbidden interval.
        while True:
            new = min([alpha]+[b/4 for a,b in spans if alpha<a])
            if new==alpha:
                break
            alpha = new
        assert alpha>0
        return min(Q('.13'),down(1/(hi(4*alpha+1)+hi(4*alpha))**2))

    @lru_cache(maxsize=512)
    def loss(self,i):
        if self.early:
            p = (hi(self.budget)+self.lam*hi(i))**2
        else:
            length = Q(i if i<=self.m else self.r)
            p = (self.budget+self.lam**2*length)**2/(4*self.lam**2*length)
        assert p<1, 'Choose a slope and price giving nontrivial individual caps'
        return ((1-p)/(1+p))**2

    def spatial(self,I,c):
        # Return the coordinates of sum c_j omega_j / sqrt(2).
        r = self.r
        z = [zero]*(r+1)
        for i,b in zip(I,c,strict=True):
            z[i] = b
        tail = (z[r-1]+z[r])/2
        v = [tail]*r
        v[-1] = (z[r]-z[r-1])/2
        for i in range(self.m,0,-1):
            v[i-1] = v[i]+z[i]
        return tuple(v)

    def comparison(self,I,a,b,f):
        """A simultaneous row, rounded outwards. a <= spatial coefficients <= b.

        Prefix rows describe lower bounds on the residual vector's unit
        projections. Fork rows describe balls containing the same tail vector.
        Scores and coordinate endpoints are integer lower/upper enclosures.
        """
        assert all(0<=x<=y for x,y in zip(a,b,strict=True))
        u,v = self.spatial(I,a),self.spatial(I,b)
        if self.early:
            assert max(I)<=self.k
            n = max(I)
            u,v = u[:n],v[:n]
            # The prefix entries and all consecutive differences are
            # nonnegative combinations of the coefficients.
            U,V = lo(dot(u,u)),hi(dot(v,v))
            if U==0:
                return None
            m = n-sum((x-y)**2 for x,y in combinations(u,2))/V**2
            value = floor(S*(f-self.lam*hi(m)))
            if value<=0:
                return None
            low = tuple(floor(S*x/V) for x in u)+(0,)*(self.k-n)
            high = tuple(min(S,ceiling(S*x/U)) for x in v)+(0,)*(self.k-n)
            return value,low,high
        assert min(I)>=self.k
        if u[0]==0:
            return None
        # The last coordinate is the only signed one.
        p = self.r-1
        t = self.r
        left = (a[I.index(t)] if t in I else zero)-(b[I.index(p)] if p in I else zero)
        right = (b[I.index(t)] if t in I else zero)-(a[I.index(p)] if p in I else zero)
        low = [floor(S*self.lam*x/v[0]) for x in u[self.k:-1]]
        high = [min(ceiling(S*self.lam),ceiling(S*self.lam*x/u[0]))
                for x in v[self.k:-1]]
        low.append(floor(S*self.lam*left/(2*(u[0] if left<0 else v[0]))))
        high.append(ceiling(S*self.lam*right/(2*(u[0] if right>0 else v[0]))))
        # A spin leaf by itself has a constant prefix of length r-1.
        common = min(min(I),self.r-1)
        length = common+sum(x*x for x in u[common:-1])/v[0]**2
        length += max(zero,left,-right)**2/(4*v[0]**2)
        assert common<=length<=self.r
        value = min(floor(SS*(2*self.lam*f*lo(z)-self.lam**2*z))
                    for z in (length,Q(self.r)))
        return value,tuple(low),tuple(high)

    def compatible(self,rows,limit,base=0):
        if self.early:
            if any(a*a>limit for a,_,_ in rows[base:]):
                return False
        elif any(a>limit for a,_,_ in rows[base:]):
            return False
        for j in range(max(base,1),len(rows)):
            a,u,v = rows[j]
            for b,w,z in rows[:j]:
                if self.early and a*b<limit//3:
                    # Nonnegative unit directions. Dropping a weak pair
                    # comparison merely weakens the local test.
                    continue
                # Lower bound on squared distance between possible directions
                # (early) or between possible ball centers (late).
                d = sum(max(0,i-l,k-h)**2 for i,h,k,l in zip(u,v,w,z,strict=True))
                if not d:
                    continue
                if self.early:
                    gap = 2*SS*(a*b-limit)+limit*d
                    if gap>0 and gap*gap>4*SS*SS*(limit-a*a)*(limit-b*b):
                        return False
                else:
                    gap = d-2*limit+a+b
                    if gap>0 and gap*gap>4*(limit-a)*(limit-b):
                        return False
        return True

    def expand(self,I,E,more=()):
        # Do not clear a useful nonlocal contact when it can be kept on
        # this side of the split. In particular keep 3 -> 1 in the prefix
        # and either fork leaf contacting the other.
        extra = (j for e in E for j in e
                 if (0<j<=self.k if self.early else j>=self.k))
        return tuple(sorted(set((*I,*more,*extra))))

    @lru_cache(maxsize=32768)
    def single(self,i,extra,a,b):
        off,price = self.axis(i,extra)
        f = phi((1-price)/(self.gram(i,i)*(a+off)**2))
        rows = [self.comparison((i,),(one,),(one,),f)]
        neighbours = self.neighbours(i)
        I = self.expand((i,),(extra,),neighbours)
        if self.early and max(I)>self.k:
            return tuple(x for x in rows if x is not None)
        # Keep the whole star, so n_i is unchanged. Its products with
        # the projected opposite and the original opposite both equal -beta.
        h = one-sum(self.correction(I,k,l) for k in extra for l in extra)/Q(4)
        assert h>0
        left = self.point(i,extra,a)
        right = self.point(i,extra,b)
        u,v = self.coeff(I,left[0]),self.coeff(I,right[0])
        for l,r,left_at_i,right_at_i,loss in (
                (h/b,h/a,h/a,h/b,h*(1-h/b**2)),(a,b,a,b,b*b-h)):
            low = tuple(x-left_at_i if j==i else x+l/2
                        for j,x in zip(I,u,strict=True))
            high = tuple(x-right_at_i if j==i else x+r/2
                         for j,x in zip(I,v,strict=True))
            rows.append(self.comparison(I,low,high,phi(loss/left[1])))
        return tuple(x for x in rows if x is not None)

    def profiles(self,i):
        opts = {}
        limit = ceiling(SS*self.budget)
        for E in self.patterns(i):
            delta,cost = self.axis(i,E)
            if cost>=1:
                continue
            mx = up(hi((1-cost)/(self.gram(i,i)*self.loss(i)))-delta)
            if mx<=1:
                continue
            # Inexpensive one-variable presolve. Take the hull of every
            # interval left open by the axis and perpendicular comparisons.
            keep = []
            for j in range(16):
                a = 1+(mx-1)*j/16
                b = 1+(mx-1)*(j+1)/16
                if self.compatible(self.single(i,E,a,b),limit):
                    keep.append((a,b))
            if keep:
                opts[E] = keep[0][0],keep[-1][1]
        return opts

    @lru_cache(maxsize=16384)
    def extended_form(self,J,E,G):
        n = len(E)
        a = [[Q(i==j)-sum(self.correction(J,k,l) for k in E[i] for l in E[j])/Q(4)
              for j in range(n)] for i in range(n)]
        for (i,j),g in zip(combinations(range(n),2),G,strict=True):
            a[i][j] -= g
            a[j][i] -= g
        return tuple(tuple(row) for row in a)

    @lru_cache(maxsize=32768)
    def vertex(self,I,E,left,right,G,J=None):
        J = I if J is None else J
        A = self.inverse(self.extended_form(J,E,G))
        if A is None:
            return False
        def endpoint(v,index):
            points = [self.point(i,u,b) for i,u,b in zip(I,E,v,strict=True)]
            heights = tuple(p[index] for p in points)
            L = tuple(dot(row,heights) for row in A)
            w = combine(L,[self.coeff(J,p[0]) for p in points])
            return dot(heights,L),w
        D,a = endpoint(left,2)
        _,b = endpoint(right,3)
        return self.comparison(J,a,b,phi(1/(1+D)))

    @lru_cache(maxsize=8192)
    def retained_pair(self,I,E,G,j):
        """At the replacement vertex use two more old stem directions.

        The retained inverse on the stem is A_(m-1). Correct its duals
        for the actual contacts of the new walls, including distant ones.
        """
        A = self.inverse(self.extended_form(I,E,G))
        assert A is not None and self.m in I and min(I)==self.m
        def c(i,l):
            return Q(2*min(i,l)*(self.m-max(i,l)),self.m)
        def data(i):
            d = tuple(sum(c(i,l) for l in labels if 0<l<self.m)/Q(2)
                      for labels in E)
            correction = tuple(dot(row,d) for row in A)
            return d,correction,c(i,i)+dot(d,correction)
        u,v = data(j),data(j+1)
        cross = c(j,j+1)+dot(u[0],v[1])
        k2 = cross**2/(u[2]*v[2])
        assert Q(1,4)<=k2<1
        k,K = lo(k2),min(one,hi(k2))
        # gamma = 2 sqrt(K)/(1+K), increasing on [0,1].
        gamma = (down(2*lo(k)/(1+k)),up(2*hi(K)/(1+K)))
        loss = hi((1-k)/(1+k))
        norm_shift = ((1-K)/(1+K))**2
        return A,(u[1:],v[1:]),gamma,loss,norm_shift

    @lru_cache(maxsize=32768)
    def further_edges(self,I,E,left,right,G):
        # q=q0 p - V is the finite vertex using exactly these replacements.
        # Its value under the original height functional is q0-x.V.
        # At one of the retained directions W=T p + Z we must have
        # x.(V+gamma Z) >= q0-gamma T-loss.  The spatial normal has
        # norm squared (q0-gamma T)^2 - (1-gamma^2).
        j = self.m-2
        assert j>=self.k
        A,directions,gamma,loss,shift = self.retained_pair(I,E,G,j)
        def endpoint(beta,idx):
            points = [self.point(i,e,b) for i,e,b in zip(I,E,beta,strict=True)]
            heights = tuple(p[idx] for p in points)
            L = tuple(dot(row,heights) for row in A)
            cols = tuple(self.spatial(I,self.coeff(I,p[0]))[0] for p in points)
            return heights,cols,1+dot(L,heights),dot(L,cols)
        s0,w0,h0,c0 = endpoint(left,2)
        s1,w1,h1,c1 = endpoint(right,3)
        q,Qmax = lo(h0),hi(h1)
        for l,(t,d2) in enumerate(directions,j):
            p = Q(self.m-l,self.m)
            r,R = gamma[0]/hi(d2),gamma[1]/lo(d2)
            # The raw spatial entries w0,w1 use units of sqrt(2).
            h = q-R*dot(t,s1)
            H = Qmax-r*dot(t,s0)
            a = p-dot(t,w1)
            b = p-dot(t,w0)
            c = c0/Qmax+min(r*a,R*a)
            C = c1/q+max(r*b,R*b)
            if c<=0 or h<=loss:
                return True
            assert 0<c<=C and h<=H
            # The lower price is concave separately in the time and in
            # lambda divided by the common first coordinate. Check corners.
            if min(2*y*(z-loss)-y*y*(z*z-shift)
                   for z in (h,H)
                   for y in (self.lam/(hi(2)*C),self.lam/(lo(2)*c)))<=self.budget:
                return True
        return False

    @lru_cache(maxsize=32768)
    def wall_feet(self,I,E,left,right,G):
        # For a meeting set of new walls, project each replaced old wall
        # off the whole set. Retain its entire star so that its normal
        # is unaffected by clearing the other old walls.
        rows = []
        J = self.expand(I,E)
        if J!=I:
            vertex = self.vertex(I,E,left,right,G,J)
            if vertex is False:
                return False
            if vertex is not None:
                rows.append(vertex)
        for i in I:
            neighbours = self.neighbours(i)
            if self.early and max(neighbours)>self.k:
                continue
            J = self.expand(I,E,neighbours)
            A = self.inverse(self.extended_form(J,E,G))
            if A is None:
                return False

            def endpoint(beta,idx):
                d = tuple(b if i==j else half*int(i in e)
                          for j,e,b in zip(I,E,beta,strict=True))
                L = tuple(dot(row,d) for row in A)
                points = [self.point(j,e,b) for j,e,b in zip(I,E,beta,strict=True)]
                w = combine(L,[self.coeff(J,p[0]) for p in points])
                w = tuple(x-int(j==i)+half*int(j in neighbours)
                          for j,x in zip(J,w,strict=True))
                return dot(d,L)-1,dot(L,tuple(p[idx] for p in points)),w
            _,s,u = endpoint(left,2)
            loss,_,v = endpoint(right,3)
            row = self.comparison(J,u,v,phi(loss/s**2))
            if row is not None:
                rows.append(row)
        return tuple(rows)

    @lru_cache(maxsize=32768)
    def off_pair(self,I,E,left,right,G):
        # Project a new wall off the other two when those two meet and
        # at least one edge to the source is dotted. Use the projected
        # Gram and the actual interval of the dotted product.
        rows = []
        J = self.expand(I,E)
        B = self.extended_form(J,E,(zero,)*3)
        edges = dict(zip(combinations(range(3),2),G,strict=True))
        aa,bb = ([self.point(i,u,b) for i,u,b in zip(I,E,x,strict=True)]
                 for x in (left,right))
        for i,j in combinations(range(3),2):
            k = 3-i-j
            g = edges[i,j]
            if g==2:
                continue
            A = self.inverse(self.extended_form(J,(E[i],E[j]),(g,)))
            if A is None:
                return False

            def endpoint(points,idx):
                d = []
                for l in (i,j):
                    h = edges[min(k,l),max(k,l)]
                    if h==2:
                        h = max(one,points[k][idx]*points[l][idx]
                                -self.cross(points[k][0],points[l][0]))
                    d.append(h-B[k][l])
                L = tuple(dot(row,d) for row in A)
                u = combine((one,*L),tuple(self.coeff(J,points[x][0]) for x in (k,i,j)))
                t = points[k][idx]+L[0]*points[i][idx]+L[1]*points[j][idx]
                return dot(d,L)-B[k][k],t,u
            _,s,u = endpoint(aa,2)
            loss,_,v = endpoint(bb,3)
            row = self.comparison(J,u,v,phi(loss/s**2))
            if row is not None:
                rows.append(row)
        return tuple(rows)

    @lru_cache(maxsize=32768)
    def contacts(self,I,E,left,right):
        aa,bb = ([self.point(i,u,b) for i,u,b in zip(I,E,x,strict=True)]
                 for x in (left,right))
        low = aa[0][2]*aa[1][2]-self.cross(aa[0][0],aa[1][0])
        high = bb[0][3]*bb[1][3]-self.cross(bb[0][0],bb[1][0])
        choices = []
        for g in (zero,half):
            if low<=g<=high:
                row = self.vertex(I,E,left,right,(g,))
                if row is not False:
                    choices.append((g,() if row is None else (row,)))
        if high>1:
            B = self.form(I,E,(zero,))
            lower = max(one,low)-B[0][1]
            upper = high-B[0][1]
            if self.bridge and not self.bridge(self,I,E,aa,bb,B,lower,upper):
                return tuple(choices)
            rows = []
            for j,k in [(0,1),(1,0)]:
                a,b = B[j][j],B[k][k]
                # Project k off j after clearing all old walls outside I.
                loss = a*(upper*upper-a*b)/(upper*aa[j][2]+a*aa[k][2])**2
                def spatial(points,g):
                    return combine((g,a),(self.coeff(I,points[j][0]),
                                          self.coeff(I,points[k][0])))
                row = self.comparison(I,spatial(aa,lower),spatial(bb,upper),phi(loss))
                if row is not None:
                    rows.append(row)
            choices.append((2,tuple(rows)))
        return tuple(choices)

    @lru_cache(maxsize=32768)
    def threshold(self,i,t,j,e,b,target):
        # At fixed beta_j=b the sign of
        # s_i^2 s_j^2 - (v_i.v_j + target)^2
        # crosses from negative to nonnegative at most once on [1,infty).
        # When the leading coefficient is nonpositive even the limiting
        # normalized contact cannot reach the target (strict monotonicity).
        row,s2,_,_ = self.point(j,e,b)
        stem = ((i,one),)
        tail = tuple((u,half) for u in t)
        d = self.cross(stem,row)
        h = self.cross(tail,row)+target
        A = self.gram(i,i)*s2-d*d
        if A<=0:
            return None
        B = self.cross(stem,tail)*s2-d*h
        C = (self.cross(tail,tail)-1)*s2-h*h
        if A+2*B+C>=0:
            return one,one
        p = -B/A
        q = p*p-C/A
        assert q>0
        return max(one,down(p+lo(q))),up(p+hi(q))

    def contract(self,I,E,left,right,pairs,opts):
        # Outward bounds for every member of the union of allowed labels.
        lower,upper = list(left),list(right)
        for indices,options in zip(pairs,opts,strict=True):
            least = min(one,min(g for g,_ in options))
            greatest = max(g for g,_ in options)
            for a,b in (indices,indices[::-1]):
                args = (I[a],E[a],I[b],E[b])
                t = self.threshold(*args,upper[b],least)
                if t is None:
                    return False
                lower[a] = max(lower[a],t[0])
                if greatest!=2:
                    t = self.threshold(*args,lower[b],greatest)
                    if t is not None:
                        upper[a] = min(upper[a],t[1])
                if lower[a]>=upper[a]:
                    # An equality of box endpoints is not itself a rejection.
                    if lower[a]>upper[a]:
                        return False
        return tuple(lower),tuple(upper)

    def conditional_cost(self,I,E,right,G):
        # In the short alternative, the contact with c_f is 1/2 if
        # the original opposite misses f, and zero otherwise. Check
        # sphericity at the putative simultaneous replacement of i,j,f.
        cost = zero
        for (i,j),g in G.items():
            if g==2:
                continue
            nodes = (I[i],I[j])
            labels = (E[i],E[j])
            a,b = (Q(0 not in e,2) for e in labels)
            B = self.extended_form((0,*nodes),labels,(g,))
            if (B[0][0]-a*a)*(B[1][1]-b*b)>(B[0][1]-a*b)**2:
                continue
            # At least one of this pair must have squared adjusted
            # height >4 alpha. This includes the affine triangle cut.
            h = max(self.point(I[k],E[k],right[k])[1]-Q(0 in E[k],4)
                    for k in (i,j))
            cost = max(cost,min(Q('.13'),down(1/(hi(h+1)+hi(h))**2)))
        return cost

    def accept(self,I,E,left,right,depth):
        limit = ceiling(SS*(self.budget-self.singleton_cost(I,E,left,right)))
        if limit<0:
            return False
        rows = sum((self.single(*p) for p in zip(I,E,left,right,strict=True)),())
        if not self.compatible(rows,limit):
            return False
        beyond = self.lookahead and depth>=6 and self.m in I
        if beyond:
            a = I.index(self.m)
            if not self.further_edges((self.m,),(E[a],),(left[a],),(right[a],),()):
                return False
        pairs = tuple(combinations(range(len(I)),2))
        opts = []
        for pair in pairs:
            args = [subseq(z,pair) for z in (I,E,left,right)]
            choices = self.contacts(*args)
            valid = []
            for g,extra in choices:
                if not self.compatible(rows+extra,limit,len(rows)):
                    continue
                if g!=2 and depth>=4:
                    feet = self.wall_feet(*args,(g,))
                    if feet is False or not self.compatible(rows+extra+feet,limit,
                                                            len(rows)+len(extra)):
                        continue
                    if (beyond and args[0][0]==self.m and
                            not self.further_edges(*args,(g,))):
                        continue
                    extra += feet
                valid.append((g,extra))
            if not valid:
                return False
            opts.append(valid)
        if self.k==5:
            narrowed = self.contract(I,E,left,right,pairs,opts)
            if not narrowed:
                return False
        for choice in product(*opts):
            R = rows+sum((v for _,v in choice),())
            if not self.compatible(R,limit,len(rows)):
                continue
            G = dict(zip(pairs,(g for g,_ in choice),strict=True))
            if self.k==5 and self.early and self.isolated:
                tighter = ceiling(SS*(self.budget-self.conditional_cost(I,E,right,G)))
                if tighter<limit and (tighter<0 or not self.compatible(R,tighter)):
                    continue
            for size in range(3,len(I)+1):
                for J in combinations(range(len(I)),size):
                    g = tuple(G[pair] for pair in combinations(J,2))
                    args = [subseq(z,J) for z in (I,E,left,right)]
                    if 2 in g:
                        if size!=3 or depth<5:
                            continue
                        extra = self.off_pair(*args,g)
                        if extra is False:
                            break
                    else:
                        v = self.vertex(*args,g)
                        if v is False:
                            break
                        if beyond and args[0][0]==self.m and not self.further_edges(*args,g):
                            break
                        extra = () if v is None else (v,)
                        if depth>=5:
                            feet = self.wall_feet(*args,g)
                            if feet is False:
                                break
                            extra += feet
                    if not self.compatible(R+extra,limit,len(R)):
                        break
                    R += extra
                else:
                    continue
                break
            else:
                return narrowed if self.k==5 else (left,right)
        return False

    def prove(self,I,E,left,right,depth=0):
        self.count += 1
        narrowed = self.accept(I,E,left,right,depth)
        if not narrowed:
            return 1
        left,right = narrowed
        if len(I)==3 and self.k==5 and depth>=self.release:
            leaves = 0
            for t,(a,b) in self.fourth.items():
                def add(z,q):
                    return z+(q,) if self.early else (q,)+z
                leaves += self.prove(self.I,add(E,t),add(left,a),add(right,b),depth)
            return max(1,leaves)
        if depth>=self.depth:
            raise ArithmeticError('open',self.r,self.early,I,E,
                                  tuple(map(float,left)),tuple(map(float,right)))
        k = max(range(len(I)),key=lambda j:right[j]-left[j])
        mid = ((left[k]+right[k])/2,)
        return (self.prove(I,E,left,right[:k]+mid+right[k+1:],depth+1)
                +self.prove(I,E,left[:k]+mid+left[k+1:],right,depth+1))

    def check(self):
        P = tuple(self.profiles(i) for i in self.I)
        if self.bridge:
            print('Intermediate polygon sides checked on dotted pairs',flush=True)
        if self.lookahead:
            print('Retained stem comparisons at replacement vertices',flush=True)
        print('rank',self.r,'isolated',self.isolated,'prefix' if self.early else 'fork',
              'slope',self.lam,'budget',self.budget,'nodes',self.I,
              'profiles',tuple(map(len,P)),flush=True)
        I = self.I
        if self.k==5:
            self.fourth = P[-1] if self.early else P[0]
            I = self.I[:3] if self.early else self.I[-3:]
            P = P[:3] if self.early else P[-3:]
        leaves = 0
        families = 0
        for E in product(*P):
            a,b = zip(*(p[v] for p,v in zip(P,E,strict=True)),strict=True)
            leaves += self.prove(I,E,a,b)
            families += 1
            if families%50==0:
                print(families,'families',self.count,'boxes',flush=True)
        print('excluded families',families,'leaves',leaves,'boxes',self.count,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checks must be enabled')
    parser = ArgumentParser()
    parser.add_argument('--rank',type=int,choices=[10,11,12],default=11)
    parser.add_argument('--isolated',action='store_true')
    parser.add_argument('--part',choices=['prefix','fork','both'],default='both')
    parser.add_argument('--width',type=int,choices=[3,4],default=3)
    parser.add_argument('--price',type=Q,default=Q('.27'))
    parser.add_argument('--slope',type=Q,default=Q('.20'))
    parser.add_argument('--depth',type=int,default=42)
    parser.add_argument('--release',type=int,default=10,
                        help='depth to release the fourth node at width 4')
    parser.add_argument('--bridge',action='store_true',
                        help='check both ends of the intervening polygon at width 3')
    parser.add_argument('--lookahead',action='store_true',
                        help='compare further edges from finite replacement vertices')
    parser.add_argument('--case',action='append',default=[],
                        help='RANK[+1],PRICE[,SLOPE[,WIDTH[,PART]]] (repeatable)')
    args = parser.parse_args()
    cases = []
    if args.case:
        for line in args.case:
            fields = line.split(',')
            if not 2<=len(fields)<=5:
                parser.error('Expected RANK[+1],PRICE[,SLOPE[,WIDTH[,PART]]]')
            r,p,*options = fields
            defaults = [args.slope,args.width,args.part]
            slope,width,part = options+defaults[len(options):]
            if part not in ('prefix','fork','both'):
                parser.error('Expected prefix, fork, or both')
            cases.append((int(r.removesuffix('+1')),r.endswith('+1'),Q(slope),
                          Q(p),int(width),part))
    else:
        cases.append((args.rank,args.isolated,args.slope,args.price,args.width,args.part))
    unresolved = 0
    for rank,isolated,slope,price,width,part in cases:
        for side in (['prefix','fork'] if part=='both' else [part]):
            try:
                Fork(rank,isolated,side,slope,price,width,args.depth,
                     args.release,args.bridge,args.lookahead).check()
            except ArithmeticError as err:
                if not err.args or err.args[0]!='open':
                    raise
                print(err,flush=True)
                unresolved += 1
    if unresolved:
        raise ArithmeticError('Unresolved threshold tests',unresolved)
