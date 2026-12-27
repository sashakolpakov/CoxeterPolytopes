"""Prove the flag chain exclusions by exact inequalities on three directions.

See research/global_formulation/compact_projection.md. No numerical solver.
All boxes are closed. A surviving box triggers an error, not a certificate.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from check_compact_projection import lo, hi

half = Q(1,2)
one = Q(1)
zero = Q(0)


def H(z):
    return 4*z/(1-z)**2


def up(z, scale=10**8):
    return Q(-(-z*scale//1), scale)


def down(z, scale=10**8):
    return Q(z*scale//1, scale)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


class Front:
    def __init__(self,N,isolated=True):
        self.N = N
        self.isolated = isolated

    # Node 0 denotes the optional isolated node.
    @lru_cache(maxsize=2048)
    def gram(self,i,j):
        if not i or not j:
            return Q(i == j)
        return Q(2*min(i,j)*(self.N-max(i,j)), self.N)

    def patterns(self,i):
        for left,right,f in product(range(1,i+1),range(i,self.N),range(self.isolated+1)):
            yield (0,)*f+tuple(k for k in (left,right) if k!=i)

    def axis(self,i,extra):
        D = self.gram(i,i)
        off = sum(self.gram(i,j) for j in extra)/(2*D)
        price = sum(self.gram(j,j)-self.gram(i,j)**2/D for j in extra)/Q(4)
        return off,price

    @lru_cache(maxsize=50000)
    def cap(self,m,e):
        # upper bound for the squared projection on a centered prefix
        return (1-e)*self.N/(2*(self.N-Q(m)))

    def gap(self,m,e):
        p = self.cap(m,e)
        return ((1-p)/(1+p))**2

    @lru_cache(maxsize=20000)
    def point(self,i,extra,b):
        v = ((i,b),)+tuple((k,half) for k in extra)
        s2 = self.cross(v,v)-1
        return v,s2,lo(s2),hi(s2)

    def cross(self,u,v):
        return sum(a*b*self.gram(i,j) for i,a in u for j,b in v)

    def profiles(self,i,e=zero):
        D = self.gram(i,i)
        opts = {}
        for extra in self.patterns(i):
            off,price = self.axis(i,extra)
            if (1-price)/(1+off)**2 <= D*self.gap(i,e):
                continue
            a = one
            b = up(hi((1-price)/(D*self.gap(i,e)))-off)
            if a<=b:
                opts[extra] = a,b
        return opts

    def singleton_cost(self,I,E,left,right):
        if not self.isolated:
            return zero
        assert H(Q('.13')) < Q(self.N-1,self.N+1)
        def values(x):
            return tuple(self.point(i,t,u)[1]-Q(0 in t,4)
                         for i,t,u in zip(I,E,x,strict=True))
        # For e under .13, the product s_f * sqrt(value) either
        # equals 1/2 or exceeds 1. Disjoint intervals preclude two halves.
        lo2,hi2 = values(left),values(right)
        assert all(a>0 and a<=b for a,b in zip(lo2,hi2,strict=True))
        r = 4*min(hi2)
        for i,j in combinations(range(len(I)),2):
            if max(lo2[i],lo2[j])>min(hi2[i],hi2[j]):
                r = min(r,max(hi2[i],hi2[j]))
        return min(Q('.13'),down(1/(hi(r+1)+hi(r))**2))

    def narrow(self,I,E,left,right):
        e = self.singleton_cost(I,E,left,right)
        for i,extra,a in zip(I,E,left,strict=True):
            off,price = self.axis(i,extra)
            if (1-price) < self.gram(i,i)*self.gap(i,e)*(a+off)**2:
                return None
            # First clear all old nodes beyond i+1 and the singleton.
            k = i+1
            h = one-sum(self.correction(tuple(range(1,k+1)),l,l) for l in extra)/Q(4)
            assert h>0
            b = right[I.index(i)]
            if h*(1-h/b**2) < self.point(i,extra,a)[1]*self.gap(k,e):
                return None
        return e

    @lru_cache(maxsize=8000)
    def correction(self,I,j,k):
        if not min(j,k):
            return Q(j==k)
        if j>k:
            j,k=k,j
        lo0 = max(a for a in (0,*I) if a<=j)
        hi0 = min(a for a in (*I,self.N) if a>=k)
        if any(j<=a<=k for a in I):
            return zero
        return Q(2*(j-lo0)*(hi0-k),hi0-lo0)

    @lru_cache(maxsize=8000)
    def coeff(self,I,row):
        d = [zero for _ in I]
        for k,b in row:
            if not k:
                continue
            if k in I:
                d[I.index(k)] += b
                continue
            l = max(a for a in (0,*I) if a<k)
            r = min(a for a in (*I,self.N) if a>k)
            if l:
                d[I.index(l)] += b*Q(r-k,r-l)
            if r<self.N:
                d[I.index(r)] += b*Q(k-l,r-l)
        return tuple(d)

    @lru_cache(maxsize=8000)
    def form(self,I,E,G):
        # Return the projected Gram.
        m = len(I)
        B = [[Q(i==j)-sum(self.correction(I,k,l) for k in E[i] for l in E[j])/Q(4)
              for j in range(m)] for i in range(m)]
        for (i,j),g in zip(combinations(range(m),2),G,strict=True):
            B[i][j] -= g
            B[j][i] -= g
        return tuple(tuple(row) for row in B)

    @lru_cache(maxsize=8000)
    def inverse(self,B):
        m = len(B)
        a = [list(row)+[Q(i==j) for j in range(m)] for i,row in enumerate(B)]
        for j in range(m):
            if a[j][j]<=0:
                return None
            a[j] = [x/a[j][j] for x in a[j]]
            for i in range(m):
                if i!=j:
                    a[i] = [x-a[i][j]*y for x,y in zip(a[i],a[j],strict=True)]
        return tuple(tuple(row[m:]) for row in a)

    def vertex(self,I,E,left,right,G,e):
        A = self.inverse(self.form(I,E,G))
        if A is None:
            return False
        def data(betas,which):
            points = [self.point(i,u,b) for i,u,b in zip(I,E,betas,strict=True)]
            h = tuple(p[which] for p in points)
            L = tuple(dot(row,h) for row in A)
            B = [self.coeff(I,p[0]) for p in points]
            coeff = [dot(row,L) for row in zip(*B,strict=True)]
            w = [sum(x for i,x in zip(I,coeff,strict=True) if i>=j)
                 for j in range(1,I[-1]+1)]
            return dot(h,L),w

        D,w = data(left,2)
        if D>H(self.cap(I[-1],e)):
            return False
        _,W = data(right,3)
        m = up(I[-1]-sum((x-y)**2 for x,y in combinations(w,2))/dot(W,W))
        assert 1 <= m <= I[-1]
        return D<=H(self.cap(m,e))

    def dotted(self,I,E,left,Gmax,e):
        # Both endpoints have decreasing loss as either height grows.
        i,j = I
        P = self.cap(j,e)
        B = self.form(I,E,(Gmax,))
        s,t = [self.point(k,extra,b)[2] for k,extra,b in zip(I,E,left,strict=True)]
        a,b,G = B[0][0],B[1][1],-B[0][1]
        assert min(a,b)>0 and G>1
        for u,v,h in [(s,t,a),(t,s,b)]:
            if h*(G**2-a*b)*(1+P)**2 < (1-P)**2*(G*u+h*v)**2:
                return False
        return True

    def contacts(self,I,E,left,right,e):
        # The actual gap divided by gamma_i gamma_j increases separately.
        def gap(betas,which):
            a,b = [self.point(i,u,t) for i,u,t in zip(I,E,betas,strict=True)]
            return a[which]*b[which]-self.cross(a[0],b[0])
        l = gap(left,2)
        r = gap(right,3)
        ans = []
        for g in (zero,half):
            if l<=g<=r and self.vertex(I,E,left,right,(g,),e):
                ans.append(g)
        if r>1 and self.dotted(I,E,left,r,e):
            ans.append(2)
        return tuple(ans)

    def accept(self,I,E,left,right):
        e = self.narrow(I,E,left,right)
        if e is None:
            return False
        opts = []
        for pair in combinations(range(len(I)),2):
            args = [tuple(z[j] for j in pair) for z in (I,E,left,right)]
            G = self.contacts(*args,e)
            if not G:
                return False
            opts.append(G)
        if len(I)==3:
            for G in product(*opts):
                if 2 in G:
                    return True
                if self.vertex(I,E,left,right,G,e):
                    return True
            return False
        return True

    def prove(self,I,E,left,right,depth=0):
        if not self.accept(I,E,left,right):
            return 1
        if depth>=36:
            raise ArithmeticError('open',I,E,tuple(map(float,left)),tuple(map(float,right)))
        k = max(range(len(I)),key=lambda j:right[j]-left[j])
        mid = ((left[k]+right[k])/2,)
        return (self.prove(I,E,left,right[:k]+mid+right[k+1:],depth+1)
               +self.prove(I,E,left[:k]+mid+left[k+1:],right,depth+1))

def check(N,isolated):
    z = Front(N,isolated)
    I = (1,2,3)
    P = [z.profiles(i) for i in I]
    leaves = 0
    families = 0
    for E in product(*P):
        a,b = zip(*(p[v] for p,v in zip(P,E,strict=True)),strict=True)
        leaves += z.prove(I,E,a,b)
        families += 1
    assert leaves>=families>0
    print('N',N,'isolated',isolated,'families',families,'excluded leaves',leaves,flush=True)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checks must be enabled')
    for N in (11,12):
        check(N,True)
        check(N+1,False)
