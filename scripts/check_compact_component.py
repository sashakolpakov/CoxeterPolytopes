"""Component bounds without a flag assumption, by closing adjacent directions.

All radical and trigonometric enclosures are rational. Each test uses only
the original vertex vector and the closed-form estimates in compact_projection.md.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from functools import lru_cache
from math import isqrt, factorial
from argparse import ArgumentParser
from check_compact_projection import lo, hi, J_lower, T
from check_compact_common_walls import gram_inverse, weights, diagonal

S = 10**7
half = Q(1,2)
zero = Q(0)
one = Q(1)


def floor(q):
    return q*S//1


def ceil(q):
    return -(-q*S//1)


def diagrams(r):
    yield 'A', [(i,i+1,3) for i in range(r-1)]
    yield 'B', [(i,i+1,4 if i==r-2 else 3) for i in range(r-1)]
    if r in (3,4):
        yield 'H', [(i,i+1,5 if not i else 3) for i in range(r-1)]
    if r==4:
        yield 'F', [(0,1,3),(1,2,4),(2,3,3)]
    for name,arms in [('D',(1,1,r-3)), ('E',(1,2,r-4))]:
        if name=='D' and r>=4 or name=='E' and 6<=r<=8:
            edges = []
            k = 0
            for a in arms:
                p = 0
                for _ in range(a):
                    k += 1
                    edges.append((p,k,3))
                    p = k
            yield name,edges


@lru_cache(maxsize=80)
def weight(m,root):
    if m<=5:
        return root(weights(root)[m])
    # Machin's identity and alternating remainders
    def partial(x,n):
        return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
    lower = 16*partial(Q(1,5),14)-4*partial(Q(1,239),15)
    upper = 16*partial(Q(1,5),15)-4*partial(Q(1,239),14)
    x = (upper if root==lo else lower)/m
    value = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(8 if root==lo else 9))
    return Q(value*10**12//1+(root==hi),10**12)


def outer(capacity):
    # Each outside contact costs <3/4. Distinct outside components
    # consume their own ranks. At most two can occur.
    yield zero,zero,zero
    if not capacity:
        return
    costs = set()
    for r in range(1,capacity+1):
        if r==1:
            choices = [('A',[])]
        elif r==2:
            choices = [('I',[(0,1,k)]) for k in (3,4,5)]
        else:
            choices = diagrams(r)
        for _,edges in choices:
            L,U = [gram_inverse(r,edges,root) for root in (lo,hi)]
            for j in range(r):
                for m in (3,4,5):
                    a,b = L[j][j]*weights(lo)[m],U[j][j]*weights(hi)[m]
                    if a<Q(3,4):
                        costs.add((r, floor(a), ceil(b)))
    seen = set()
    for k in (1,2):
        for values in product(sorted(costs),repeat=k):
            if sum(v[0] for v in values)>capacity:
                continue
            l = Q(sum(v[1] for v in values),S)
            u = Q(sum(v[2] for v in values),S)
            a = Q(max(v[1] for v in values),S)
            if l>=Q(3,4) or (l,u,a) in seen:
                continue
            seen.add((l,u,a))
            yield l,u,a


def native(edges,r):
    # Cutting the edge between two closed directions leaves at most
    # one contact in each half. A label >=6 must attach at a leaf.
    for k in (1,2):
        for pos in combinations(range(r),k):
            for labels in product((3,4,5),repeat=k):
                yield tuple(zip(pos,labels,strict=True))
    for i in range(r):
        others = [a+b-i for a,b,m in edges if i in (a,b)]
        if len(others)==1:
            j = others[0]
            for m in range(6,32):
                yield ((i,m),)
                for u in (3,4,5):
                    yield ((i,m),(j,u))

class Component:
    def __init__(self,r,kind,edges,budget,ambient,all_ties=False):
        self.all_ties = all_ties
        assert r>=3 and budget<=Q('.7')
        self.r,self.kind,self.edges,self.budget = r,kind,edges,budget
        self.I = tuple(range(r))
        self.a = tuple((a,b) for a,b,_ in edges)
        self.out = tuple(outer(ambient-r))
        self.L,self.U = [gram_inverse(r,edges,root) for root in (lo,hi)]
        L,U = self.L,self.U
        self.K = [[min(S,ceil(U[i][j]/lo(L[i][i]*L[j][j]))) for i in self.I] for j in self.I]
        self.edgeval = {e:floor(lo(J_lower(L[e[0]][e[1]]**2/(U[e[0]][e[0]]*U[e[1]][e[1]]))))
                        for e in self.a}
        # Angle label 32 or greater is already too expensive.
        assert min(L[i][i] for i in self.I)>Q('1.49')
        assert (Q(22,7)/32)**2 < Q('.01')
        assert (Q('1.49')*Q('.99')-1)*100 > 4*budget/(1-budget)**2
        self.f = T(budget)
        self.candidates = []

    def bound(self,axes,bonds):
        # Lower norm from any nonnegative combination of directional comparisons.
        d = [((j,),z) for j,z in enumerate(axes) if z]+list(bonds.items())
        if not d:
            return 0
        d.sort(key=lambda p:-p[1])
        rows = [p[0] for p in d]
        vals = [p[1] for p in d]
        K = [[max(self.K[a][b] for a in row for b in other) for row in rows] for other in rows]
        best = 0
        for j,z in enumerate(vals):
            best = max(best,z*z//S)
            for k in range(j):
                best = max(best,(z+vals[k])**2//(2*S+2*K[j][k]))
        # Coordinate improvement on the witnesses. Every iterate is valid.
        for start in range(min(3,len(rows))):
            w = [0]*len(rows)
            residual = [z*S for z in vals]
            score = 0
            for step in range(4*len(rows)):
                i = start if not step else max(range(len(rows)),key=lambda k:abs(max(-w[k]*S,residual[k])))
                t = max(-w[i],(residual[i]+S//2)//S)
                if not t:
                    break
                w[i]+=t
                score += (2*residual[i]-t*S)*t
                residual = [x-t*y for x,y in zip(residual,K[i],strict=True)]
                best = max(best,score//(S*S))
        return best

    def prices(self,w,root):
        M = self.L if root==lo else self.U
        beta = [(i,weight(m,root)) for i,m in w]
        v = [sum(b*M[i][j] for i,b in beta) for j in self.I]
        return sum(b*v[i] for i,b in beta)-1, v

    @lru_cache(maxsize=2048)
    def affine_attachments(self,i,m):
        # All connected old subtrees containing i with simple or double bonds.
        ans = []
        for r in range(2,self.r+1):
            for T in combinations(self.I,r):
                if i not in T:
                    continue
                edges = [(a,b,l) for a,b,l in self.edges if a in T and b in T]
                if len(edges)==r-1 and all(l<=4 for _,_,l in edges):
                    if weights(lo)[m]*diagonal(i,edges,lo)==1:
                        ans.append(T)
        return ans

    def affine(self,w):
        for i,m in w:
            if m<=4 and any(all(j==i or j not in T for j,n in w)
                            for T in self.affine_attachments(i,m)):
                return True
        if len(w)==2 and all(m==3 for i,m in w):
            # A simple cycle in the old tree plus this single wall.
            seen = {w[0][0]}
            for _ in self.I:
                for i,j,k in self.edges:
                    if k==3 and (i in seen or j in seen):
                        seen.update((i,j))
            if w[1][0] in seen:
                return True
        return False

    def coexist(self,first,second):
        _,_,w,q,h,H,_ = first
        _,_,v,u,t,Tmax,_ = second
        def cross(root,M):
            return sum(weight(i,root)*weight(j,root)*M[b][c] for b,i in w for c,j in v)
        top = hi(H*Tmax)-cross(lo,self.L)
        if top<0:
            return False
        if q[0] and u[0]:
            return True
        low = lo(h*t)-cross(hi,self.U)
        if low<=0 or top>=weight(10,lo):
            return True
        return any(low<=weight(m,hi) and weight(m,lo)<=top for m in range(3,10))

    def wall(self,w):
        if self.affine(w):
            return
        low,v = self.prices(w,lo)
        high,u = self.prices(w,hi)
        if high<=0 or (all(m==3 for _,m in w)
                           and all(m==3 for _,_,m in self.edges)):
            return
        A = [v[i]**2/self.U[i][i] for i in self.I]
        B = [u[i]**2/self.L[i][i] for i in self.I]
        pairs = combinations(self.I,2) if self.all_ties else self.a
        if not any(min(B[i],B[j])*self.f >= low for i,j in pairs):
            return
        for q,Qmax,target in self.out:
            if q:
                if max(m for i,m in w)>=6 or high+Qmax<=target:
                    continue
            h = max(low+q,target)
            H = high+Qmax
            if H<=0:
                continue
            J = tuple(j for j in self.I if B[j]*self.f>=h)
            if len(J)<2 or not (self.all_ties or any(i in J and j in J for i,j in self.a)):
                continue
            if any(A[j]>H*self.f for j in self.I if j not in J):
                continue
            assert all(A[j]>H*self.f for j in J), (w,q,J)
            if len(J)>4:
                continue
            # Compare all the native lower bounds with (3b).
            if any(lo(h)/(1+hi(1-h/B[j])) >= hi(high) for j in J):
                continue
            if sum(weight(m,lo)*lo(self.L[i][i])*J_lower(
                    h/B[i] if i in J else A[i]/H) for i,m in w) >= hi(high):
                continue
            # Lower bound for every projection, including nonclosing axes.
            axes = tuple(floor(J_lower(h/B[j] if j in J else A[j]/H)) for j in self.I)
            if self.bound(axes,{})>=ceil(self.budget):
                continue
            L,U = self.L,self.U
            forces = {}
            for edge in self.a:
                i,j = edge
                if (i in J)==(j in J):
                    continue
                if j in J:
                    i,j = j,i
                # Upper bound on squared norm after spatial projection to ij.
                M = ((U[i][i]*u[j]**2+U[j][j]*u[i]**2-2*L[i][j]*v[i]*v[j])/
                     (L[i][i]*L[j][j]-U[i][j]**2))
                assert M>h and H>A[j]
                D = h/(M-h)+A[j]/(H-A[j])
                forces[edge] = floor(J_lower(D/(1+D)))
            self.candidates.append((J,axes,w,(q,Qmax),h,H,forces))

    def solve(self,show=0):
        for w in native(self.edges,self.r):
            self.wall(w)
        self.best = 2*S
        self.partial = 2*S
        self.cheap = []
        self.weak = []
        self.count = 0
        def visit(index,used,axes,tied,chosen):
            self.count += 1
            bonds = {e:max([self.edgeval[e]]+[row[-1].get(e,0) for row in chosen]) for e in self.a if e not in tied}
            value = self.bound(axes,bonds)
            if not chosen or len(chosen[0][0])<self.r:
                self.partial = min(self.partial,value)
            elif value<4500000:
                _,_,w,q,h,H,_ = chosen[0]
                self.cheap.append((w,floor(q[0]),floor(h),value))
            if value<self.best:
                self.best = value
                self.weak = []
            if value==self.best and len(self.weak)<3:
                self.weak.append(tuple((j,w,floor(q[0])) for j,_,w,q,_,_,_ in chosen))
            for n in range(index,len(self.candidates)):
                wall = self.candidates[n]
                J,v,w,q,h,H,_ = wall
                if used.intersection(J):
                    continue
                if any(not self.coexist(wall,old) for old in chosen):
                    continue
                new = tuple(max(x,y) for x,y in zip(axes,v,strict=True))
                visit(n+1,used.union(J),new,tied.union(e for e in self.a if all(k in J for k in e)),chosen+(wall,))
        visit(0,set(),(0,)*self.r,set(),())
        print(self.kind+str(self.r),len(self.candidates),self.count,min(floor(self.budget),self.best),min(floor(self.budget),self.partial),self.weak[:show],flush=True)
        if self.cheap and show:
            print('Low full',self.cheap,flush=True)
        return min(floor(self.budget),self.best)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checks must be enabled')
    parser = ArgumentParser()
    parser.add_argument('--min-rank',type=int,default=3)
    parser.add_argument('--max-rank',type=int,default=10)
    parser.add_argument('--ambient',type=int,default=10)
    parser.add_argument('--cap',type=Q,default=Q('.58'))
    parser.add_argument('--kinds',default='ABDEFH')
    parser.add_argument('--show',type=int,default=1)
    args=parser.parse_args()
    for r in range(args.min_rank,args.max_rank+1):
        for kind,edges in diagrams(r):
            if kind in args.kinds:
                Component(r,kind,edges,args.cap,args.ambient).solve(args.show)
