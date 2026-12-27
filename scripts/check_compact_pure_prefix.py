"""Simultaneous interval bounds on the pure opposite walls of an A chain.

Use the first k coordinates of the lighter half of the old centre. Split
only continuous times and use the whole label spectrum on every pair.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from collections import Counter
import sys,os,argparse

ROOT = Path(__file__).resolve().parents[1]
O,Z = Q(1),Q(0)


def cover(n,r,depth,budget,mode,heavy):
    from research.global_formulation.compact_distances import root
    from research.global_formulation.compact_label_moments import endpoints
    N = n+1
    assert 3<=r<=N//2
    edges = list(combinations(range(r),2))
    idx = list(range(r))
    diag = [Q(2*i*(N-i),N) for i in range(1,r+1)]
    def roots(t):
        return root(t),root(t,True)
    def up(t):
        return root(t,True)
    def index(i,j):
        return (i,j) if i<j else (j,i)
    K = {(i,j):roots(Q((i+1)*(n-j),(j+1)*(n-i))) for i,j in edges}
    def unc(i,j):
        return Q(min(i,j)*N)/root(i*j*(N-i)*(N-j))
    G = [[unc(i+1,j+1) for j in idx] for i in idx]
    cap = [min(O,up(4*a/(1+a)**2)) if a<1 else O for a in (G[i][i]/2 for i in idx)]
    labels = [endpoints(j,6) for j in range(2,34)]
    stats = Counter()
    def trim(lo,hi):
        if hi is not None and hi<lo:
            return None
        # Retain the entire tail from label 33 to infinity.
        if lo>=labels[-1][0]:
            return lo,hi
        for a,b in labels:
            if lo<=b:
                lo = max(lo,a)
                break
        if hi is None or hi>=labels[-1][0]:
            return lo,hi
        for a,b in reversed(labels):
            if a<=hi:
                return (lo,min(hi,b)) if lo<=min(hi,b) else None
        return None
    def range_at(t,k,g,isupper):
        # On a feasible pair the other time is at least k, and
        # f(t,k,g) decreases in t and increases in both k and g.
        if t<=k:
            return O
        z = t*t+g*g*(1-t*t)
        return min(O,(k*t+g*root((1-t*t)*(z-k*k),isupper))/z)
    def shrink(x,y):
        for _ in range(3):
            if any(l>u or l>=1 for l,u in zip(x,y)):
                return
            a = [root(1-u*u) for u in y]
            b = [up(1-l*l) for l in x]
            for i in idx:
                l = 1/(b[i]*up(diag[i]))
                u = 1/(a[i]*root(diag[i])) if a[i] else None
                W = trim(l,u)
                if W is None:
                    return
                p,q = W
                if p>0:
                    x[i] = max(x[i],root(max(Z,1-1/(p*p*diag[i]))))
                if q is not None:
                    if q*q*diag[i]<1:
                        return
                    y[i] = min(y[i],up(1-1/(q*q*diag[i])))
            angles = {}
            for i,j in edges:
                k,h = K[i,j]
                if y[i]*y[j]<k or min(y[i],y[j])<=k:
                    return
                if x[i]>y[i] or x[j]>y[j]:
                    return
                l = max(Z,x[i]*x[j]-h)/(b[i]*b[j])
                u = (y[i]*y[j]-k)/(a[i]*a[j]) if a[i]*a[j] else None
                if mode!='any' and i==0 and j==1 or mode=='two' and (i,j)==(1,2):
                    u = Z
                if mode=='one' and (i,j)==(1,2):
                    l = max(l,Q(1,2))
                W = trim(l,u)
                if W is None:
                    return
                angles[i,j] = W
                p,q = W
                for a0,b0 in ((i,j),(j,i)):
                    x[a0] = max(x[a0],range_at(y[b0],k,p,False))
                    if q is not None:
                        y[a0] = min(y[a0],range_at(x[b0],h,q,True))
            for i in idx:
                x[i],y[i] = Q(x[i]*10**10//1,10**10),Q(-(-y[i]*10**10//1),10**10)
        if all(l<=u and l<1 for l,u in zip(x,y)):
            return angles

    gram = [[float(x) for x in row] for row in G]
    def price(rows):
        S = 10**7
        R = [([int(-(-w*S//1)) for w in v],int(d*S//1)) for v,d in rows if d>0]
        def check(y,b):
            return b>0 and 2*b*b>=sum(y[i]*y[j]*G[i][j] for i in idx for j in idx)
        P = []
        for v,b in R:
            if not any(v):
                return True
            y = [sum(q*t for q,t in zip(g,v)) for g in gram]
            d = sum(q*t for q,t in zip(y,v))
            if 2*b*b>=d*.99999 and check(v,b):
                return True
            P.append((v,b,y,d))
        B = [0.0]*len(P)
        y = [0.0]*r
        for t in range(15):
            for i,(v,b,g,d) in enumerate(P):
                old = B[i]
                B[i] = max(0,old+(b-sum(y[j]*g[j] for j in idx))/d)
                for j in idx:
                    y[j] += (B[i]-old)*v[j]
        B = [round(u*10**14) for u in B]
        assert min(B)>=0
        y = [sum(a*v[i] for a,(v,b) in zip(B,R)) for i in idx]
        b = sum(a*t for a,(v,t) in zip(B,R))
        return check(y,b)
    def rows(x,y,angles):
        a = [root(1-u*u) for u in y]
        b = [up(1-l*l) for l in x]
        data = []
        def put(weights,rhs):
            assert min(weights.values())>=0
            data.append(([weights.get(i,Z) for i in idx],rhs))
        def height(weights,limit):
            v = {k:c/b[k] for k,c in weights.items()}
            put(v,sum(x[k]*w for k,w in v.items())-limit)
        for i in idx:
            put({i:1},max(x[i]/(1+b[i]),x[i]-Q(11,20)*b[i]))
            # If the native walls meet, their face uses the same distance budget.
            if a[i]**2*diag[i]>1:
                beta = 1/(b[i]*up(diag[i]))
                cost = (Q(607,1000) if n==9 else Q(279,400)) if heavy and beta>Q(1,2) else Z
                height({i:1},up((1-beta*beta)*(1-cost)))
                if i+1<r:
                    w = {j:b[i]*beta*up(diag[j])/2 for j in idx if abs(i-j)==1}
                    w[i] = max(Z,1-beta*a[i]*root(diag[i]))
                    put(w,x[i]-b[i]*up((1-beta*beta)*(1-cost)))
            if b[i]**2*diag[i]<1:
                loss = up(1-a[i]**2*diag[i])
                height({i:1},loss)
                if i+1<r:
                    w = {j:b[i]**2*up(diag[i]*diag[j])/2 for j in idx if abs(i-j)==1}
                    w[i] = 1-a[i]**2*diag[i]
                    put(w,x[i]-b[i]*loss)
        for i,j in edges:
            g,h = angles[i,j]
            if h is None:
                continue
            face = (Q(607,1000) if n==9 else Q(279,400)) if heavy and g>Q(1,2) else Z
            height({i:1,j:1},up(max(2*(1-g)*(1-face),4*(h-1)/(h+1))))
            if h<1:
                if g>0:
                    for t in (Q(1,2),Q(3,4),Q(7,8)):
                        limit = up((1+t*t-2*g*t)*(1-face))
                        height({i:t,j:1},limit)
                        height({i:1,j:t},limit)
                k,K0 = K[i,j]
                # Fourth corner of the polygon on i,j.
                put({i:y[i]-k*x[j],j:y[j]-k*x[i]},
                    1-K0*K0-b[i]*b[j]*up((1-k*k)*(1-g*g)))
                for f in idx:
                    if f in (i,j):
                        continue
                    l,u = angles[index(i,f)]
                    m,v = angles[index(j,f)]
                    if u is None or v is None:
                        continue
                    c,d = (l+g*m)/(1-g*g),(m+g*l)/(1-g*g)
                    z = max(1-c*l-d*m,(u*u+v*v+2*h*u*v)/(1-h*h)-1)
                    height({f:1,i:c,j:d},up(z))
                    if h==0 and u*u+v*v<1:
                        for t in (Q(1,4),Q(1,2),Q(3,4)):
                            for w in (Q(1,4),Q(1,2),Q(3,4)):
                                height({f:1,i:l+t,j:m+w},up(1-l*l-m*m+t*t+w*w))
            if g>1:
                for s,t in ((i,j),(j,i)):
                    height({s:g,t:1},up(h*h-1))
        return data
    def check(x,y,d):
        stats['boxes'] += 1
        if stats['boxes']>budget:
            print('budget reached',flush=True)
            return False
        angles = shrink(x,y)
        if not angles:
            stats['incompatible'] += 1
            return True
        if price(rows(x,y,angles)):
            stats['price'] += 1
            return True
        i = max(idx,key=lambda j:y[j]-x[j])
        if d==0 or y[i]-x[i]<Q(1,10**8):
            print('open prefix',n,r,[float(t) for t in x],[float(t) for t in y],flush=True)
            return False
        v = (x[i]+y[i])/2
        left,right = y[:],x[:]
        left[i] = right[i] = v
        return check(x[:],left,d-1) and check(right,y[:],d-1)
    low = [max(K[index(i,j)][0] for j in idx if i!=j) for i in idx]
    ok = check(low,cap,depth)
    print('prefix',n,r,mode,ok,stats,flush=True)
    return ok


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use serial watchdog and assertions')
    p = argparse.ArgumentParser()
    p.add_argument('--ranks',type=int,nargs='+',default=[9,10])
    p.add_argument('--size',type=int,default=4)
    p.add_argument('--mode',choices=('any','two','one'),default='any')
    p.add_argument('--depth',type=int,default=50)
    p.add_argument('--budget',type=int,default=3500)
    p.add_argument('--heavy',action='store_true')
    a = p.parse_args()
    sys.path.insert(0,str(ROOT))
    paths = [Path(__file__).resolve(),*[ROOT/'research/global_formulation'/f
             for f in ('compact_distances.py','compact_label_moments.py')]]
    def bind():
        return {str(f.relative_to(ROOT)):sha256(f.read_bytes()).hexdigest() for f in paths}
    before = bind()
    print('bindings',before,flush=True)
    assert set(a.ranks)<={9,10}
    ok = [cover(n,a.size,a.depth,a.budget,a.mode,a.heavy) for n in a.ranks]
    assert before==bind() and all(ok)


if __name__=='__main__':
    main()
