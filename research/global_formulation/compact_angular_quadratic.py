"""Maximum of the energy of the Gram matrix with scaled off-diagonal entries."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from . import compact_angular_tail as tail
from .compact_distances import O,Z,HALF,root

DESCRIPTION="research/global_formulation/compact_angular_quadratic.md"
RANKS=(9,10)
SAMPLES=(Z,Q(1,3),Q(2,3),Q(4,5),Q(9,10),Q(19,20),Q(99,100),O)


def measured(fixture):
    """The fixture uses normals of square two. All square roots cancel."""
    F,data,dot,walls,G,V,vertices,norms,actual=fixture.example()
    inside=tuple(F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"])
    centers=[inside]+[z for _,z,_,_ in actual.values()]
    zero=F(0)
    @lru_cache(None)
    def inverse(I,r):
        return fixture.inverse([[G[i][j]/2 if i==j else G[i][j]*r/2 for j in I] for i in I],F)
    def apply(A,x):
        return [sum((a*b for a,b in zip(row,x,strict=True)),zero) for row in A]
    def prod(a,b):
        return sum((u*v for u,v in zip(a,b,strict=True)),zero)
    moves={}
    for p,I in enumerate(V):
        for j,i in enumerate(I):
            R=I[:j]+I[j+1:]
            q,=[q for q,K in enumerate(V) if q!=p and set(R)<=set(K)]
            h,=set(V[q])-set(R)
            moves[p,j]=(R,q,h)
    cases=Counter()
    coverage=defaultdict(set)
    for z in centers:
        heights=tuple(-dot(z,w) for w in walls)
        assert all(t.sign()>0 for t in heights)
        H2=[dot(z,y)*dot(z,y)/a for y,a in zip(vertices,norms,strict=True)]
        for r in SAMPLES:
            f=[tuple(heights[i] for i in I) for I in V]
            v=[apply(inverse(I,r),x) for I,x in zip(V,f,strict=True)]
            P=[prod(x,y)/2 for x,y in zip(f,v,strict=True)]
            maxima=[p for p,a in enumerate(P) if all((a-b).sign()>=0 for b in P)]
            if r==1:
                assert all(t==s+dot(z,z) for t,s in zip(P,H2,strict=True))
            assert maxima
            coverage[str(r)].update(maxima)
            for p in maxima:
                cases["maxima"]+=1
                I=V[p]
                C=inverse(I,O)
                L=inverse(I,r)
                for j,i in enumerate(I):
                    R,q,h=moves[p,j]
                    B=inverse(R,r)
                    D=inverse(R,O)
                    u=[-G[k][h]/2 for k in I]
                    y=u[:j]+u[j+1:]
                    fR=f[p][:j]+f[p][j+1:]
                    t=apply(B,y)
                    a=1-r*r*prod(t,y)
                    assert a.sign()>0
                    W=v[p][j]*v[p][j]/L[j][j]
                    E=heights[h]+r*prod(t,fR)
                    assert E.sign()>0 and (W*a-E*E).sign()>=0
                    assert W-E*E/a==2*(P[p]-P[q])
                    if not r:
                        assert (heights[i]-heights[h]).sign()>=0
                    g=prod(apply(C,u),u)-1
                    A=prod(apply(C,u),f[p])
                    assert g.sign()>0 and (A+heights[h])*(A+heights[h])==2*H2[p]*g
                    X=apply(C,f[p])[j]
                    assert A-r*prod(t,fR)==(apply(C,u)[j]*X/C[j][j]
                                     +(1-r)*prod(apply(D,t),fR))
                    cases["directions"]+=1
                    if (u[j]-1).sign()>0:
                        cases["disjoint"]+=1
                        b=list(u)
                        b[j]=F(1)
                        g0=prod(apply(C,b),b)-1
                        assert g0.sign()>=0
                        # F(n_h) plus A_0 bounds the new radical above.
                        # Derivative comparison gives the bound with no new square roots.
                        target=prod(apply(C,b),f[p])+heights[h]
                        assert target.sign()>0 and (target*target-2*H2[p]*g0).sign()>=0
    assert cases["directions"]==8*cases["maxima"]
    inverse.cache_clear()
    return dict(centers=len(centers),checks=dict(cases),positions={k:sorted(v) for k,v in coverage.items()})


def product(M,u):
    return tuple(sum((x*y for x,y in zip(row,u,strict=True)),Z) for row in M)


def dot(u,v):
    return sum((a*b for a,b in zip(u,v,strict=True)),Z)


@lru_cache(None)
def scaled(T,i,r):
    """Return the inverse on T minus i, padded by a zero row and column. i=-1 keeps T."""
    M=tail.data(T)[1]
    I=range(T[1])
    J=[j for j in I if j!=i]
    A=[[O if j==k else r*M[j][k] for k in I]+[Q(int(j==k)) for k in I] for j in I]
    for j in J:
        assert A[j][j]>0
        A[j]=[a/A[j][j] for a in A[j]]
        for k in J:
            if k!=j and A[k][j]:
                A[k]=[a-A[k][j]*b for a,b in zip(A[k],A[j],strict=True)]
    C=tuple(tuple(A[j][k+len(I)] if j!=i and k!=i else Z for k in I) for j in I)
    assert all(C[j][k]==C[k][j]>=0 for j in I for k in I)
    if i<0 and r==1:
        assert C==tuple(map(tuple,tail.data(T)[0]))
    return C


@lru_cache(None)
def radial(n,r):
    """Upper bound for the omitted components by positive test vectors."""
    a=Z
    for j in range(1,n+1):
        for D in tail.types(n,j):
            C=scaled(D,-1,r)
            y=[O]*j
            for _ in range(6):
                z=product(C,y)
                b=max(u/v for u,v in zip(z,y,strict=True))
                y=z
            a=max(a,(1-r)*b)
    return min(O,a)


@lru_cache(None)
def contacts(T,i):
    """All simple contacts on T minus i. A dotted pair is relaxed to one."""
    C=scaled(T,-1,O)
    K=scaled(T,i,O)
    out=[]
    for d in range(4):
        for s in combinations([k for k in range(T[1]) if k!=i],d):
            u=tuple(O if k==i else HALF if k in s else Z for k in range(T[1]))
            q=dot(product(K,u),u)
            if q>=1:
                continue
            v=product(C,u)
            g=dot(v,u)-1
            assert g>=0 and g+1-q==v[i]*v[i]/C[i][i]
            out.append((u,v,g))
    assert out
    return tuple(out)


def upper_vector(T,i,r,entry):
    u,v,g=entry
    b=product(scaled(T,i,r),u)
    H=scaled(T,-1,r)
    k=root((1-r*r*dot(b,u))/H[i][i],True)
    y=tuple(v[j]-r*b[j]+k*H[i][j] for j in range(T[1]))
    assert min(y)>=0
    return y


def capacity(M,v,w,g):
    """Lower bound for w x if v x >= sqrt(g) and x' inv(M) x <=1."""
    if not g:
        return Z
    a=product(M,v)
    A=dot(a,v)
    B=dot(a,w)
    D=dot(product(M,w),w)
    if A<g:
        return None
    if B<=0 or B*B<=D*(A-g):
        return Z
    assert A*D>=B*B
    return max(Z,(B*root(g)-root((A*D-B*B)*(A-g),True))/A)


UNIT=10**8


def weight(T,i,r,note):
    """An axis test or a rational direction from the first contact."""
    C,G,_=tail.data(T)
    entry=contacts(T,i)
    if note=="axis":
        w=tuple(C[i])
    else:
        assert note=="direct"
        w=upper_vector(T,i,r,entry[0])
    val=None
    for P in entry:
        v=upper_vector(T,i,r,P)
        fee=capacity(G,v,w,P[-1])
        if fee is not None:
            if val is None or fee<val:
                val=fee
                arg=P
    if val is None:
        return None
    return w,int(val*UNIT),tuple(k for k,x in enumerate(arg[0]) if x==HALF)


def crude(T,r,note):
    """A finite search for test coefficients with exact evaluation at every step."""
    G=tail.data(T)[1]
    L=[weight(T,i,r,note) for i in range(T[1])]
    if not all(L):
        return dict(empty=True,bound=2)
    n=len(L)
    I=range(n)
    u,a,p=zip(*L,strict=True)
    B=[product(G,w) for w in u]
    K=[[int(-((-UNIT*dot(B[i],u[j]))//1)) for j in I] for i in I]
    assert all(0<K[i][i] and K[i][j]==K[j][i] for i in I for j in I)
    steps=[0]*n
    best=Z
    pick=None
    for _ in range(60):
        for i in I:
            pay=sum(steps[j]*K[i][j] for j in I if i!=j)
            steps[i]=max(0,(a[i]*UNIT-pay)//K[i][i])
        d=sum(t*b for t,b in zip(steps,a,strict=True))
        c=sum(steps[i]*steps[j]*K[i][j] for i in I for j in I)
        if c and Q(d*d,UNIT*c)>best:
            best=Q(d*d,UNIT*c)
            pick=tuple(steps)
    return dict(bound=Q(int(best*UNIT),UNIT),profile=note,weights=pick,lower=a,contacts=p)


def report():
    out={}
    for n in RANKS:
        rec=[]
        for d in range(1,n+1):
            for T in tail.types(n,d):
                if T in out:
                    continue
                out[T]=[]
                for r in SAMPLES:
                    w=max((crude(T,r,note) for note in ("axis","direct")),key=lambda u:u["bound"])
                    out[T].append(w)
                if d>=4:
                    print(T," ".join(format(float(v["bound"]),".5f") for v in out[T]),flush=True)
    rank={}
    for n in RANKS:
        data=[]
        for j,r in enumerate(SAMPLES):
            prices={}
            for T,Q1 in out.items():
                if T[1]>n:
                    continue
                P=Q1[j]["bound"]
                b=radial(n-T[1],r)**2
                if (P>=1 and b<1) or P>1:
                    prices[T]=O
                elif b==1:
                    prices[T]=Z
                else:
                    prices[T]=P*(1-b)/(1-P*b)
            minimum=tail.minimum(n,prices)
            data.append(dict(rate=r,prices={t[0]+str(t[1]):v for t,v in prices.items()},
                          lowest=minimum[n]))
        rank[str(n)]=data
    return dict(samples=SAMPLES,components={t[0]+str(t[1]):L for t,L in out.items()},charges=rank)
