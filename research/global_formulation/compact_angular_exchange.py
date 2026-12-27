"""Use every reverse edge to price a tilted height at the other end."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from . import compact_angular_tail as tail
from .compact_distances import O,Z,HALF,root

DESCRIPTION="research/global_formulation/compact_angular_exchange.md"
RANKS=(9,10)
SAMPLES=(Z,HALF,Q(3,4),O)


def measured(fixture):
    """The fixture uses normals of square two. All square roots cancel."""
    F,data,dot,walls,G,V,vertices,norms,actual=fixture.example()
    inside=tuple(F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"])
    centers=[inside]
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
    for z in centers:
        delta=-dot(z,z)
        heights=tuple(-dot(z,w) for w in walls)
        assert all(t.sign()>0 for t in heights)
        H2=[dot(z,y)*dot(z,y)/a for y,a in zip(vertices,norms,strict=True)]
        for r in SAMPLES:
            f=[tuple(heights[i] for i in I) for I in V]
            Df=[apply(inverse(I,O),x) for I,x in zip(V,f,strict=True)]
            v=[apply(inverse(I,r),x) for I,x in zip(V,f,strict=True)]
            W2={(p,i):v[p][j]*v[p][j]/(2*inverse(I,r)[j][j])
                  for p,I in enumerate(V) for j,i in enumerate(I)}
            total=F(0)
            for p,I in enumerate(V):
                C=inverse(I,O)
                for j,i in enumerate(I):
                    R,q,h=moves[p,j]
                    B=inverse(R,r)
                    D=inverse(R,O)
                    u=[-G[k][h]/2 for k in I]
                    y=u[:j]+u[j+1:]
                    fR=f[p][:j]+f[p][j+1:]
                    c=C[j][j]
                    X=Df[p][j]*Df[p][j]/(2*c)
                    W=W2[q,h]
                    total+=W
                    P=apply(C,u)[j]/c
                    g=prod(apply(C,u),u)-1
                    assert g==c*P*P+prod(apply(D,y),y)-1 and g.sign()>0
                    n=1-r*r*prod(apply(B,y),y)
                    E=heights[h]+r*prod(apply(B,y),fR)
                    assert n.sign()>0 and E*E==2*n*W
                    w=apply(B,fR)
                    K=apply(D,y)
                    L=[b*(1-r) if e.sign() else F(0) for b,e in zip(w,K,strict=True)]
                    m=P*Df[p][j]+E+prod(K,L)
                    assert m*m==2*g*H2[p]
                    charge=prod(L,apply(D,L))/2
                    left=H2[p]-X-charge
                    assert (left-delta).sign()>=0
                    if not r:
                        assert W==heights[h]*heights[h]/2
                    if r==1:
                        assert charge==0 and H2[p]-X==H2[q]-W
                    H=(c*P*P-1)*left-X-W
                    assert H.sign()<=0 or (4*c*P*P*X*W-H*H).sign()>=0
                    if (u[j]-1).sign()>0:
                        assert (P-1).sign()>0
                        cases["disjoint"]+=1
                    for theta,s in ((O,O),(HALF,Q(2)),(Q(3,4),HALF),(Q(9,10),Q(5))):
                        a=theta*theta
                        b=F(1)/c
                        correction=1-P*P/a
                        if correction.sign()<0:
                            correction=F(0)
                        value=(s*(a-b)*left-s*(1+s)*b*X)/(a+s*b)
                        assert (W+s*correction*(H2[p]-X)-value).sign()>=0
                        cases["prices"]+=1
                    cases["directions"]+=1
            assert sum(W2.values(),F(0))==total
            cases["totals"]+=1
            print("Reversed prices",r,dict(cases),flush=True)
    assert cases["directions"]==328*len(SAMPLES)
    inverse.cache_clear()
    return dict(centers=len(centers),checks=dict(cases))


from . import compact_angular_projection as proj
from .compact_angular_projection import sh,tiny,gr,join,up,down,sumrow,BIG
from .compact_distances import Row
alg=sh.alg
SEPARATE={("H",4),("F",4),("E",8)}
C0=(O+root(5))/4
C_SQ=C0*C0


@lru_cache(None)
def inverse(T,i,r):
    """Inside one occurrence. Isolate the deleted row and column before discarding them."""
    assert T!=BIG
    M=sh.graph(T,5)
    return alg.inverse(tuple(tuple(alg.ONE if j==k else alg.ZERO if i in (j,k)
        else alg.scale(alg.C[m],-r.numerator,r.denominator)
        for k,m in enumerate(row)) for j,row in enumerate(M)))


@lru_cache(None)
def lam(T,i):
    if T==BIG:
        return 1-C_SQ
    return O/tiny.bounds(inverse(T,-1,O)[i][i])[0]


@lru_cache(None)
def lost(T,r):
    if r==1 or T in SEPARATE:
        return Z
    if T==BIG or r==0:
        return O
    W=[[tiny.bounds(x)[1] for x in row] for row in inverse(T,-1,r)]
    s=[O]*T[1]
    for h in range(7):
        t=[sum((a*b for a,b in zip(row,s,strict=True)),Z) for row in W]
        ratio=max(a/b for a,b in zip(t,s,strict=True))
        s=t
    return min(O,up(((1-r)*ratio)**2))


def mult(P,Q1):
    return [[sum((p*q for p,q in zip(x,y,strict=True)),Z) for y in zip(*Q1,strict=True)] for x in P]


@lru_cache(None)
def internal(T,i,r):
    # H^2 - X^2 contains the whole part retained inside T.
    if T==BIG:
        # The singleton remaining in a pooled dihedral contributes f_j^2.
        return up((1-r)**2*(1-C_SQ)),{}
    if r==1:
        return Z,{}
    def entries(s):
        W=inverse(T,i,s)
        return [[(Z if i in (j,k) else tiny.bounds(q)[1]) for k,q in enumerate(row)] for j,row in enumerate(W)]
    V=entries(r)
    M=mult(entries(O),mult(V,V))
    return Z,{(j,k):up((1-r)**2*q*(1 if k==j else 2))
                  for j,row in enumerate(M) for k,q in enumerate(row) if j<=k and q}


@lru_cache(None)
def prices(T,r):
    if T==BIG:
        return {}
    W=inverse(T,-1,r)
    a=defaultdict(Q)
    for i,row in enumerate(W):
        c=tiny.bounds(row[i])[0]
        for j,s in enumerate(row):
            for k,t in enumerate(row):
                if j<=k:
                    a[j,k]+=(1 if k==j else 2)*tiny.bounds(s)[1]*tiny.bounds(t)[1]/c
    return {ij:up(q) for ij,q in a.items() if q}


@lru_cache(None)
def correct(theta):
    amounts=defaultdict(Q)
    for k,(a,A) in enumerate(gr.catalog()):
        I=tuple(range(a+1))
        for i,j in combinations(I,2):
            U=tuple(h for h in range(len(A)) if h not in (i,j))
            q=proj.contact(A,i,j,U)
            if q>=theta:
                continue
            for J in gr.walks.subsets(tuple(h for h in U if h<=a)):
                amounts[gr.weight_key(k,J)]+=2*(1-(q/theta)**2)
    return {k:up(v) for k,v in amounts.items() if v}


def cost(p,r):
    rhs=[]
    values={}
    for (c,T),(m,e) in p.pop.items():
        if T==BIG:
            if r==0:
                rhs.append(up(1-C_SQ)*e)
            else:
                rhs.extend(p.V[join("axis",c,T,i)] for i in range(2))
        else:
            rhs.extend(x*p.V[join("wall",c,T,*ij)] for ij,x in prices(T,r).items())
        out=sumrow(lost(D,r)*p.mark[c,D,T] for D in p.classes[c] if (c,D,T) in p.mark)
        for i in range(T[1]):
            b,L=internal(T,i,r)
            X=p.V[join("axis",c,T,i)]
            U=sumrow(x*p.V[join("wall",c,T,*ij)] for ij,x in L.items())
            values[c,T,i]=(m-X-b*e-U-out,X)
    return sumrow(rhs),values


def add(p):
    p.registry="tilted_exchange"
    start=len(p.B)
    for l,r in enumerate(SAMPLES):
        rhs,values=cost(p,r)
        for h,theta in enumerate((O,Q(4,5),Q(3,5),Q(2,5))):
            C=sumrow(x*p.V[k] for k,x in correct(theta).items())
            a=theta**2
            for m,s in enumerate((HALF,O,Q(2),Q(4))):
                lhs=[]
                for (c,T,i),(D,X) in values.items():
                    b=lam(T,i)
                    if b<a:
                        # D itself is only lower bounded. A downward coefficient
                        # is allowed even if the lower estimate is negative.
                        lhs.append(down(s*(a-b)/(a+s*b))*D-up(s*(1+s)*b/(a+s*b))*X)
                p.ge(join("tilt",l,h,m),rhs+s*C-sumrow(lhs))
    return dict(added=len(p.B)-start,parameters=len(SAMPLES))
