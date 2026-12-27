"""Projected exchanged normals give a scalar inequality at all retained ranks."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from collections import Counter,defaultdict
from math import comb
from . import compact_angular_perspective as persp,compact_angular_groups as gr
from . import compact_angular_shared as sh,compact_angular_tiny as tiny
from .compact_angular_model import O,Z,HALF,join,down,up,BIG
from .compact_distances import Row,root
from .compact_angular_groups import core,sumrow
DESCRIPTION="research/global_formulation/compact_angular_projection.md"
CHOICES=((O,Z),(O,O),(O,Q(3)),(HALF,Z),(Q(4,5),Z))
K5=(3+root(5))/8


def factors(c,theta,lam):
    h=(theta*c-1)/(theta*c+1)
    a=1/(1+lam*h)
    return a,2*a/(1+theta*c)


def choose(n,k):
    assert n>=0
    return comb(n,k) if 0<=k<=n else 0


@lru_cache(None)
def submatrix(T,U):
    assert T!=BIG
    if not U:
        return {}
    A=core.sub(sh.graph(T,5),U)
    C=sh.alg.dual(A)
    return {(i,j):tiny.bounds(C[k][l]) for k,i in enumerate(U) for l,j in enumerate(U)
            if i<=j and C[k][l]!=sh.alg.ZERO}


@lru_cache(None)
def kernel(T,r,theta,lam):
    """Sum over the nonempty r-subsets of one component, identities on the full energy."""
    assert 1<=r<=T[1] and (theta>=1 or lam==0)
    if T==BIG:
        if r==1:
            a,b=factors(O,theta,lam)
            return 2*(a-b),down(-b*(1-K5)),{}
        a,b=factors(1/(1-K5),theta,lam)
        return down(2*(a-b)),down(-2*b),{}
    const=Z
    M=defaultdict(Q)
    for U in combinations(range(T[1]),r):
        C=submatrix(T,U)
        cost=Z
        for i in U:
            a,b=factors(C[i,i][0],theta,lam)
            const+=a-b
            cost+=b
            h=factors(C[i,i][1],theta,lam)[0]
            for ij,(x,y) in submatrix(T,tuple(j for j in U if i!=j)).items():
                M[ij]+=h*x
        for ij,(x,y) in C.items():
            M[ij]-=cost*y
    return down(const),Z,{ij:down(y)*(2 if ij[0]!=ij[1] else 1) for ij,y in M.items() if y}


@lru_cache(None)
def hits(o,l,D,positive):
    J=choose(o,l)
    assert J and D[1]<=o
    if not positive:
        return J*Q(l,o)
    _,a=persp.spectral(D,tuple(range(D[1])))
    return max(Z,Q(choose(o-D[1],l-D[1])),J*(O-Q(o-l,o)*a))


def lhs(p,s,theta,lam):
    terms=[]
    for (c,T),(m,e) in p.pop.items():
        o=p.n-T[1]
        pairs=[(D,p.mark[c,D,T]) for D in p.classes[c] if (c,D,T) in p.mark]
        fixed=m-e-sumrow(v for D,v in pairs)
        for r in range(max(1,s-o),min(T[1],s)+1):
            l=s-r
            b=choose(o,l)
            h,a,M=kernel(T,r,theta,lam)
            terms.append((b*a)*e+(b*h)*fixed)
            for ij,v in M.items():
                terms.append((b*v)*p.V[join("wall",c,T,*ij)])
            for D,w in pairs:
                terms.append(down(h*hits(o,l,D,h>=0))*w)
    return sumrow(terms)


@lru_cache(None)
def contact(A,i,j,U):
    C=core.inverse(core.sub(A,U))
    v=[core.weight(A[i][k]) for k in U]
    w=[core.weight(A[j][k]) for k in U]
    return core.weight(A[i][j])+sum((v[a]*x*w[b] for a,row in enumerate(C) for b,x in enumerate(row)),Z)


@lru_cache(None)
def correction(n,s,theta):
    amounts=defaultdict(Q)
    for k,(a,A) in enumerate(gr.catalog()):
        sides=tuple(range(a+1))
        for i,j in combinations(sides,2):
            old=tuple(h for h in range(len(A)) if h not in (i,j))
            for r in range(len(old)+1):
                count=choose(n-1-len(old),s-1-r)
                if count==0:
                    continue
                for U in combinations(old,r):
                    q=contact(A,i,j,U)
                    if q>=theta:
                        continue
                    retained=tuple(x for x in U if x<=a)
                    for J in gr.walks.subsets(retained):
                        amounts[gr.weight_key(k,J)]+=2*count*(1-q/theta)
    return {k:up(a) for k,a in amounts.items() if a}


def add(p):
    p.registry="all_retained_ranks"
    start=len(p.B)
    for s in range(2,p.n+1):
        for j,(theta,lam) in enumerate(CHOICES):
            row=lhs(p,s,theta,lam)
            rhs=sumrow(a*p.V[k] for k,a in correction(p.n,s,theta).items())
            p.ge(join("common_projection",s,j),rhs-row)
    return dict(projection_blocks=len(p.B)-start,ranks=p.n-1)


def control(fixture):
    """The original unnormalized normals have square two in this chamber."""
    F,data,dot,walls,G,V,vertices,norms,actual=fixture.example()
    z=tuple(F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"])
    v=tuple(dot(z,x) for x in walls)
    center=len(v)
    B=tuple(tuple(t)+(x,) for t,x in zip(G,v,strict=True))+(v+(dot(z,z),),)
    zero,one=F(0),F(1)
    @lru_cache(None)
    def g(R,i,j):
        if i>j:
            return g(R,j,i)
        if not R:
            return B[i][j]
        K,k=R[:-1],R[-1]
        den=g(K,k,k)
        assert den.sign()>0
        return g(K,i,j)-g(K,i,k)*g(K,k,j)/den
    @lru_cache(None)
    def measure(R,i):
        a=g(R,i,i)/2
        u=-g(R,i,center)
        m=-g(R,center,center)
        assert a.sign()>0 and (1-a).sign()>=0 and u.sign()>0 and m.sign()>0
        I=tuple(sorted((*R,i)))
        M=-g(I,center,center)
        assert 2*a*(M-m)==u*u
        fees=[]
        for theta,lam in CHOICES:
            h=(theta-a)/(theta+a)
            fees.append((m-2*a*M/(a+theta))/(1+lam*h))
        return a,u,M,fees
    count=Counter()
    bysize=Counter()
    for P,Q1 in combinations(V,2):
        K=tuple(sorted(set(P)&set(Q1)))
        if len(K)!=7:
            continue
        i,=set(P)-set(K)
        j,=set(Q1)-set(K)
        count["edges"]+=1
        for R in gr.walks.subsets(K):
            a,u,M,ui=measure(R,i)
            b,t,N,tj=measure(R,j)
            m=-g(R,center,center)
            q=-g(R,i,j)/2
            assert q.sign()>=0
            r=(a*b-q*q)*m+(b*u*u+a*t*t+2*q*u*t)/2
            assert r.sign()>=0
            f=a*M/(a+q)+b*N/(b+q)-m
            assert f.sign()>=0 and 2*f*(a+q)*(b+q)==2*r+q*(u-t)*(u-t)
            bysize[len(R)+1]+=1
            count["projections"]+=1
            count["zero_contact"]+=int(q==0)
            count["determinant_equal"]+=int(r==0)
            for k,(theta,lam) in enumerate(CHOICES):
                fee=2*(1-q/theta)*m if (q-theta).sign()<0 else zero
                assert (fee-ui[k]-tj[k]).sign()>=0
                count["prices"]+=1
    assert count["edges"]==164 and count["projections"]==164*128
    assert all(bysize[r]==164*comb(7,r-1) for r in range(1,9))
    assert count["zero_contact"] and count["determinant_equal"]
    measure.cache_clear()
    g.cache_clear()
    print("Projection comparisons",dict(count),flush=True)
    return dict(counts=dict(count),per_rank=dict(bysize))


def summary(n):
    terms=[]
    known=set()
    for T in sh.ex.components(n):
        for r in range(1,T[1]+1):
            for j,(theta,lam) in enumerate(CHOICES):
                v,a,entries=kernel(T,r,theta,lam)
                assert T==BIG or a==0
                terms.append((T,r,j,v,a,tuple(sorted(entries.items()))))
    for s in range(2,n+1):
        for theta,lam in CHOICES:
            d=correction(n,s,theta)
            assert all(v>0 for v in d.values())
            known.update(d)
    import hashlib
    from .conic import canonical
    return dict(n=n,types=len(sh.ex.components(n)),kernels=len(terms),
                touched_supports=len(known),kernel_sha256=hashlib.sha256(canonical(terms)).hexdigest())
