"""A common matrix of at most ten wall heights for each pair of groups.

Compute the relation and the support functionals exactly in the small
field of the represented positions. No enumeration of inactive components.
"""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement,product
from functools import lru_cache
from fractions import Fraction as Q
from . import compact_angular_represented as rep,compact_angular_legs as leg
from .compact_angular_conjugates import ONE,ZERO,C,add,sub,prod,scale,div,sign,inverse
from .compact_angular_shared import sumk
DESCRIPTION="research/global_formulation/compact_angular_circuit.md"


def metric(A):
    return tuple(tuple(ONE if i==j else scale(C[m],-1) for j,m in enumerate(v))
                 for i,v in enumerate(A))


def dot(u,v):
    return sumk(prod(a,b) for a,b in zip(u,v,strict=True))


def mv(U,v):
    return tuple(dot(r,v) for r in U)


def take(G,I):
    return tuple(tuple(G[i][j] for j in I) for i in I)


@lru_cache(25000)
def reciprocal(G):
    M=inverse(G)
    assert all(sign(x)>=0 for row in M for x in row)
    return M


def projection(G,L,R):
    """Coefficients of the nonnegative combination of fixed normals."""
    H=reciprocal(take(G,R))
    return tuple(mv(H,tuple(scale(G[i][j],-1) for j in R)) for i in L)


def pivot(G,I,h):
    """A positive linear expression with time square g at the missing index h."""
    b=tuple(scale(G[h][j],-1) for j in I)
    l=mv(reciprocal(take(G,I)),b)
    g=sub(dot(l,b),G[h][h])
    assert sign(g)>0
    return g,tuple(ONE if i==h else l[I.index(i)] if i in I else ZERO for i in range(len(G)))


def split(G,I,h,w):
    g,u=pivot(G,I,h)
    b,v=pivot(G,I,w)
    a=scale(dot(u,G[w]),-1)
    assert sign(a)>0 and prod(g,b)==prod(a,a)
    rho=div(g,a)
    r=tuple(sub(x,prod(rho,y)) for x,y in zip(u,v,strict=True))
    assert all(x==ZERO for x in mv(G,r))
    return r


def without(I,*holes):
    return tuple(j for j in I if j not in holes)


def form(cls):
    """One order of the touched indices.  Pick any seed in the class."""
    r=next(r for r,k in cls if r[0][0]>=2)
    nodes,A=rep.entries(r[2],r[3])
    n=len(nodes)
    G=metric(A)
    V=rep.distances(r,nodes)
    N,blocks=rep.graph(V)
    L=tuple(sorted(N))
    R=tuple(j for j in range(n) if j not in N)
    assert 6<=len(L)<=10 and (n,n+1) in V
    assert len(L)+len(R)==n+2
    B=projection(G,L,R)
    W=split(G,tuple(range(n)),n,n+1)
    eps=tuple(sign(W[i]) for i in L)
    assert all(eps)
    a=tuple(scale(W[i],c) for i,c in zip(L,eps,strict=True))
    D=tuple(tuple(prod(prod(a[i],a[j]),add(G[k][l],dot(B[i],tuple(G[l][t] for t in R))))
                  for j,l in enumerate(L)) for i,k in enumerate(L))
    U=tuple(range(len(L)))
    assert D==tuple(zip(*D,strict=True))
    assert all(sign(D[i][i])==1 for i in U)
    assert all(sign(D[i][j])<=0 for i,j in combinations(U,2))
    assert all(sumk(scale(x,c) for x,c in zip(row,eps,strict=True))==ZERO for row in D)
    pos={}
    for b,c in V:
        i,j=map(L.index,(b,c))
        I=without(U,i,j)
        x,y,T,m=rep.view(A,b,c)
        record=rep.tw.absolute(x,y,T,m)
        g,u=pivot(D,I,i)
        t,v=pivot(D,I,j)
        assert g==t==prod(x[1],prod(a[i],a[i]))==prod(y[1],prod(a[j],a[j]))
        assert eps[i]==-eps[j]
        assert all(sub(s,r)==scale(ONE,z*eps[i]) for z,s,r in zip(eps,u,v,strict=True))
        p,q=[tuple(sorted(L.index(k) for k in N[l] if k!=k0)) for l,k0 in ((c,b),(b,c))]
        assert x[0]==len(p) and y[0]==len(q)
        pos[i,j]=dict(record=record,I=I,g=g,u=u,v=v,groups=((x,p),(y,q)))
    assert Counter(v["record"] for v in pos.values())==dict(cls)
    return dict(labels=A,old=R,visible=L,projection=B,scales=a,signs=eps,D=D,vertices=pos)


def domain(n):
    sizes=Counter()
    stats=Counter()
    for cls in rep.family(n)[0]:
        u=form(cls)
        a=len(u["D"])
        sizes[a]+=1
        stats["classes"]+=1
        stats["positions"]+=len(u["vertices"])
        stats["unreduced_entries"]+=a*(a+1)//2
        stats["independent_entries"]+=a*(a-1)//2
        stats["one_of_each_sign"]+=int(min(Counter(u["signs"]).values())==1)
        stats["fixed_among_touched"]+=len(u["old"])
    return dict(dimension=n,counts=dict(stats),orders=dict(sorted(sizes.items())))


def isomorphism(A,B):
    assert len(A)==len(B)
    N=range(len(A))
    def grow(used):
        i=len(used)
        if i==len(A):
            return used
        for a in N:
            if a in used or sorted(A[i])!=sorted(B[a]):
                continue
            if all(A[i][j]==B[a][b] for j,b in enumerate(used)):
                v=grow((*used,a))
                if v is not None:
                    return v
    out=grow(())
    assert out is not None
    return out


def bridge(x,F):
    assert all(not x[i] for i in (2,3,4,6,7,8))
    return F(Q(x[1],x[0]),Q(x[5],x[0]))


def tests(fixture,stats):
    """Supply one labeled set at a time, checking against unit ray heights."""
    sample=fixture.example()
    F,_,pair,walls,G,V,rays,norms,actual=sample
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    def label(i,j):
        if i==j:
            return 1
        a=leg.to_field(-G[i][j]/2)
        m,=[m for m,v in C.items() if a==v]
        return m
    cls=rep.family(8)[0]
    slot={r:k for k,v in enumerate(cls) for r,a in v}
    _,observed=rep.tw.measured(Replay)
    seen=set()
    for p,h,w,r in observed:
        if not 2<=r[-1]<=6:
            continue
        J=tuple(sorted(set(V[p])|{h,w}))
        if J in seen:
            continue
        seen.add(J)
        k=slot[r]
        U=form(cls[k])
        A=tuple(tuple(label(i,j) for j in J) for i in J)
        order=tuple(J[i] for i in isomorphism(U["labels"],A))
        assert tuple(tuple(label(i,j) for j in order) for i in order)==U["labels"]
        stats["sets"]+=1
        R=tuple(order[i] for i in U["old"])
        L=tuple(order[i] for i in U["visible"])
        pos={e:next(q for q,Q0 in enumerate(V) if set(Q0)==set(J)-{L[e[0]],L[e[1]]})
             for e in U["vertices"]}
        assert set(pos.values())=={i for i,I in enumerate(V) if set(I)<=set(J)}
        stats["represented"]+=len(pos)
        z=next(iter(actual.values()))[1]
        yield k,U,pos,R,L,z,F,sample


def measurements(U,pos,R,L,z,F,sample,fixture,stats):
    _,_,pair,walls,G,V,rays,norms,actual=sample
    def val(x):
        return bridge(x,F)
    # In the fixture all original normals have square two. All products
    # of linear wall heights therefore have the common factor one half.
    def fc(A):
        return [-pair(z,walls[j]) for j in A]
    def product(v,x):
        return sum((val(a)*b for a,b in zip(v,x,strict=True)),F(0))
    def height(A):
        f=fc(A)
        H=fixture.inverse([[G[i][j]/2 for j in A] for i in A],F) if A else ()
        return -pair(z,z)+sum((H[i][j]*x*y/2 for i,x in enumerate(f) for j,y in enumerate(f)),F(0))
    fixed=height(R)
    a=fc(R)
    x=[val(t)*(b+product(l,a)) for t,b,l in zip(U["scales"],fc(L),U["projection"],strict=True)]
    assert all(b.sign()>0 for b in x)
    assert sum((t*b for t,b in zip(U["signs"],x,strict=True)),F(0))==0
    def recover(I):
        B=reciprocal(take(U["D"],I))
        return fixed+sum((val(B[i][j])*x[u]*x[v]/2
                           for i,u in enumerate(I) for j,v in enumerate(I)),F(0))
    for e,D in U["vertices"].items():
        q=pos[e]
        t=pair(z,rays[q])
        expected=t*t/norms[q]
        assert recover(D["I"])==expected
        for u in ("u","v"):
            h=product(D[u],x)
            assert h*h/2==expected*val(D["g"])
            stats["exterior_products"]+=1
        for s,B in D["groups"]:
            if not B:
                continue
            I=without(D["I"],*B)
            assert recover(I)==height(tuple(sorted(set(V[q])-{L[i] for i in B})))
            stats["simplex_feet"]+=1
        for i,j in product_pairs(D):
            I=without(D["I"],i,j)
            assert recover(I)==height(tuple(sorted(set(V[q])-{L[i],L[j]})))
            stats["polygon_feet"]+=1
    return [[b*c/2 for c in x] for b in x]


def product_pairs(D):
    return product(D["groups"][0][1],D["groups"][1][1])


def wedge(U,pos,R,L,z,F,sample,fixture,expected):
    """Attach an orthogonal normal of square two, and repeat on its hyperplane."""
    _,_,pair,walls,G,V,rays,norms,actual=sample
    t=F(1)
    while (-pair(z,z)-2*t*t).sign()<=0:
        t=t/2
    old=len(walls)
    zero=F(0)
    new_walls=[[*w,zero] for w in walls]+[[zero]*len(z)+[F(1)]]
    new_rays=[[*r,zero] for r in rays]
    new_G=[[*g,zero] for g in G]+[[zero]*old+[F(2)]]
    def metric0(a,b):
        return pair(a[:-1],b[:-1])+2*a[-1]*b[-1]
    section=(F,None,metric0,new_walls,new_G,[(*v,old) for v in V],new_rays,norms,actual)
    new_z=[*z,-t]
    assert all(metric0(w,new_z).sign()<0 for w in new_walls)
    fixed=-metric0(new_z,new_z)
    assert fixed.sign()>0 and fixed+2*t*t==-pair(z,z)
    s=Counter()
    # Recompute rather than dropping the added, orthogonal coordinate.
    G0=metric(U["labels"])
    H=tuple((*a,ZERO) for a in G0)+((ZERO,)*len(G0)+(ONE,),)
    P=projection(H,U["visible"],(*U["old"],len(G0)))
    assert P==tuple((*row,ZERO) for row in U["projection"])
    W={**U,"projection":P}
    result=measurements(W,pos,(*R,old),L,new_z,F,section,fixture,s)
    assert expected==result
    return s["exterior_products"]


def measured(fixture):
    stats=Counter()
    for k,U,pos,R,L,z,F,sample in tests(fixture,stats):
        values=measurements(U,pos,R,L,z,F,sample,fixture,stats)
        stats["wedge_products"]+=wedge(U,pos,R,L,z,F,sample,fixture,values)
        # The sum of an interior timelike vector and a vertex ray is still interior.
        r=sample[6][0]
        shifted=[b+v for b,v in zip(z,r,strict=True)]
        measurements(U,pos,R,L,shifted,F,sample,fixture,stats)
        stats["additional_centres"]+=1
    assert stats["represented"]>0 and stats["exterior_products"]==4*stats["represented"]
    return dict(stats)


def symbolic():
    # An elementary projection test, with no chamber interpretation.
    G=((ONE,ZERO,scale(ONE,-1),ZERO),(ZERO,ONE,ZERO,scale(ONE,-1)),
       (scale(ONE,-1),ZERO,ONE,ZERO),(ZERO,scale(ONE,-1),ZERO,ONE))
    assert projection(G,(2,3),(0,1))==((ONE,ZERO),(ZERO,ONE))
    assert without((0,1,2,3),2,3)==(0,1)
    return dict(elementary_checks=2)
