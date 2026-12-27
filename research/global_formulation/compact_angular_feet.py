"""The same reciprocal scale in all projected pairs on a measured edge."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

DESCRIPTION="research/global_formulation/compact_angular_feet.md"


def coefficients(d,L,ell):
    """Scaled negative contact. L is the lost mixed term."""
    return d-L*ell


def blocks(A,D,c,ell,X,Y,ellX,ellY,d,L,H2):
    # X,Y unnormalized, so a congruence scales the last coordinate by H.
    P=d*X-L*ellX+A*ellY
    Q0=d*Y-L*ellY+D*ellX
    def matrix(a,b,w):
        return ((c,a*ell,w),(a*ell,c*a/b,0),(w,0,c*a*H2))
    return matrix(A,D,P),matrix(D,A,Q0)


def measured(fixture):
    F,data,dot,walls,G,V,points,norms,actual=fixture.example()
    zero,one=F(0),F(1)
    z0=[F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"]]
    idx={frozenset(A):p for p,A in enumerate(V)}
    assert len(idx)==len(V)==41
    count=Counter()
    @lru_cache(None)
    def inv(S):
        return fixture.inverse([[G[i][j] for j in S] for i in S],F)
    @lru_cache(None)
    def coeff(S,h):
        return tuple(-sum((x*G[j][h] for x,j in zip(row,S,strict=True) if x!=0 and G[j][h]!=0),zero)
                     for row in inv(S))
    @lru_cache(None)
    def proj(S,h):
        c=[(j,x) for j,x in zip(S,coeff(S,h),strict=True) if x!=0]
        assert all(x.sign()>0 for _,x in c)
        products=[G[h][k]+sum((x*G[j][k] for j,x in c if G[j][k]!=0),zero)
                  for k in range(len(walls))]
        assert products[h].sign()>0
        assert all(a.sign()<=0 for j,a in enumerate(products) if j!=h)
        assert all(products[i]==0 for i in S)
        return c,products
    def centre(z):
        H2=zero
        H=[-dot(z,p) for p in points]
        for i,u in enumerate(H):
            a=u*u/norms[i]
            if (a-H2).sign()>0:
                H2=a
        return [-dot(z,w) for w in walls],-dot(z,z),H2,H
    def check(p,z,full):
        f,delta,H2,H=centre(z)
        hp=H[p]
        if not full:
            assert hp*hp==H2*norms[p]
        assert delta.sign()>0 and all(x.sign()>0 for x in f)
        @lru_cache(None)
        def power(S):
            a=[f[i] for i in S]
            return fixture.bilinear(a,inv(S),a) if S else zero
        @lru_cache(None)
        def cap(S,h):
            terms,P=proj(S,h)
            X=f[h]+sum((x*f[j] for j,x in terms),zero)
            return X,P
        I=tuple(sorted(V[p]))
        C=inv(I)
        for j,i in enumerate(I):
            K=tuple(k for k in I if k!=i)
            q,=[x for A,x in idx.items() if x!=p and set(K)<=A]
            h,=set(V[q])-set(K)
            YK,PK=cap(K,h)
            d=one/C[j][j]
            ell=-one/sum((x*G[k][h] for k,x in zip(I,C[j],strict=True)),zero)
            k0=-dot(points[p],walls[h])
            assert ell.sign()>0 and k0.sign()>0
            assert d==ell*(-PK[i])
            t2=ell*ell*k0*k0/norms[p]
            assert t2+ell*ell*PK[h]==d
            assert t2==d*(one-norms[p]*norms[q]/(dot(points[p],points[q])*dot(points[p],points[q])))
            tm=ell*k0*hp/norms[p]
            assert ell*YK==tm-d*sum((x*f[k] for x,k in zip(C[j],I,strict=True)),zero)
            count["orientations"]+=1
            dotpair=(G[i][h]*G[i][h]-G[i][i]*G[h][h]).sign()>0
            count["dotted"]+=int(dotpair)
            sizes=range(8) if full else (0,2,5,7)
            for size in sizes:
                for B in combinations(K,size):
                    X,PA=cap(B,i)
                    Y,PB=cap(B,h)
                    A,D=PA[i],PB[h]
                    L=PB[i]-PK[i]
                    assert L.sign()>=0 and PA[h]==PB[i]
                    c=coefficients(d,L,ell)
                    assert c==-ell*PA[h] and c.sign()>=0
                    diff=c*c-ell*ell*A*D
                    assert diff.sign()!=0
                    count["sets"]+=1
                    if diff.sign()<0:
                        assert not dotpair
                        count["spherical"]+=1
                        # Schur complement after eliminating B and then i,h.
                        extra=D*ell*ell*X*X+2*c*ell*X*Y+A*ell*ell*Y*Y
                        assert ((H2-delta-power(B))*(-diff)-extra).sign()>=0
                        J=tuple(sorted(B+(i,h)))
                        assert (power(J)-power(B))*(-diff)==extra
                        continue
                    count["hyperbolic"]+=1
                    if L.sign()>0:
                        count["nonconstant"]+=1
                    matrices=blocks(A,D,c,ell,X,Y,ell*X,ell*Y,d,L,H2)
                    for (a,b,l,r,x,y,S,T,M) in ((A,D,i,h,X,Y,PA,PB,matrices[0]),
                                                (D,A,h,i,Y,X,PB,PA,matrices[1])):
                        weight=a*ell
                        w=c*x+weight*y
                        assert M[0][2]==w and w.sign()>0
                        # All original walls, including the two sources.
                        for k in range(len(walls)):
                            v=c*S[k]+weight*T[k]
                            if k==l or k in B:
                                assert v==0
                            elif k==r:
                                assert v==-diff/ell
                            else:
                                assert v.sign()<=0
                        # Both matrix Schur complements with exact positive pivots.
                        assert M[1][1].sign()>0 and M[2][2].sign()>0
                        p0=M[0][0]-M[0][1]*M[1][0]/M[1][1]-M[0][2]*M[2][0]/M[2][2]
                        assert p0.sign()>=0 and p0*c*a*H2==a*diff*H2-w*w
                        if size==7:
                            endpoint=p if l==i else q
                            assert w*w*norms[endpoint]==a*diff*H[endpoint]*H[endpoint]
                        count["feet"]+=1
        if p%10==0 or not full:
            print("oriented pairs",p,dict(count),flush=True)
    for p in range(41):
        check(p,z0,True)
    assert count["orientations"]==328 and count["sets"]==328*128
    base=dict(count)
    for p,(_,z,_,_) in sorted(actual.items()):
        check(p,z,False)
    assert count["feet"]==2*count["hyperbolic"] and count["sets"]==count["hyperbolic"]+count["spherical"]
    assert min(count[k] for k in ("dotted","nonconstant","spherical","hyperbolic"))>0
    print("all retaining sets and farthest-centre regressions",dict(count),flush=True)
    return dict(complete=base,with_extra_centres=dict(count),farthest_vertices=len(actual))
