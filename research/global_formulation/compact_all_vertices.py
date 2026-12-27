"""Checks of the all-vertex identities on a measured chamber, in Q(sqrt(5))."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations
from .compact_distances import O,Z,root

DESCRIPTION="research/global_formulation/compact_all_vertices.md"


def bracket(x,radical=False,scale=1<<46):
    assert x.sign()>=0
    if not x.sign():
        return Z,Z
    t=x*(scale**(1+int(radical)))
    def test(i):
        return (t-(i*i if radical else i)).sign()
    a,b=0,scale
    while test(b)>0:
        b*=2
    while b>a+1:
        m=(a+b)//2
        if test(m)>=0:
            a=m
        else:
            b=m
    if test(b)==0:
        a=b
    if test(a)==0:
        return Q(a,scale),Q(a,scale)
    return Q(a,scale),Q(b,scale)


def path_lengths(V,G):
    n=len(V)
    d=[[0 if i==j else 1 if G[a][b].sign() else n+1 for j,b in enumerate(V)] for i,a in enumerate(V)]
    for h in range(n):
        for i in range(n):
            for j in range(n):
                d[i][j]=min(d[i][j],d[i][h]+d[h][j])
    return d


def controls(fixture):
    F,_,dot,walls,gram,vertices,rays,norms,chosen=fixture.example()
    n=8
    I=range(n)
    # Use distinct strict centres and keep their numerators unnormalized.
    points=[chosen[k][1] for k in sorted(chosen)]
    if points[0]==points[-1]:
        points=points[:1]
    points.extend([[500*a/u[0]+b/points[0][0] for a,b in zip(u,points[0],strict=True)]
                   for u in (rays[0],rays[32],rays[33])])
    polygons=defaultdict(list)
    edges=defaultdict(list)
    inv={}
    def C(S):
        if S not in inv:
            inv[S]=fixture.inverse([[gram[a][b]/2 for b in S] for a in S],F)
        return inv[S]
    def leave(V,*idx):
        return tuple(sorted(set(V).difference(V[i] for i in idx)))
    corners={}
    for p,V in enumerate(vertices):
        B=C(V)
        d=path_lengths(V,gram)
        for i in I:
            edges[leave(V,i)].append((p,i))
        for i,j in combinations(I,2):
            S=leave(V,i,j)
            A=B[i][j]*B[i][j]/(B[i][i]*B[j][j])
            assert A.sign()>=0 and (A-1).sign()<0
            assert bool(A.sign())==(d[i][j]<n)
            k,K=bracket(A,True)
            assert K<1
            polygons[S].append((p,i,j))
            corners[p,i,j]=(k,K,d[i][j],A)
    assert len(edges)==164 and len(polygons)==316
    assert all(len(u)==2 for u in edges.values())
    lengths=Counter()
    shape=Counter()
    for S,inc in polygons.items():
        m=len(inc)
        shape[m]+=1
        assert m>=3
        d=sorted(corners[key][2] for key in inc)
        if m==3:
            assert d[1]<=3 and d[0]+d[1]<=5
        if m==4:
            assert d[0]<=7
        lengths[(m,d[0],d[1])]+=1
    reports=[]
    for z in points:
        delta=-dot(z,z)
        f=[-dot(z,a) for a in walls]
        assert delta.sign()>0 and all(a.sign()>0 for a in f)
        H=[-dot(z,r) for r in rays]
        h=[a*a/b for a,b in zip(H,norms,strict=True)]
        memo={}
        def projection(S):
            if S not in memo:
                D=C(S)
                memo[S]=delta+sum((f[a]*f[b]*D[i][j]/2
                             for i,a in enumerate(S) for j,b in enumerate(S) if D[i][j].sign()),F(0))
            return memo[S]
        X={}
        components=Counter()
        mass=F(0)
        angle_cross=F(0)
        released=F(0)
        axis=F(0)
        old=F(0)
        for p,V in enumerate(vertices):
            G=C(V)
            assert h[p]==projection(V)
            mass+=h[p]
            a=[sum((g*f[b] for g,b in zip(row,V,strict=True)),F(0)) for row in G]
            for i in I:
                X[p,i]=a[i]*a[i]/(G[i][i]*2)
                assert h[p]-X[p,i]==projection(leave(V,i))
                r=sum(j.sign()!=0 for j in G[i])
                components[r]+=1
                axis+=(n-r)*X[p,i]
                old+=a[i]*f[V[i]]/2
            for i,j in combinations(I,2):
                b=(a[i]*a[i]*G[j][j]+a[j]*a[j]*G[i][i]-2*a[i]*a[j]*G[i][j])
                den=2*(G[i][i]*G[j][j]-G[i][j]*G[i][j])
                q=b/den
                assert h[p]-q==projection(leave(V,i,j))
                released+=q
                if not G[i][j].sign():
                    assert q==X[p,i]+X[p,j]
                    angle_cross+=q
        assert old==mass-delta*len(vertices) and axis==angle_cross
        for S,ends in edges.items():
            (p,i),(q,j)=ends
            a,b=norms[p],norms[q]
            g=-dot(rays[p],rays[q])
            assert (g*g-a*b).sign()>0
            for v,t,u,D in ((p,i,q,a),(q,j,p,b)):
                r=g*H[v]-D*H[u]
                assert r.sign()>0 and r*r==X[v,t]*D*(g*g-a*b)
            assert h[p]-X[p,i]==h[q]-X[q,j]==projection(S)
            # The sign of the sum of the two oriented square defects.
            # x + y >= (D-1)/(D+1) * (h + j) with D=cosh(length).
            R=projection(S)
            assert ((h[p]+h[q]-R)*(h[p]+h[q]-R)*a*b-R*R*g*g).sign()>=0
        minima=defaultdict(lambda:Q(1<<128))
        lower=F(0)
        total=F(0)
        for S,inc in polygons.items():
            m=len(inc)
            t=min(m,5)
            coeff={3:F(Q(1,3)),4:F(1),5:F(1,Q(2,5))}[t]
            Z2=projection(S)
            s1=F(0)
            s2=F(0)
            s3=F(0)
            total+=m*Z2
            lower+=m*coeff*Z2
            for p,i,j in inc:
                k,K,d,A=corners[p,i,j]
                s1+=h[p]*((1-K)/(1+K))
                s2+=(2*h[p]-X[p,i]-X[p,j])*(1/(1+K))
                V=bracket(X[p,i]*X[p,j],True)[0]
                sq=X[p,i]+X[p,j]-2*V
                assert sq.sign()>=0 and (h[p]*(1-K)-sq).sign()>0
                s3+=(h[p]*(1-K)-sq)*(1/(1+K))
            assert (s1-s3).sign()>=0
            for j,b in enumerate((s1-m*coeff*Z2,s2-m*(1+coeff)*Z2,s3-m*coeff*Z2)):
                assert b.sign()>=0
                minima[t,j]=min(minima[t,j],bracket(b/(m*Z2))[0])
        assert total+released==mass*(n*(n-1)//2)
        exchanges=exchange_controls(F,vertices,gram,C,projection,f)
        reports.append(dict(exchanges=exchanges,energy=bracket(old/mass),
                        cross_projection=bracket(angle_cross/mass),
                        lower=bracket(lower/mass),minimum_slack=dict(minima),
                        occurrences_by_rank=dict(components)))
    return dict(vertices=len(vertices),edges=len(edges),polygons=dict(shape),
                centres=len(reports),checks=reports,path_histogram=dict(lengths))


def exchange_controls(F,vertices,gram,C,projection,f):
    """One complete maximum per rank, and every side on every tie."""
    n=len(vertices[0])
    cells=[set() for _ in range(n+1)]
    for V in vertices:
        for r in range(n+1):
            cells[r].update(combinations(sorted(V),r))
    M=[]
    counts=Counter()
    observed=[]
    for r,level in enumerate(cells):
        A=F(0)
        for S in sorted(level):
            q=projection(S)
            if (q-A).sign()>0:
                A=q
        M.append(A)
        assert r==0 or (A-M[-2]).sign()>0
    for r in range(1,n):
        count=0
        for S in sorted(cells[r]):
            if projection(S)!=M[r]:
                continue
            count+=1
            L=set(S)
            B=C(S)
            I=range(r)
            x=[sum((a*f[j] for j,a in zip(S,row,strict=True)),F(0)) for row in B]
            walls=set().union(*(set(v)-L for v in vertices if L.issubset(v)))
            assert len(walls)>=n-r+1
            for c in sorted(walls):
                b=[-gram[i][c]/2 for i in S]
                h=[sum((v*t for v,t in zip(row,b,strict=True)),F(0)) for row in B]
                k2=1-sum((t*v for t,v in zip(h,b,strict=True)),F(0))
                a=f[c]+sum((h[j]*f[i] for j,i in enumerate(S)),F(0))
                assert k2.sign()>0 and a.sign()>0 and f[c].sign()>0
                # Heights omit the same sqrt(2) in the H8 raw wall coordinates.
                g=projection(tuple(sorted([*S,c])))
                assert a*a==2*k2*(g-M[r]) and (M[r+1]-g).sign()>=0
                for j,d in enumerate(S):
                    y=k2*x[j]+h[j]*a
                    D=B[j][j]*k2+h[j]*h[j]
                    assert y.sign()>0 and (y*y-D*a*a).sign()>=0
                    T=tuple(sorted((L-{d})|{c}))
                    assert (M[r]-projection(T)).sign()>=0
                    assert y*y==2*k2*D*(g-projection(T))
                J=[j for j,v in enumerate(b) if v.sign()]
                assert len(J)<=2
                counts[r,len(J)]+=1
                if not J:
                    assert f[c]==a
                elif len(J)==1:
                    assert (3*f[c]-2*a).sign()<=0
                else:
                    assert (2*a-f[c]).sign()>0 and ((2*a-f[c])*(2*a-f[c])-3*a*a).sign()>=0
        observed.append(count)
    return dict(faces_by_rank=list(map(len,cells)),maximizers=observed,side_uses=dict(counts),
                normalized_maxima=[bracket(u/M[n]) for u in M])


def trials():
    """Evaluate explicit test vectors. No extremality or geometric existence assertion."""
    from math import atan,pi,sqrt,acos
    from . import compact_distances as cd
    from . import data
    out={}
    for n in (9,10,11,12):
        for D in data.finite_types():
            if D[1]!=n:
                continue
            C=[[float(k) for k in row] for row in cd.inverse(D)]
            u=[sqrt(C[i][i]) for i in range(n)]
            K=[[v/(u[i]*u[j]) for j,v in enumerate(row)] for i,row in enumerate(C)]
            graph=data.graph(*D)
            domain={"all":[1.]*n,"dual":[1/t for t in u]}
            for i in range(n):
                domain["single"+str(i)]=[float(i==j) for j in range(n)]
            g={}
            for name,f in domain.items():
                a=[sum(v*x for v,x in zip(row,f,strict=True)) for row in C]
                norm=sqrt(sum(x*y for x,y in zip(a,f,strict=True)))
                X=[v/d/norm for v,d in zip(a,u,strict=True)]
                # Test the formal unit-energy boundary of the quadratic cone.
                stats=Counter()
                for i,j in combinations(range(n),2):
                    k=K[i][j]
                    x,y=X[i],X[j]
                    z=1-(x*x+y*y-2*k*x*y)/(1-k*k)
                    assert -1e-8<z<1+1e-8
                    z=max(0.,min(1.,z))
                    q=1 if j in graph[i] else 0
                    r=sqrt((1+k)/(1-k))
                    c=2/sqrt(5)
                    A=atan(r*sqrt(z))
                    stats["tangent_4"]+=z*(A-pi/4)
                    stats["tangent_5"]+=z*(A-pi/5)
                    stats["tangent_flag"]+=z*(A-(1+q)*pi/5)
                    stats["jensen_4"]+=z-1/(r*r)
                    stats["jensen_5"]+=(1+c)*z-1/(r*r)
                    stats["jensen_flag"]+=(1+c-4*c*q)*z-1/(r*r)
                    stats["asymmetric_flag"]+=(1+c-4*c*q)*z-(1-k-(x-y)**2)/(1+k)
                    stats["split"]+=2*z*(A-(1+q)*pi/5)
                    if max(x,y)<1-1e-9:
                        d=(x*y-k)/sqrt((1-x*x)*(1-y*y))
                        exact=acos(min(1.,max(-1.,d)))
                        stats["exact_angle"]+=z*(exact-2*(1+q)*pi/5)
                        stats["unweighted"]+=exact-2*(1+q)*pi/5
                        assert exact>=2*A-1e-7
                        top=1-k-(x-y)**2
                        assert top>=-1e-7
                        if top>1e-8:
                            improved=2*atan(sqrt((1+k)*z/top))
                            assert exact>=improved-1e-7
                            stats["angle_improved"]+=z*(improved-2*(1+q)*pi/5)
                g[name]=dict(stats)
            out[cd.code(D)]=g
    return out
