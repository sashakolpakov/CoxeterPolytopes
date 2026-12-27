"""Perspective supports for the exact central angle of any nonobtuse corner."""
from fractions import Fraction as Q
from functools import lru_cache
from math import sqrt,comb
from itertools import combinations
from . import compact_angular_dual as cert,compact_angular_model as am,compact_distances as base
from .compact_distances import O,Z,root,HALF,Row
from .compact_angular_model import down,up,join
DESCRIPTION="research/global_formulation/compact_angular_perspective.md"


@lru_cache(None)
def support(k,r,s):
    """Lower intercept and upper magnitudes of the two negative slopes."""
    assert 0<=k<1 and r>0 and s>0
    r,s=Q(r),Q(s)
    x,y=r*r,s*s
    w=1-k*k+x+y+2*k*r*s
    l,u=root(w),root(w,True)
    d=k-r*s
    y0=cert.floor(d/(u if d>=0 else l))
    low=cert.PI0/4+cert.atan(y0)[0]/2
    p=(s/r+k)/(4*(1+x))
    q=(r/s+k)/(4*(1+y))
    return cert.floor(low+(p*x+q*y)/u),cert.ceil(p/l),cert.ceil(q/l)


@lru_cache(None)
def pi_units(k,r,s):
    a,p,q=support(k,r,s)
    assert a>=0
    return down(a/cert.PI1),up(p/cert.PI0),up(q/cert.PI0)


def rounded(t,grid=1000):
    return Q(max(1,round(float(t)*grid)),grid)


@lru_cache(None)
def sample(T,num,den):
    """Admissible support points suggested by positive incident heights."""
    C,_=cert.Cpair(T)
    I=range(T[1])
    w=[1/sqrt(C[i][i]) for i in I]
    y=[sum(float(a)*b for a,b in zip(row,w,strict=True)) for row in C]
    coef=float(num)/den/sum(a*b for a,b in zip(w,y,strict=True))
    return tuple(coef*y[i]**2/float(C[i][i]) for i in I)


@lru_cache(None)
def anchor(T,i,j,num,den):
    R=sample(T,num,den)
    k=float(cert.data_at(T)[2][i][j])
    xi,xj=sqrt(R[i]),sqrt(R[j])
    z=max(1-(R[i]+R[j]-2*k*xi*xj)/(1-k*k),1e-7)
    return tuple(rounded(sqrt(max((1-R[h])/z-1,0.))) for h in (i,j))


def perspective_edge(p,label,z,x,y,k,r,s):
    a,b,c=pi_units(k,r,s)
    return p.V["half_angle_"+label]-a*z+b*x+c*y


@lru_cache(None)
def spectral(T,I):
    """Bounds for a sum of squared dual heights, relative to one component energy."""
    if not I:
        return Z,Z
    if T==am.BIG:
        k=down((1+base.root(5))/4)
        return (down(1+k*k) if len(I)==2 else down(k*k)),Q(len(I))
    v,V,_,K,_=cert.data_at(T)
    C,U=cert.Cpair(T)
    J=range(T[1])
    lower=min(down(sum((v[h][i]*v[h][j] for h in I),Z)/U[i][j]) for i in J for j in J)
    w=[O]*len(I)
    for _ in range(8):
        a=[sum((K[i][j]*x for j,x in zip(I,w,strict=True)),Z) for i in I]
        ratio=max(y/x for x,y in zip(w,a,strict=True))
        norm=max(a)
        w=[up(y/norm) for y in a]
    return lower,min(Q(len(I)),up(ratio))


def refine(p):
    p.registry="shared_spectra"
    for (c,T),(m,e) in p.pop.items():
        all_nodes=tuple(range(T[1]))
        for h in (-1,*sorted(am.freq(T))):
            I=tuple(i for i in all_nodes if h<0 or am.degrees(T)[i]==h)
            if h>=0 and I==all_nodes:
                continue
            lo,hi=spectral(T,I)
            q=am.linear_sum(p.V[join("axis",c,T,i)] for i in I)
            p.ge(join("spectrum_upper",c,T,h+1),hi*e-q)
            p.ge(join("spectrum_lower",c,T,h+1),q-lo*e)
        if T==am.BIG:
            k0=down((O+base.root(5))/4)
        else:
            K=cert.data_at(T)[2]
        for i,j in combinations(all_nodes,2):
            k=k0 if T==am.BIG else K[i][j]
            tag=join("in",c,T,i,j)
            z=p.V["projection_"+tag]
            b=m-z-p.V[join("axis",c,T,i)]
            d=m-z-p.V[join("axis",c,T,j)]
            candidates={(Q(1,50),Q(1,50)),(HALF,HALF),(O,O),(Q(2),Q(2))}
            if T!=am.BIG:
                candidates.update(anchor(T,i,j,num,8) for num in (2,5,7,8))
            for r,s in sorted(candidates):
                p.ge(join("angle_exact",tag,r.numerator,r.denominator,s.numerator,s.denominator),
                     perspective_edge(p,tag,z,b,d,k,r,s))
    for c,types in p.classes.items():
        if c<2:
            continue
        for a in range(4):
            for b in range(4):
                name=join("exposure",c,a,b)
                if name not in p.V:
                    continue
                low=[]
                high=[]
                for T in types:
                    I=tuple(i for i in range(T[1]) if am.degrees(T)[i]==a)
                    if not I:
                        continue
                    l,h=spectral(T,I)
                    for U in types:
                        if (c,T,U) in p.mark and am.freq(U)[b]:
                            y=am.freq(U)[b]*p.mark[c,T,U]
                            low.append(l*y)
                            high.append(h*y)
                p.ge("spectrum_lower_"+name,p.V[name]-am.linear_sum(low))
                p.ge("spectrum_upper_"+name,am.linear_sum(high)-p.V[name])
                if a>b:
                    continue
                t=join("out",c,a,b)
                z=p.V["projection_"+t]
                w=HALF if a==b else O
                # Orthogonality makes e_1-z=X_j^2 and e_2-z=X_i^2.
                x=w*p.V[join("exposure",c,b,a)]
                y=w*p.V[name]
                for r,s in ((Q(i,16),Q(j,16)) for i in (1,4,8,12,20,40) for j in (1,4,8,12,20,40)
                              if a!=b or i==j):
                    p.ge(join("angle_exact",t,r.numerator,r.denominator,s.numerator,s.denominator),
                         perspective_edge(p,t,z,x,y,Z,r,s))


from . import compact_angular_length as length,compact_angular_groups as group,compact_angular_walks as walks
BIG=am.BIG


def make(n,mode):
    """Retain groups in the unrestricted scope and the full parent LP in flag scope."""
    if n in (4,11,12):
        p=am.compile_model(n,True,mode)
        walks.add_count(p)
    else:
        assert n in (8,9,10)
        p=group.compile_model(n,mode)
    refine(p)
    length.add(p)
    return p


def finish(p):
    if p.light:
        P,obj=p.finish()
    else:
        P,obj=group.export(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+(2 if p.light else 3))
    return P,obj


def default_check(p,F,d,total):
    length.fill(p,d,F)
    return am.realize(p,F,d,total)


def regular_control(F):
    """Uniform local data of a regular compact right-angled four-cell with pentagons."""
    n=4
    p=make(n,2)
    A=("A",1)
    x=F(-2,1)  # common squared edge height when H=1
    assert (1-n*x).sign()>0 and 1-2*x==F(5,-2)
    from collections import defaultdict
    d=defaultdict(lambda:F(0),total=F(1),slack=1-n*x)
    d[join("population",n)]=F(1)
    d[join("copies",n,A)]=F(n)
    d[join("energy",n,A)]=n*x
    d[join("wall",n,A,0,0)]=n*x
    d[join("axis",n,A,0)]=n*x
    d[join("pair",n,A,A)]=F(n*(n-1))
    d[join("charge",n,A,A)]=n*(n-1)*x
    d[join("exposure",n,0,0)]=n*(n-1)*x
    d[join("dot","out",n,0,0)]=n*(n-1)*x
    d[join("projection","out",n,0,0)]=comb(n,2)*(1-2*x)
    return default_check(p,F,d,F(1))



def measurements(fixture):
    from collections import Counter,defaultdict
    from math import comb
    from .compact_all_vertices import bracket
    from .compact_angular_model import near_heavy,match_components,realize,degrees
    from .compact_distances import code
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    f=[-dot(z,y) for y in walls]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    n=8
    program=make(n,2)
    all_types=sorted(set(t for v in program.classes.values() for t in v))
    total=sum(H,F(0))
    d=defaultdict(lambda:F(0))
    d["total"]=total
    d["slack"]=len(V)*delta
    polygons=defaultdict(list)
    hist=Counter()
    def heavy(i,j):
        return (G[i][j]+1).sign()<0 and (G[i][j]+2).sign()>0
    for p,I in enumerate(V):
        J=set(I)
        chosen=match_components(I,G,all_types)
        c=len(chosen)
        m=H[p]
        d[join("population",c)]+=m
        energy=[]
        axes={}
        for a,(T,L) in enumerate(chosen):
            hist[code(T)]+=1
            assert T in program.classes[c]
            C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
            q=[sum((C[i][j]*f[b] for j,b in enumerate(L)),F(0)) for i in range(len(L))]
            e=sum((u*f[y] for u,y in zip(q,L,strict=True)),F(0))/2
            energy.append(e)
            d[join("copies",c,T)]+=m
            d[join("energy",c,T)]+=e
            for i,s in enumerate(L):
                if T!=BIG:
                    for j in range(i,len(L)):
                        d[join("wall",c,T,i,j)]+=f[s]*f[L[j]]/2
                x=q[i]*q[i]/(2*C[i][i])
                d[join("axis",c,T,i)]+=x
                B,=[set(B) for B in V if B!=I and J-{s}<=set(B)]
                h,=B-J
                if heavy(h,s):
                    d[join("heavy_exchange",c,T,i)]+=m-x
                axes[s]=(a,T,i,x,degrees(T)[i])
        assert sum(energy,F(0))+delta==m
        for i,(T,L) in enumerate(chosen):
            for j,(U,M) in enumerate(chosen):
                if i==j:
                    continue
                D,E=sorted((T,U))
                if T<=U:
                    d[join("pair",c,D,E)]+=m
                d[join("charge",c,T,U)]+=energy[i]
        for s,t in combinations(sorted(J),2):
            a,T,i,x,h=axes[s]
            b,U,j,y,k=axes[t]
            if a==b:
                A=fixture.inverse([[G[u][v]/2 for v in I] for u in I],F)
                u,v=I.index(s),I.index(t)
                ux=sum((A[u][l]*f[o] for l,o in enumerate(I)),F(0))
                vy=sum((A[v][l]*f[o] for l,o in enumerate(I)),F(0))
                P=(x+y-ux*vy*A[u][v]/(A[u][u]*A[v][v]))/(1-A[u][v]*A[u][v]/(A[u][u]*A[v][v]))
                key=join("in",c,T,min(i,j),max(i,j))
                e=G[s][t].sign()<0
            else:
                e=False
                P=x+y
                d[join("exposure",c,h,k)]+=x
                d[join("exposure",c,k,h)]+=y
                key=join("out",c,min(h,k),max(h,k))
                # A lower square-root bracket retains the 2x2 Gram test.
                d[join("dot",key)]+=F((2 if h==k else 1)*bracket(x*y,True,1<<65)[0])
            S=tuple(sorted(J-{s,t}))
            r=len(S)-sum(G[i][j].sign()<0 for i,j in combinations(S,2))
            assert r==c+h+k-2-int(e)
            W=m-P
            assert W.sign()>0
            if a!=b and (near_heavy(T,i,i) or near_heavy(U,j,j)):
                d[join("cross_visible",key)]+=W
            d[join("projection",key)]+=W
            polygons[S].append((r,W,e))
    seen=Counter()
    for S,corner in polygons.items():
        r,W,_=corner[0]
        assert all(r==k and W==v for k,v,e in corner)
        m=len(corner)
        seen[m]+=1
        if m==3:
            d[join("triangles",r)]+=W
        if m==4:
            d[join("quadrilaterals",r)]+=W
            if not any(e for k,v,e in corner):
                d[join("silent",r)]+=W
    assert seen=={3:132,4:168,5:16}
    stats=group.measured_groups(fixture,F,V,G,f,H,delta,d)
    return program,F,d,total,dict(groups=stats,components=dict(hist),incidences=sum(m*w for m,w in seen.items()))


def measured_control(fixture):
    p,F,d,total,stats=measurements(fixture)
    stats.update(measured8=default_check(p,F,d,total),regular4=regular_control(F))
    return stats
