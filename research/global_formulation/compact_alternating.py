"""Test the alternating quadrilateral rows without imposing a model of a realization."""
from itertools import combinations
from collections import Counter,defaultdict

DESCRIPTION="research/global_formulation/compact_alternating.md"


def check(fixture):
    from .compact_all_vertices import path_lengths
    F,_,_,walls,G,V,*_=fixture.example()
    def adjacent(a,b):
        return G[a][b].sign()<0
    def heavy(a,b):
        return (G[a][b]+1).sign()<0 and (G[a][b]+2).sign()>0
    n=len(V[0])
    polygons=defaultdict(list)
    meta={}
    for p,I in enumerate(V):
        dist=path_lengths(I,G)
        c=n-sum(adjacent(a,b) for a,b in combinations(I,2))
        u=[min((min(dist[i][j],dist[i][k]) for j,k in combinations(range(n),2)
               if heavy(I[j],I[k])),default=n+1) for i in range(n)]
        for i,j in combinations(range(n),2):
            S=tuple(sorted(set(I)-{I[i],I[j]}))
            e=int(adjacent(I[i],I[j]))
            pair=tuple(sorted((I[i],I[j])))
            g=int(min(u[i],u[j])<=3)
            meta[S,p]=(c,e,pair,g,dist[i][j])
            polygons[S].append(p)
    checks=Counter()
    seen=Counter()
    for S,inc in polygons.items():
        t=len(S)-sum(adjacent(a,b) for a,b in combinations(S,2))
        corners={p:meta[S,p] for p in inc}
        arc=defaultdict(list)
        for p,(c,e,pair,g,d) in corners.items():
            for a in pair:
                arc[a].append(p)
        assert len(arc)==len(inc) and min(map(len,arc.values()))==max(map(len,arc.values()))==2
        by={}
        for p,(c,e,pair,g,d) in corners.items():
            b=sum(adjacent(a,s) for s in S for a in pair)
            l=t+1-b
            assert l==c-1+e>=0
            ex=[]
            for a in pair:
                q,=set(arc[a])-{p}
                x,=set(V[p])-set(V[q])
                y,=set(V[q])-set(V[p])
                assert x in pair and x!=a
                ex.append(int(heavy(x,y)))
            by[p]=(l,int(l>0),e,g,max(ex),max(g,*ex),int(c>1),d)
        m=len(inc)
        e,d,g,h,b,z=(sum(k[j] for k in by.values()) for j in (2,1,3,4,5,6))
        w=sum(max(k[1],2*k[5]) for k in by.values())
        assert 2*m+w>=10
        checks[(m,e,d,b)]+=1
        seen["corners"]+=m
        if m==3:
            assert b>=2
            seen["triangle"]+=1
            seen["triangle_h"]+=g<2
        if m!=4:
            continue
        seen["quad"]+=1
        assert not d or d>=2
        if not e:
            assert b>=2
            seen["quad_without_ambient_bond"]+=1
            seen["quad_h"]+=g<2
        if e==1:
            seen["single_bond"]+=1
            assert z
        for p,entry in by.items():
            x,y=corners[p][2]
            q,=set(arc[x])-{p}
            r,=set(arc[y])-{p}
            s,=set(inc)-{p,q,r}
            assert by[p][0]+by[s][0]==by[q][0]+by[r][0]
            if entry[2] and e==1:
                assert by[q][6] or by[r][6]
            seen["oriented_checks"]+=1
        assert sum(max(k[1],k[5]) for k in by.values())>=2
    assert sum(checks.values())==316
    return dict(checks=dict(seen),histogram=dict(checks))

def observe():
    """Fixed weight diagnostics of the half angular sum at explicit cone boundary points."""
    from . import compact_distances as cd, data
    from math import pi,atan2,sqrt
    out={}
    for n in (8,9,10,11,12):
        for D in data.finite_types():
            if D[1]!=n:
                continue
            C=[[float(x) for x in row] for row in cd.inverse(D)]
            g=data.graph(*D)
            t=[sqrt(C[i][i]) for i in range(n)]
            K=[[a/t[i]/t[j] for j,a in enumerate(row)] for i,row in enumerate(C)]
            test={"constant":[1.]*n,"dual":[1/v for v in t],"ends":[float(len(x)==1) for x in g]}
            for i in range(n):
                test["single"+str(i)]=[float(i==j) for j in range(n)]
            rows={}
            for name,f in test.items():
                X=[sum(a*y for a,y in zip(row,f,strict=True)) for row in C]
                s=sqrt(sum(a*b for a,b in zip(f,X)))
                X=[x/(s*u) for x,u in zip(X,t,strict=True)]
                q=Counter()
                for i,j in combinations(range(n),2):
                    x,y,k=X[i],X[j],K[i][j]
                    m=1+(j in g[i])/2
                    z=1-(x*x+y*y-2*k*x*y)/(1-k*k)
                    v=(1-k-(x-y)**2)/(1+k)
                    assert z>-2e-8 and v>-2e-8
                    z=max(z,0.)
                    v=max(v,0.)
                    lo=atan2(sqrt(z),sqrt(v))
                    ang=atan2(sqrt((1-k*k)*z),x*y-k)/2
                    if z>1e-9:
                        assert lo<=ang+1e-7
                    for kind,theta in (("direct",ang),("square",lo)):
                        for a in (.5,.75,1.,1.25,1.5,2.):
                            w=a**(len(g[i])+len(g[j])-2-int(j in g[i]))
                            q[f"{kind}_{a}"]+=w*z*(theta-m*pi/5)
                rows[name]=dict(q)
            out[cd.code(D)]=rows
    return out
