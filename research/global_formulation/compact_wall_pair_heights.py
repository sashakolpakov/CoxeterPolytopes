"""A height cost for two opposites using their actual contact, with continuous disjoint range."""
from fractions import Fraction as Q
from itertools import combinations

from . import conic
from .compact_distances import Z,O,Row,correlations,up,root
from .compact_wall_flow import components

DESCRIPTION="research/global_formulation/compact_wall_pair_heights.md"
H=Q(11,20)
DELTA=Q(3,10)
S=Q(13,20)


def constants():
    """Only rational sufficient inequalities enter the choice of rows."""
    assert S**2>=Q(8,19) and 2*H-DELTA==Q(4,5)
    assert (2*H-DELTA)**2>=max(Q(49,80),Q(12,19),2-root(2))
    table=[]
    for u in map(Q,("0.7","0.75","0.8","0.85","0.9","0.95","1")):
        assert S<u<=2*S and S*u<=1
        a=Q((Q(4,5)*DELTA*u/(1-u*u+Q(1,20))*64)//1,64)
        while a:
            b=up(a*(1-S*S)/(2*(u-S)**2))
            if 4*(b+a/2)*(DELTA*u-a*(1-u*u))>=(a*u+DELTA)**2+(a*u)**2:
                assert 2*b*(u-S)**2>=a*(1-S*S)
                table.append((a,b,u))
                break
            a-=Q(1,64)
    assert len(table)==7
    return table


def slack(m,M,delta,deficit,sum_r,sum_r2,abc):
    a,b,u=abc
    return M*deficit+b*(sum_r2-2*M*u*sum_r+2*(M*u)**2*m)-a*delta


def add(p,records,reference):
    V=p.V
    choices=constants()
    types={D for name in records for D,_ in components(name)}
    gap=1-sum((V["flow_"+name.replace(":","_")+"_mass"] for name in records),Row())
    rows=0
    adjusted=0
    assert conic.value(gap,reference)==1
    for D in sorted(types):
        r=int(D[1:])
        if r<2:
            continue
        L,U=correlations((D[0],r))
        m=V["N_"+D]
        for i,j in combinations(range(r),2):
            tag=f"{D}_{i}_{j}"
            M=up(root(1-L[i][j],True))
            assert M>0 and M*M>=1-L[i][j]
            delta=V["time_product_"+tag]-U[i][j]*m-V["normal_product_"+tag]
            z,r1,r2=Row(),Row(),Row()
            for h,k in ((i,j),(j,i)):
                key=f"{D}_{h}"
                delta-=V[f"transverse_{key}_{k}"]
                z+=H*V["wall_scale_"+key]-V["T_"+key]+V["X_"+key]+V["centre_transverse_"+key]
                r1+=m-2*V["Y_"+key]
                r2+=m-V[f"time_product_{key}_{h}"]
            for a,choice in enumerate(choices):
                row=slack(m,M,delta,z,r1,r2,choice)
                adjust=min(Z,conic.value(row,reference))
                if adjust:
                    adjusted+=1
                    row-=adjust*gap
                p.ge(f"wall_pair_height_{tag}_{a}",row)
                rows+=1
    return dict(choices=choices,rows=rows,adjusted=adjusted)


def controls(fixture):
    """Compute both closing normals directly at the 41 measured vertices."""
    field,_,dot,walls,G,vertices,rays,norms,star=fixture.radius(fixture.example())
    scales=1<<60
    def lower(x):
        assert x.sign()>=0
        lo=0
        hi=scales
        while (x*scales**2-hi**2).sign()>0:
            hi*=2
        while hi>lo+1:
            y=(lo+hi)//2
            if (x*scales**2-y*y).sign()>=0:
                lo=y
            else:
                hi=y
        return Q(lo,scales)
    data={}
    I=range(8)
    for a,V in enumerate(vertices):
        C=fixture.inverse([[G[b][d]/2 for b in V] for d in V],field)
        edges=[]
        for i in I:
            j,=[h for h,y in enumerate(vertices) if a!=h and set(V)-{V[i]}<set(y)]
            c,=set(vertices[j])-set(V)
            k=-sum((G[d][c]*w/2 for d,w in zip(V,C[i],strict=True)),field(0))
            assert k.sign()>0
            L=lower(C[i][i]/(k*k))
            prod=dot(rays[a],rays[j])
            r=lower(norms[a]*norms[j]/(prod*prod))
            edges.append((c,L,r))
        data[a]=C,edges
    answers=[]
    tests=constants()
    for mark,(_,centre,_,weight) in star.items():
        f=[lower(dot(centre,w)*dot(centre,w)*norms[mark]/(2*weight*weight)) for w in walls]
        # The dimension-eight test uses the direct unit upper bound.
        assert max(f)<1
        worst=O
        tested=nonzero=0
        for a,(C,edges) in data.items():
            for i,j in combinations(I,2):
                k=lower(C[i][j]*C[i][j]/(C[i][i]*C[j][j]))
                M=up(root(1-k,True))
                c,L,r=edges[i]
                d,B,s=edges[j]
                g=-G[c][d]/2
                if g.sign()>0:
                    nonzero+=1
                delta=lower(g*g)*L*B*g.sign()
                z=(1-f[c])*L+(1-f[d])*B
                for choice in tests:
                    t=slack(O,M,delta,z,r+s,r*r+s*s,choice)
                    assert t>=0,(a,i,j,choice,t)
                    worst=min(worst,t)
                    tested+=1
        assert tested==len(tests)*1148 and nonzero
        answers.append(dict(mark=mark,pairs=1148,positive=nonzero,tests=tested,margin=worst))
    return answers
