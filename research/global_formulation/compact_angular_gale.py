"""Incidences of n+2 walls of a compact chamber, measured on the H8 control.

The graph is recovered from all vertices of the control. A direct Gram
relation puts all active omissions into two classes of at most five.
"""
from collections import Counter,defaultdict
from itertools import combinations
DESCRIPTION="research/global_formulation/compact_angular_gale.md"


def relation(F,V,G,p,h,w,dot,rays,walls,fixture):
    I=V[p]
    U=fixture.inverse([[G[i][j] for j in I] for i in I],F)
    r={h:-F(1)/dot(rays[p],walls[h]),w:F(1)/dot(rays[p],walls[w])}
    L=[-(G[h][i]*r[h]+G[w][i]*r[w]) for i in I]
    for i,y in zip(I,U,strict=True):
        r[i]=sum((a*b for a,b in zip(y,L,strict=True)),F(0))
    assert all(sum((x*G[j][i] for j,x in r.items()),F(0))==0 for i in range(len(walls)))
    return r


def minimal(B,G,F,fixture):
    """Find one minimal subset with nonspherical Gram by deleting nodes."""
    def positive(S):
        # Bare rational pivots in the measured quadratic field.
        A=[[G[i][j] for j in S] for i in S]
        while A:
            a=A[-1][-1]
            if a.sign()<=0:
                return False
            v=A[-1][:-1]
            A=[[x-b*c/a for x,c in zip(row[:-1],v,strict=True)]
               for row,b in zip(A[:-1],v,strict=True)]
        return True
    S=sorted(B)
    assert not positive(S)
    for i in S[:]:
        if not positive([j for j in S if i!=j]):
            S.remove(i)
    assert all(positive([j for j in S if i!=j]) for i in S)
    assert 2<=len(S)<=5
    return set(S)


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    Fp=[-dot(z,x) for x in rays]
    universe=set(range(len(walls)))
    ins=[set(I) for I in V]
    n=len(V[0])
    domains=defaultdict(dict)
    polygons=defaultdict(set)
    marks=defaultdict(set)
    for p,I in enumerate(ins):
        for i in I:
            q,=[q for q,T in enumerate(ins) if q!=p and I-{i}<=T]
            h,=ins[q]-I
            marks[p,h].add(i)
        for i,j in combinations(sorted(I),2):
            polygons[tuple(sorted(I-{i,j}))].add(p)
        for h,w in combinations(sorted(universe-I),2):
            J=tuple(sorted(I|{h,w}))
            domains[J][h,w]=p
    quadrangles={tuple(sorted(v)) for k,v in polygons.items() if len(v)==4}
    recovered=Counter()
    stats=Counter()
    details=[]
    for J,edges in sorted(domains.items()):
        (h,w),p=next(iter(edges.items()))
        row=relation(F,V,G,p,h,w,dot,rays,walls,fixture)
        A={i for i in J if row[i].sign()>0}
        B={i for i in J if row[i].sign()<0}
        def ray(I):
            return [sum((row[i]*walls[i][k] for i in I),F(0)) for k in range(n+1)]
        x=ray(A)
        assert all(a+b==0 for a,b in zip(x,ray(B),strict=True)) and dot(x,x).sign()<0
        E={}
        R=defaultdict(set)
        for (h,w),p in edges.items():
            assert row[h].sign()*row[w].sign()<0
            if h in B:
                h,w=w,h
            E[h,w]=p
            R[h].add(w)
            R[w].add(h)
            r=relation(F,V,G,p,h,w,dot,rays,walls,fixture)
            assert all(row[i]*r[h]==r[i]*row[h] for i in J)
        P=A&set(R)
        Q=B&set(R)
        for active,Y in ((P,A),(Q,B)):
            L=minimal(Y,G,F,fixture)
            assert active<=L
        stats["inactive_nodes"]+=len(J)-len(P)-len(Q)
        stats["graphs"]+=1
        quadr=0
        flow=defaultdict(dict)
        for (h,w),p in E.items():
            u=-row[h]*dot(rays[p],walls[h])
            assert u.sign()>0 and u==row[w]*dot(rays[p],walls[w])
            flow[h][w]=[v/u for v in rays[p]]+[Fp[p]/u]
            flow[w][h]=[-v for v in flow[h][w]]
        potentials={}
        for root in sorted(R):
            if root in potentials:
                continue
            trail=[root]
            potentials[root]=[F(0)]*(n+2)
            for i in trail:
                for j,y in flow[i].items():
                    v=[a-b for a,b in zip(potentials[i],y,strict=True)]
                    if j in potentials:
                        assert v==potentials[j]
                    else:
                        potentials[j]=v
                        trail.append(j)
        stats["differences"]+=len(E)
        for (h,w),p in E.items():
            assert marks[p,h]==R[w]-{h} and marks[p,w]==R[h]-{w}
            a,b=len(marks[p,h]),len(marks[p,w])
            stats["positions"]+=1
            stats["both_groups"]+=int(bool(a and b))
            stats["both_multiple"]+=int(a>=2 and b>=2)
            stats["crossed_marks"]+=a*b
            for i in marks[p,h]:
                for j in marks[p,w]:
                    key=tuple(sorted(ins[p]-{i,j}))
                    T=polygons[key]
                    assert ((i,j) in E)==(len(T)==4)
                    if (i,j) in E:
                        assert T=={p,E[i,w],E[h,j],E[i,j]}
                        recovered[tuple(sorted(T))]+=1
                        quadr+=1
                    else:
                        assert len(T)>=5
                        stats["long_corners"]+=1
        assert quadr%4==0
        details.append(dict(left=len(P),right=len(Q),positions=len(E),
                      squares=quadr//4,zero_coefficients=len(J)-len(A)-len(B)))
        stats["four_cycles"]+=quadr//4
    assert set(recovered)==quadrangles and set(recovered.values())=={4}
    assert stats["long_corners"]==sum(len(T) for T in polygons.values() if len(T)>=5)
    assert stats["positions"]==len(V)*(len(walls)-n)*(len(walls)-n-1)//2
    assert stats["crossed_marks"]==sum(len(T) for T in polygons.values() if len(T)>=4)
    return dict(counts=dict(stats),graphs=details)
