"""Every set of axes. No assumption on meeting labels or the shape of the face."""
from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as Q
from functools import lru_cache,cmp_to_key
from math import comb,prod

DESCRIPTION="research/global_formulation/compact_angular_product.md"


def price(a):
    w=[Q(i,i+1) for i in a]
    return sum((q*(i-1) for q,i in zip(w,a,strict=True)),Q(0))+sum((x*y for x,y in combinations(w,2)),Q(0))


def floor(k):
    def pieces(n,lim):
        if n==0:
            yield ()
        for i in range(1,min(n,lim)+1):
            for r in pieces(n-i,i):
                yield (i,)+r
    return min((price(a),a) for a in pieces(k,k))


def measured(fixture):
    F,data,dot,walls,G,V,P,d,_=fixture.example()
    key=cmp_to_key(lambda a,b:(a-b).sign())
    z=[F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"]]
    f=[-dot(z,w) for w in walls]
    H=[dot(z,p)*dot(z,p)/e for p,e in zip(P,d,strict=True)]
    delta=-dot(z,z)
    vertex={frozenset(A):q for q,A in enumerate(V)}
    assert len(vertex)==41
    @lru_cache(None)
    def face(R):
        return frozenset(j for K,j in vertex.items() if R<=K)
    @lru_cache(None)
    def heights(R):
        x=sorted(R)
        e=[f[i] for i in x]
        B=fixture.inverse([[G[i][j] for j in x] for i in x],F)
        return delta+fixture.bilinear(e,B,e)
    @lru_cache(None)
    def angle(R,i,j):
        # Paths with internal vertices among the retained walls.
        visited=set()
        todo=[i]
        while todo:
            a=todo.pop()
            if G[a][j]!=0:
                return True
            visited.add(a)
            todo.extend(b for b in R-visited if G[a][b]!=0)
        return False
    def adjust(groups,A,K):
        # Every edge is between two different selected groups.
        a=list(groups.values())
        links=[(min((K[i,j] for i in x for j in y),key=key),u,v)
               for (u,x),(v,y) in combinations(enumerate(a),2)]
        labels=list(range(len(a)))
        for m,u,v in sorted(links,key=lambda e:key(e[0]),reverse=True):
            h,l=labels[u],labels[v]
            if h!=l:
                A-=m
                labels=[h if q==l else q for q in labels]
        assert A.sign()>=0
        return A
    stats=defaultdict(Counter)
    profiles=defaultdict(Counter)
    by_face=defaultdict(dict)
    for I,p in vertex.items():
        assert heights(I)==H[p]
        speed={}
        target={}
        for i in I:
            q,=face(I-{i})-{p}
            h,=set(V[q])-I
            b=dot(P[p],P[q])
            a=speed[i]=1-d[p]*d[q]/(b*b)
            assert a.sign()>0 and (1-a).sign()>0
            target[i]=h
        M=list(I)
        B=fixture.inverse([[G[i][j] for j in M] for i in M],F)
        K={(i,j):B[u][v]*B[u][v]/(B[u][u]*B[v][v]) for u,i in enumerate(M) for v,j in enumerate(M) if i!=j}
        for i,j in combinations(I,2):
            if target[i]!=target[j]:
                assert (speed[i]*speed[j]-K[i,j]).sign()>=0
            else:
                assert (speed[i]-K[i,j]*speed[j]).sign()>=0
                assert (speed[j]-K[i,j]*speed[i]).sign()>=0
        for k in range(1,9):
            for J in combinations(sorted(I),k):
                R=I.difference(J)
                Z=heights(R)
                assert (H[p]-Z).sign()>0
                groups=defaultdict(list)
                for i in J:
                    groups[target[i]].append(i)
                a=tuple(sorted(map(len,groups.values()),reverse=True))
                y=sum(max((speed[i] for i in sub),key=key) for sub in groups.values())
                gain=1-adjust(groups,y,K)
                count=stats[k]
                count["grouped"]+=(1-y).sign()>=0
                count["corners"]+=1
                if gain.sign()>=0:
                    count["forced"]+=1
                    count["equal"]+=gain.sign()==0
                    profiles[k][str(a)]+=1
                if (1-sum(speed[i] for i in J)).sign()>=0:
                    count["plain"]+=1
                assert (Z-gain*H[p]).sign()>=0
                T=face(R)
                ok=False
                if len(T)==prod(x+1 for x in a):
                    sides=[[*l,h] for h,l in groups.items()]
                    full=I.union(groups.keys())
                    ok=all(full.difference(omit) in vertex for omit in product(*sides))
                assert ok or gain.sign()<0
                N=sum(angle(R,i,j) for i,j in combinations(J,2))
                count["product"]+=ok
                count["visible"]+=N
                assert p not in by_face[R]
                by_face[R][p]=(a,N,ok,max(F(0),gain,key=key)*H[p])
    for R,obs in by_face.items():
        T=face(R)
        assert set(obs)==T
        k=8-len(R)
        count=stats[k]
        count["faces"]+=1
        kinds={w[0] for w in obs.values() if w[2]}
        U=sum(w[1] for w in obs.values())
        if kinds:
            a,=kinds
            assert all(w[2] for w in obs.values())
            assert price(a)*len(T)<=U
            count["product_faces"]+=1
        lhs=sum((w[3]*price(w[0]) for w in obs.values()),F(0))
        assert (heights(R)*U-lhs).sign()>=0
        count["positive_demand_faces"]+=any(w[3].sign()>0 for w in obs.values())
    for k in range(1,9):
        assert stats[k]["corners"]==41*comb(8,k)
        print(k,dict(stats[k]),dict(profiles[k]),flush=True)
    return dict(faces=len(by_face),stats={k:dict(x) for k,x in stats.items()},
                groups={k:dict(x) for k,x in profiles.items()},corners=sum(x["corners"] for x in stats.values()))
