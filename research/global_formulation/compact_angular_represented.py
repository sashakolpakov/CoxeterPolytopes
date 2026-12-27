"""All represented vertices of two entering groups.

The local coordinates are the components touched by the two incoming
walls. Their common complement is never enumerated. The output consists
of marginal multiplicities and distances between marked occurrences.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as Q
from . import compact_angular_squares as tw,compact_angular_gale as gale
from . import compact_angular_shared as sh,compact_angular_legs as leg
from . import compact_angular_slots as slot,compact_angular_conjugates as alg
from .compact_angular_conjugates import add,sub,prod,div,sign,C,ZERO,ONE
from .compact_angular_legs import square,compare
DESCRIPTION="research/global_formulation/compact_angular_represented.md"


def entries(rows,mark):
    """A temporary Gram on the active contact slots and the two exterior walls."""
    nodes=[(r,i) for r,(T,b,x,y) in enumerate(rows) for i in range(T[1])]
    h=len(nodes)
    w=h+1
    A=[[1 if i==j else 2 for j in range(h+2)] for i in range(h+2)]
    A[h][w]=A[w][h]=mark
    for i,(k,a) in enumerate(nodes):
        T,b,x,y=rows[k]
        for j,(l,c) in enumerate(nodes):
            if k==l:
                A[i][j]=sh.graph(T,b)[a][c]
        A[i][h]=A[h][i]=dict(x).get(a,2)
        A[i][w]=A[w][i]=dict(y).get(a,2)
    return tuple(nodes),tuple(map(tuple,A))


def legs(rows,nodes,k,g):
    for j in tw.markings(rows,k,g):
        T,b,x,y=rows[j[0]]
        u=leg.differences((T,b,0,(x,y)[k]))[1][j[1]]
        yield nodes.index(j),div(u,sub(u,g))


def distances(r,nodes):
    s,t,R,m=r
    h=len(nodes)
    w=h+1
    a,b=s[1],t[1]
    alpha=add(C[m],sh.sumk(tw.entries(L)[2] for L in R))
    assert square(alpha)==prod(a,b)
    V={(h,w):ONE}
    for k,g in enumerate((a,b)):
        for i,d in legs(R,nodes,k,g):
            assert compare(d,ONE)>0
            V[i,w-k]=d
    for i,j in combinations(range(h),2):
        x,y,z=tw.sum_excluding(R,nodes[i],nodes[j])
        if compare(x,ONE)>=0 or compare(y,ONE)>=0:
            continue
        d=tw.determinant((x,y,z),m)
        assert d!=ZERO
        if sign(d)<0:
            continue
        p=add(prod(a,sub(ONE,y)),prod(b,sub(ONE,x)))
        p=add(p,alg.scale(prod(alpha,add(C[m],z)),2))
        V[i,j]=add(ONE,div(p,d))
    return V


def view(A,i,j):
    """Use the common symmetry of the two new exterior contacts at each component."""
    B=[]
    for J in tw.ex.cparts(A,(i,j)):
        s,t=(tuple((l,A[u][v]) for l,v in enumerate(J) if A[u][v]!=2) for u in (i,j))
        assert s or t
        B.append(tw.slotify(tw.core.sub(A,J),s,t))
    V=tuple(sorted(B))
    x,y=tw.identify(V,0),tw.identify(V,1)
    return x,y,V,A[i][j]


def graph(edges):
    N=defaultdict(set)
    for i,j in edges:
        N[i].add(j)
        N[j].add(i)
    active=set(N)
    blocks=[]
    while active:
        v=min(active)
        color={v:0}
        seq=[v]
        for i in seq:
            for j in N[i]:
                if j not in color:
                    color[j]=1-color[i]
                    seq.append(j)
                assert color[i]!=color[j]
        sizes=tuple(sorted(Counter(color.values()).values()))
        assert max(sizes)<=5
        blocks.append(sizes)
        active.difference_update(seq)
    assert len(N)<=10
    return N,tuple(sorted(blocks))


def turns(N,i):
    """Number of oriented choices of a further direction over this whole simplex."""
    return sum(len(N[j])-1 for j in N[i])


@lru_cache(40000)
def orbit(r):
    s,t,R,m=r
    assert 2<=m<=6
    nodes,A=entries(R,m)
    V=distances(r,nodes)
    N,parts=graph(V)
    h=len(nodes)
    assert len(N[h+1])==1+s[0] and len(N[h])==1+t[0]
    forms=Counter()
    rays=Counter()
    for (i,j),d in V.items():
        x,y,U,l=view(A,i,j)
        assert len(N[i])==1+y[0] and len(N[j])==1+x[0]
        z=tw.absolute(x,y,U,l)
        forms[z]+=1
        rays[z,d]+=1
        if i==h:
            assert z==r and d==ONE
    assert rays[r,ONE]==1
    return dict(frequency=tuple(sorted(forms.items())),distances=tuple(sorted(rays.items())),
                blocks=parts,mobile=len(N),star=(turns(N,h+1),turns(N,h)))


def sources(n):
    data={}
    for key in ("near","three"):
        items,R,stats=tw.profiles(n,key)
        data[key]=set(items),R
    return data


def reason(n,r,books):
    for s in r[:2]:
        if s[0]<2:
            continue
        if s not in sh.catalog(n) or not slot.eligible(s):
            return "excluded_group"
    for I,R in books.values():
        if r[0] in I and r[1] in I and r not in R:
            return "excluded_profile"
    return ""


@lru_cache(None)
def family(n):
    books=sources(n)
    seeds={r for group,R in books.values() for r in R if 2<=r[-1]<=6}
    seen=set()
    ok=[]
    impossible=set()
    stats=Counter(initial=len(seeds))
    for seed in sorted(seeds):
        if seed in seen:
            continue
        data=orbit(seed)
        cls=data["frequency"]
        freq=dict(cls)
        why=set()
        rev=Counter()
        for r,f in cls:
            assert r not in seen
            seen.add(r)
            u=orbit(r)
            assert u["frequency"]==cls and u["blocks"]==data["blocks"]
            assert u["mobile"]==data["mobile"]
            why.add(reason(n,r,books))
            for (s,d),k in u["distances"]:
                rev[r,s,d]+=f*k
        assert all(rev[s,r,d]==v for (r,s,d),v in rev.items())
        why.discard("")
        if why:
            impossible.update(freq.keys()&seeds)
            for w in why:
                stats[w]+=1
            continue
        ok.append(cls)
        stats["classes"]+=1
        stats["several_seeds"]+=int(len(freq.keys()&seeds)>=2)
        stats["repeated_record"]+=int(any(k>1 for k in freq.values()))
        stats["disconnected"]+=int(len(data["blocks"])>1)
        stats["mobile_"+str(data["mobile"])]+=1
        for r in freq:
            stats["states"]+=1
            stats["recorded_pairs"]+=int(r in seeds)
            stats["further_corners"]+=int(r not in seeds and bool(r[0][0]))
            stats["unmarked"]+=int(r[0][0]==0)
            stats["one_mark"]+=int(r[0][0]==1)
            stats["different_heights"]+=len(orbit(r)["distances"])-1
    assert stats["recorded_pairs"]+len(impossible)==len(seeds)
    stats["removed"]=len(impossible)
    return tuple(ok),tuple(sorted(impossible)),dict(stats)


def domain(n):
    K=sh.catalog(n)
    assert all(s[2] and all(len(t)==1 and t[0] for t in s[2]) for s in K)
    return dict(dimension=n,counts=family(n)[-1],determined_multiple_groups=len(K))


def measured(fixture):
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    class Replay:
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    _,observed=tw.measured(Replay)
    def label(i,j):
        if i==j:
            return 1
        z=leg.to_field(-G[i][j]/2)
        if compare(z,ONE)>0:
            return 0
        m,=[m for m,x in C.items() if x==z]
        return m

    stats=Counter()
    mapping={}
    for cls in family(8)[0]:
        for r,k in cls:
            mapping[r]=k
    for p,h,w,r in observed:
        if not 2<=r[-1]<=6:
            continue
        J=set(V[p])|{h,w}
        L={h}
        while True:
            M=L|{v for v in J if any(label(v,j)!=2 for j in L)}
            if M==L:
                break
            L=M
        L=sorted(L)
        assert w in L and r in mapping
        A=tuple(tuple(label(i,j) for j in L) for i in L)
        assert all(max(row)<=6 and min(row)>=1 for row in A)
        seen=Counter()
        charges=Counter()
        edges=[]
        for q,I in enumerate(V):
            if not set(I)<=J:
                continue
            i,j=sorted(L.index(v) for v in J-set(I))
            x,y,U,m=view(A,i,j)
            s=tw.absolute(x,y,U,m)
            z=dot(rays[p],rays[q])
            d=leg.to_field(z*z/(norms[p]*norms[q]))
            seen[s,d]+=1
            charges[s]+=1
            edges.append((i,j))
            stats["distances"]+=1
        out=orbit(r)
        assert dict(out["frequency"])==charges and dict(out["distances"])==seen
        N,parts=graph(edges)
        assert out["blocks"]==parts and out["mobile"]==len(N)
        i,j=L.index(h),L.index(w)
        x,y,T,m=view(A,i,j)
        assert tw.absolute(x,y,T,m)==r
        oriented=(turns(N,j),turns(N,i))
        if (x,y,T,m)!=r:
            oriented=oriented[::-1]
        if x==y and T==tw.transpose(T):
            assert oriented[0]==oriented[1]
        assert out["star"]==oriented
        stats["oriented_stars"]+=1
        stats["observations"]+=1
    actual_stars=set()
    for p,I in enumerate(V):
        for q,T in enumerate(V):
            if p!=q and len(set(I)&set(T))==len(I)-1:
                actual_stars.add(tuple(sorted(set(I)|set(T))))
    n=len(V[0])
    for K in actual_stars:
        positions=[p for p,I in enumerate(V) if set(I)<=set(K)]
        a=len(positions)-1
        assert 1<=a<=4
        total=0
        for v in set(range(len(G)))-set(K):
            J=set(K)|{v}
            edges=[tuple(sorted(J-set(I))) for I in V if set(I)<=J]
            N,parts=graph(edges)
            assert len(N[v])==a+1
            total+=turns(N,v)
        assert total==(a+1)*(n-a)
        stats["stars"]+=1
        stats["outside_choices"]+=total
    assert stats["observations"]==40 and stats["distances"]>40
    return dict(stats)


def symbolic():
    # One four-cycle with an extra edge at each of two adjacent vertices.
    diagram=[(0,1),(1,2),(2,3),(0,3),(0,5),(1,4)]
    N,parts=graph(diagram)
    assert parts==((3,3),)
    assert turns(N,0)==turns(N,1)==3
    assert turns(N,5)==turns(N,4)==2
    assert sum(turns(N,k) for k in N)==sum(len(L)*(len(L)-1) for L in N.values())
    return dict(extra_checks=4)
