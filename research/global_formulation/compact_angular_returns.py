"""Color the vertices of one simplex by the wall entering across a retaining wall.

A partition has at most five elements. The matching never selects
the unrecorded spherical components at a vertex.
"""
from collections import Counter,defaultdict
from functools import lru_cache,cmp_to_key
from fractions import Fraction as Q
from itertools import combinations
from . import compact_angular_legs as leg,compact_angular_shared as sh
from . import compact_angular_completion as comp,compact_angular_model as am
from . import compact_angular_groups as gr,compact_angular_extension as ex
from . import compact_angular_branches as branch,compact_endpoint_reach as core
from .compact_angular_conjugates import ZERO,ONE,add,sub,prod,div,sign
from .compact_distances import O,Z,root
from .compact_angular_model import down,up
from .compact_angular_legs import compare
alg=sh.alg
DESCRIPTION="research/global_formulation/compact_angular_returns.md"


@lru_cache(None)
def partitions(m):
    """Classes named in order of first appearance."""
    if m==0:
        return ((),)
    return tuple(y+(x,) for y in partitions(m-1) for x in range(max(y,default=-1)+2))


@lru_cache(None)
def parts(cell,j):
    """Delete the unmarked j and retain every part still touched, including marks."""
    if j<0:
        return (cell,)
    T,b,m,ties=cell
    assert not m>>j&1
    A=sh.graph(T,b)
    out=[]
    for L in ex.cparts(A,(j,)):
        contacts=tuple((L.index(r),s) for r,s in ties if r in L)
        marks=[k for k,r in enumerate(L) if m>>r&1]
        if contacts:
            D,perms=branch.isos(core.sub(A,L))
            rot=perms[0]
            out.append(sh.code(D,5,[rot[k] for k in marks],
                               tuple((rot[k],s) for k,s in contacts)))
        else:
            assert not marks
    return tuple(sorted(out))


def marked_values(cells):
    """The direct label and inverse-diagonal contribution on omitting each mark."""
    return tuple(sorted((dict(cell[3]).get(j,2),v) for cell in cells
              for j,v in enumerate(leg.differences(cell)[1]) if cell[2]>>j&1))


@lru_cache(50000)
def visits(s):
    """Every way a touched unmarked direction can be the reverse end."""
    if leg.observation(s) is None:
        return ()
    cells=leg.label(s)
    out=[]
    for a,cell in enumerate(cells):
        for j in range(cell[0][1]):
            if cell[2]>>j&1:
                continue
            D=tuple(x for k,y in enumerate(cells) for x in parts(y,j if k==a else -1))
            B=leg.erase(D)
            G,V=leg.profile(B)
            seen=marked_values(D)
            assert len(seen)==s[0] and all(compare(v,G)>0 for m,v in seen)
            assert B==leg.erase(cells,a,j)
            out.append((B,seen,sub(ONE,div(G,s[1]))))
    return tuple(out)


@lru_cache(None)
def receivers(n):
    table=defaultdict(lambda:defaultdict(set))
    for s in sh.catalog(n):
        for B,seen,u in visits(s):
            assert sign(u)>0 and compare(u,ONE)<0
            table[B,seen][u].add(s)
    return {k:{u:tuple(sorted(S)) for u,S in v.items()} for k,v in table.items()}


@lru_cache(None)
def secants(U):
    H=alg.projected(U)
    assert H is not None
    return tuple(tuple(div(prod(H[h][h],H[i][i]),prod(x,x)) for i,x in enumerate(row))
                 for h,row in enumerate(H))


def incidence(n,g,U,P):
    """One base and one set of squared secants per deletion in the simplex."""
    records=tuple(sh.signature(g,U,h,star) for h,star in sh.projected_group(n,g,U,P))
    if not records or any(leg.observation(s) is None for s in records):
        return None
    assert len(records)==len(U)
    origins=tuple(leg.observation(s)[0] for s in records)
    sizes={sum(t[0][1] for t in B) for B in origins}
    # The connected support containing the side normals is the same
    # before each deletion. Impossible completions need no pricing.
    if len(sizes)!=1:
        return None
    r,=sizes
    L=secants(U)
    J=range(len(U))
    A=gr.catalog()[g][1]
    identities=[]
    for h,s in enumerate(records):
        marks={i:(A[h][i],div(s[1],sub(ONE,L[h][i]))) for i in J if i!=h}
        assert tuple(sorted(marks.values()))==marked_values(leg.label(s))
        identities.append(marks)
    return n-r,records,origins,L,tuple(identities)


def bigger(x,y):
    return x if compare(x,y)>=0 else y


def smaller(x,y):
    return x if compare(x,y)<=0 else y


@lru_cache(80000)
def choices(n,B,seen,floor):
    """An interval for the speed, or the complete discrete table when at least two return."""
    g,V=leg.profile(B)
    b=leg.minimum(B)
    y=bigger(floor,div(b,add(b,g)))
    if len(seen)<2:
        return (y,ONE),None
    L=tuple(u for u in receivers(n).get((B,seen),{}) if compare(u,y)>=0)
    if not L:
        return None
    return (min(L,key=cmp_to_key(compare)),max(L,key=cmp_to_key(compare))),L


def test(n,I,colors):
    """Check partition compatibility. All endpoints used in pruning are exact."""
    size,records,origins,L,marks=I
    J=range(len(colors))
    D=[]
    for h in J:
        seen=tuple(sorted(marks[h][i] for i in marks[h] if colors[h]==colors[i]))
        lower=ZERO
        for i in marks[h]:
            if colors[i]!=colors[h]:
                lower=bigger(lower,L[h][i])
        info=choices(n,origins[h],seen,lower)
        if info is None:
            return None
        D.append(info)
    for h,i in combinations(J,2):
        (a,b),x=D[h]
        (c,d),y=D[i]
        if colors[h]!=colors[i]:
            if compare(prod(b,d),L[h][i])<0:
                return None
        elif compare(prod(a,L[h][i]),d)>0 or compare(prod(c,L[h][i]),b)>0:
            return None
    # One round of intersecting the bounds in the product and ratio tests.
    tightened=[]
    for h in J:
        (a,b),x=D[h]
        for i in marks[h]:
            (c,d),y=D[i]
            if colors[i]==colors[h]:
                a=bigger(a,prod(c,L[h][i]))
                b=smaller(b,div(d,L[h][i]))
            else:
                a=bigger(a,div(L[h][i],d))
        if x is not None:
            x=tuple(v for v in x if compare(v,a)>=0 and compare(b,v)>=0)
            if not x:
                return None
            a=min(x,key=cmp_to_key(compare))
            b=max(x,key=cmp_to_key(compare))
        if compare(a,b)>0 or compare(a,ONE)>=0:
            return None
        tightened.append(((a,b),x))
    return tuple(tightened)

@lru_cache(100000)
def estimate(name,x):
    """Lower rounding for f(x) and f(sqrt(x))."""
    z,y=leg.enclosure(x)
    assert 0<z<=y<=1
    def low(u):
        if name=="speed":
            return down(u)
        if name=="turn":
            return down(root(u))
        assert name=="half"
        v=root(1-u,True)
        return down((1-v)/(1+v))
    return low(z),low(root(z))


def cover(v,w):
    """Add disjoint improvements, including half the sum on an odd cycle."""
    m=len(v)
    @lru_cache(None)
    def best(nodes):
        val=sum(v[i] for i in nodes)
        if len(nodes)<=1:
            return val
        for i,j in combinations(nodes,2):
            if (i,j) in w:
                rest=tuple(k for k in nodes if k!=i and k!=j)
                val=max(val,w[i,j]+best(rest))
        if len(nodes)==3:
            E=list(combinations(nodes,2))
            if all(e in w for e in E):
                val=max(val,sum(w[e] for e in E)/2)
        return val
    ans=best(tuple(range(m)))
    best.cache_clear()
    return ans


def price(I,colors,data,name="speed"):
    size,records,B,L,marks=I
    single=tuple(estimate(name,a)[0] for (a,b),x in data)
    pair={(i,j):2*estimate(name,L[i][j])[1] for i,j in combinations(range(len(data)),2)
          if colors[i]!=colors[j]}
    return single,cover(single,pair)


def controls():
    assert [len(partitions(m)) for m in range(1,6)]==[1,2,5,15,52]
    assert cover((Z,Z,Z),{e:O for e in combinations(range(3),2)})==Q(3,2)
    return dict(partitions=sum(len(partitions(m)) for m in range(3,6)),triangle_cover=Q(3,2))


def domain(n):
    stats=Counter()
    for k,(g,U,P) in enumerate(comp.completions(n)):
        I=incidence(n,g,U,P)
        if I is None or not I[0]:
            continue
        size,records,origins,L,marks=I
        stats["exterior_simplexes"]+=1
        m=len(U)
        old=sum(estimate("speed",leg.bound(n,B)[0])[0] for B in origins)
        rows=[]
        for colors in partitions(m):
            stats["candidate_partitions"]+=1
            D=test(n,I,colors)
            if D is None:
                continue
            stats["retained_partitions"]+=1
            if not any(colors):
                stats["whole_prism"]+=1
            count=sum(colors[i]!=colors[j] for i,j in combinations(range(m),2))
            single,amount=price(I,colors,D)
            assert amount>=old
            rows.append((amount,count,colors))
        assert rows
        stats["improved"]+=int(min(rows)[0]>old)
        stats["at_least_one_half"]+=int(2*min(rows)[0]>=m)
        stats["forces_long_polygon"]+=int(all(c for y,c,r in rows))
        stats["oriented_cost_increased_by_at_least_one"]+=int(min(rows)[0]>=old+1)
    return dict(dimension=n,counts=dict(stats),positive_returns=len(receivers(n)))


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    folders={(g,U):P for g,U,P in comp.completions(8)}
    ts=ex.components(8)
    def step(v,i):
        p=set(V[v])
        q,=[j for j,J in enumerate(V) if v!=j and p-{i}<=set(J)]
        w,=set(V[q])-p
        return q,w
    def speed(p,q):
        b=dot(rays[p],rays[q])
        return leg.to_field(1-norms[p]*norms[q]/(b*b))
    groups={}
    listed=[]
    stats=Counter()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    for g,U,S,R in comp.measured_sides(G,V):
        I=incidence(8,g,U,folders[g,U])
        assert I
        size,records,origins,L,marks=I
        seq=[]
        for h,wall in enumerate(S):
            p,=[k for k,J in enumerate(V) if set(J)==(set(S)|set(R))-{wall}]
            seq.append(p)
            groups[p,wall]=records[h]
        listed.append((S,R,I,tuple(seq)))
    for S,R,I,VF in listed:
        size,records,origins,L,marks=I
        m=len(S)
        xs=0
        for j in R:
            W=[step(p,j) for p in VF]
            names=list(dict.fromkeys(w for q,w in W))
            colors=tuple(names.index(w) for q,w in W)
            assert colors in partitions(m)
            stats['partitions_measured']+=1
            detached=[]
            for h,p in enumerate(VF):
                T,=[K for t,K in am.match_components(V[p],G,ts) if j in K]
                detached.append(all(G[v][S[h]]==0 for v in T))
                q,w=W[h]
                returns={i for i in V[q] if step(q,i)[1]==S[h]}
                K={S[i] for i in range(m) if colors[i]==colors[h] and i!=h}
                assert K<=returns
                if detached[-1]:
                    assert K==returns
                stats["oriented_exterior"]+=1
                stats["legs_with_return"]+=int(bool(K))
                stats["quad_orientations"]+=len(K)
                stats["long_orientations"]+=m-1-len(K)
                for i in range(m):
                    if i==h:
                        continue
                    retain=set(V[p])-{S[i],j}
                    nv=sum(retain<=set(A) for A in V)
                    assert nv>=4 and (nv==4)==(colors[i]==colors[h])
                    assert L[h][i]==sub(ONE,speed(p,VF[i]))
            assert len(set(detached))==1
            if not detached[0]:
                continue
            xs+=1
            stats['detached_partitions']+=1
            stats['detached_legs']+=m
            stats['full_prisms']+=int(len(names)==1)
            D=test(8,I,colors)
            assert D is not None
            u=[speed(p,q) for p,(q,w) in zip(VF,W,strict=True)]
            for h,p in enumerate(VF):
                (a,b),x=D[h]
                assert compare(u[h],a)>=0 and compare(u[h],b)<=0
                q,w=W[h]
                if x is not None:
                    seen=tuple(sorted(marks[h][i] for i in marks[h] if colors[i]==colors[h]))
                    assert u[h] in x
                    t=groups[q,S[h]]
                    assert t in receivers(8)[origins[h],seen][u[h]]
                    stats['multi_returns']+=1
                for i in range(m):
                    assert compare(u[i],prod(L[h][i],u[h]))>=0
                    if colors[h]!=colors[i]:
                        assert compare(prod(u[h],u[i]),L[h][i])>=0
                        stats['length_products']+=1
            single,charge=price(I,colors,D)
            assert alg.rational(sh.sumk(u),charge)>=0
            # One projection on the entire detached component is shared.
            def dual(v):
                T,=[K for t,K in am.match_components(V[v],G,ts) if j in K]
                C=fixture.inverse([[G[k][l] for l in T] for k in T],F)
                e=T.index(j)
                a=sum((C[e][i]*dot(z,walls[k]) for i,k in enumerate(T)),F(0))
                return a*a/C[e][e]
            assert all(dual(v)==dual(VF[0]) for v in VF)
        assert xs==size
    assert stats["oriented_exterior"]==360 and stats["detached_legs"]==158
    return dict(stats)
