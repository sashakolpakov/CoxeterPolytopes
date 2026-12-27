"""Count the same simple faces once per connected support of the squared height."""
from collections import defaultdict, Counter
from itertools import combinations
from math import comb
from . import compact_angular_links as links, compact_angular_walks as walks, compact_angular_areas as areas
from .compact_angular_links import join, kind, am, gr, Row, summ, token, partitions

DESCRIPTION="research/global_formulation/compact_angular_weighted.md"


class Slice:
    """A separate copy of the simple face identities for each dimension."""
    def __init__(self,p,m):
        self.p=p
        self.n=m
        self.prefix=join("walks",m)

    def pos(self,*label):
        return self.p.pos(self.prefix,*label)

    def identity(self,label,x,y):
        self.p.identity(join(self.prefix,label),x,y)

    def ge(self,label,row):
        self.p.ge(join(self.prefix,label),row)


def sizes(p):
    """Weighted vertices in dimension n-r. Each walk occurs in one component."""
    n=p.n
    p.registry="walk_dimensions"
    V={m:p.pos("walk_vertex",m) for m in range(n)}
    V[n]=p.obj
    low,high=defaultdict(list),defaultdict(list)
    for (c,T),(_,e) in p.pop.items():
        r=T[1]
        if T==am.BIG:
            # Deleting axis i leaves the singleton on the other side.
            both=summ(p.V[join("axis",c,T,i)] for i in range(2))
            for dest in (low,high):
                dest[n-1].append(2*e-both)
                dest[n-2].append(both-e)
            continue
        basis={(i,j):p.V[join("wall",c,T,i,j)] for i in range(r) for j in range(i,r)}
        for J,(L,U) in walks.coefficients(T).items():
            restricted={(i,j):basis[i,j] for i in J for j in J if i<=j}
            low[n-len(J)].append(walks.term(L,restricted))
            high[n-len(J)].append(walks.term(U,restricted))
    for m in range(n):
        a,b=summ(low[m]),summ(high[m])
        if a==b:
            p.identity(join("walk_mass",m),V[m],a)
        else:
            p.ge(join("walk_min",m),V[m]-a)
            p.ge(join("walk_max",m),b-V[m])
    p.identity("walk_whole",summ(V.values()),p.total)
    p.identity("walk_directed",summ(m*x for m,x in V.items()),p.edges)
    p.identity("walk_corner",summ(comb(m,2)*x for m,x in V.items()),
               summ(p.corner[r,"height"] for r in range(1,n-1)))
    return V


def section(p,m,v):
    """Weighted sum of face vectors of all m-faces with nonzero walk weight."""
    q=Slice(p,m)
    p.registry=q.prefix
    patterns={A:q.pos("group",token(A)) for A in partitions(m)}
    q.identity("vertices",summ(patterns.values()),v)
    if m<2:
        return patterns,Row(),Row(),Row()
    f=[v,m*v/2]+[q.pos("face",k) for k in range(2,m+1)]
    t=q.pos("triangle")
    u=q.pos("quad")
    q.ge("long_faces",f[2]-t-u)
    q.ge("long_corners",comb(m,2)*v-5*f[2]+2*t+u)
    if m==2:
        q.identity("simplex",patterns[(2,)],3*t)
        return patterns,f[2],t,u
    h={}
    for d in range(3,m+1):
        g=[comb(m-k,d-k)*f[k] for k in range(d+1)]
        h[d]=[summ((-1)**(k-j)*comb(k,j)*g[k] for k in range(j,d+1))
              for j in range(d+1)]
    links.budget(q,h,patterns,t,u)
    return patterns,f[2],t,u


def add(p):
    """Call after links.add on the same angular model."""
    n=p.n
    before=(len(p.V),len(p.eq),len(p.B))
    V=sizes(p)
    R=range(1,n-1)
    caps=kind.capacities(p)
    slices={m:section(p,m,V[m]) for m in range(1,n)}
    ordinary={A:summ(p.V[join("vertex_groups",c,token(A))] for c in p.classes)
              for A in partitions(n)}
    slices[n]=(ordinary,p.V[join("face_units",n-2)],
               summ(p.V[join("ordinary_tri",*key)] for key in caps)/3,
               summ(p.V[join("ordinary_quad",*key)] for key in caps)/4)
    p.registry="walk_split"
    for j,name in ((2,"triangles"),(3,"quadrilaterals")):
        p.identity("walk_"+name,summ(v[j] for v in slices.values()),summ(p.V[join(name,r)] for r in R))
    f=summ(v[1] for v in slices.values())
    p.ge("walk_angular",f-summ(p.corner[r,"angle"] for r in R))
    p.ge("walk_long",f-summ(p.V[join("triangles",r)]+p.V[join("quadrilaterals",r)] for r in R)
         -summ(p.V[join("size_angle",5,*key)] for key in caps))
    # Mark an ambient group of size a and count its surviving directions t.
    # If the cut visits j=a-t side walls, t+1 vertices of the simplex survive.
    old=defaultdict(list)
    for g,(a,_) in enumerate(gr.catalog()):
        for t in range(1,a+1):
            for B in combinations(range(a+1),a-t):
                old[a,t].append((t+1)*p.V[gr.weight_key(g,B)])
    marg=defaultdict(list)
    for m,(cells,*_) in slices.items():
        for t in range(1,min(m,4)+1):
            possible=[]
            for a in range(t,min(4,n-m+t)+1):
                x=p.pos("surviving",m,a,t)
                possible.append(x)
                marg[a,t].append(x)
            p.identity(join("walk_survivors",m,t),summ(possible),summ(A.count(t)*x for A,x in cells.items()))
        if m<n:
            # Each removed direction belongs to at most one surviving group.
            used=summ((a-t)*p.V[join("surviving",m,a,t)]
                     for t in range(1,min(m,4)+1) for a in range(t+1,min(4,n-m+t)+1))
            p.ge(join("walk_cut_cost",m), (n-m)*V[m]-used)
            for k in range(2,min(4,n-m)+1):
                count=summ(p.V[join("surviving",m,a,t)] for t in range(1,5-k)
                          for a in range(t+k,5) if t<=m and a-t<=n-m)
                p.ge(join("walk_cut_count",m,k),((n-m)//k)*V[m]-count)
    for a,t in sorted(old):
        p.identity(join("walk_sides",a,t),summ(marg[a,t]),summ(old[a,t]))
    u,e,b=before
    return dict(variables=len(p.V)-u,equalities=len(p.eq)-e,inequalities=len(p.B)-b)


def measure(fixture,p,F,values):
    """Reconstruct support weights by independent inversion on the entire face poset."""
    _,_,dot,walls,G,V,_,_,actual=fixture.example()
    n=p.n
    assert n==8
    z=next(iter(actual.values()))[1]
    heights=[-dot(z,y) for y in walls]
    delta=-dot(z,z)
    faces=defaultdict(list)
    for v,I in enumerate(V):
        for J in walks.subsets(I):
            faces[frozenset(J)].append(v)
    groups={}
    for v,I in enumerate(V):
        label={}
        for i in I:
            u,=set(faces[frozenset(I)-{i}])-{v}
            label[i],=set(V[u])-set(I)
        groups[v]=label
    def restrict(v,J):
        return Counter(h for i,h in groups[v].items() if i not in J)
    def pattern(v,J):
        return tuple(sorted(restrict(v,J).values(),reverse=True))
    weights={}
    def put(a,*label):
        name=join(*label)
        assert name in p.V,name
        values[name]+=a
    stats=Counter()
    # Precompute incidence data exactly once per face, independent of the support.
    data={}
    for J in sorted(faces,key=len):
        I=sorted(J)
        C=fixture.inverse([[G[i][j]/2 for j in I] for i in I],F) if I else []
        w=delta+sum((heights[i]*heights[j]*C[a][b]/2 for a,i in enumerate(I)
                     for b,j in enumerate(I)),F(0))
        w-=sum((weights[frozenset(K)] for K in walks.subsets(I) if len(K)<len(I)),F(0))
        assert w.sign()>=0
        weights[J]=w
        d=n-len(I)
        if d<3:
            continue
        f=Counter(n-len(B) for B in faces if B>=J)
        A=Counter(pattern(v,J) for v in faces[J])
        r=f[d-1]-d
        extra=[]
        if r<=2:
            P,=A
            assert r==len(P)
            extra.append((1,"link_product",d,token(P)))
        else:
            h=[sum((-1)**(k-j)*comb(k,j)*f[k] for k in range(j,d+1)) for j in range(d+1)]
            b=min(r,d)
            assert h[0]==1 and h[1]==r
            extra.append((1,"link_g",d,b,0))
            for j in range(1 if b==d else 2,d//2+1):
                extra.append((h[j]-h[j-1],"link_g",d,b,j))
            extra.extend((a,"face_groups",d,b,token(P)) for P,a in A.items())
            extra.append((sum(len(K)==n-2 and len(L)==4 and K>=J for K,L in faces.items()),
                          "link_quads",d,b))
        data[J]=extra
    for J,w in weights.items():
        if not w.sign():
            continue
        m=n-len(J)
        stats["positive_supports"]+=1
        if J:
            put(w*len(faces[J]),"walk_vertex",m)
        if not m:
            continue
        for v in faces[J]:
            if J:
                put(w,"walks",m,"group",token(pattern(v,J)))
            original=restrict(v,set())
            for h,t in restrict(v,J).items():
                put(w,"surviving",m,original[h],t)
                stats["observed_groups"]+=1
        if not J:
            continue
        for K,L in faces.items():
            d=n-len(K)
            if d<2 or not K>=J:
                continue
            put(w,"walks",m,"face",d)
            if d==2:
                stats["weighted_polygons"]+=1
                if len(L)<5:
                    put(w,"walks",m,"triangle" if len(L)==3 else "quad")
            for c,*labels in data.get(K,()):
                put(c*w,"walks",m,*labels)
    return dict(faces=len(faces),**stats)


def control(fixture):
    side=kind.side
    matching=kind.matching
    sample=fixture.example()
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    p,F,d,total,stats=side.measurements(Replay)
    matching.pol.add(p)
    matching.turn.measure(Replay,p,F,d)
    matching.table(p)
    order={k:i for i,k in enumerate(matching.ex.template_list())}
    for k,t,z,x,y in matching.ex.measurement(sample,fixture):
        tag=matching.name(order[k],*t)
        for label,v in zip(("cellz","cellx","celly"),(z,x,y),strict=True):
            d[label+"_"+tag]+=v
    cap=kind.add(p)
    stats["sizes"]=kind.measure(Replay,p,d,cap)
    census=links.census
    census.speed.add(p)
    stats["speeds"]=census.speed.measure(Replay,p,F,d)
    ids=census.im.add(p)
    stats["images"]=census.im.measure(Replay,p,d,ids)
    stats["domain"]=census.add(p,ids)
    stats["census"]=census.measure(Replay,p,F,d,ids)
    stats["links"]=links.add(p)
    stats["links_measured"]=links.measure(Replay,p,F,d)
    stats["areas"]=areas.add(p)
    S,M,P=areas.observations(p)
    prices=areas.areas(p.n,M,P)
    check=summ(T[1]*b for T,b in prices.items())-(p.n-2)*p.V["surface_content"]
    assert not am.element_value(check,d,F).sign()
    stats["measured_area_types"]=len(prices)
    stats["weighted"]=add(p)
    stats["weighted_measured"]=measure(Replay,p,F,d)
    print("Projected face counts",stats["weighted"],stats["weighted_measured"],flush=True)
    stats["measured8"]=side.default_check(p,F,d,total)
    return stats
