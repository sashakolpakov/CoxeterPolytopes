"""One intrinsic edge length, classified at both ends, with exact vertex budgets."""
from collections import defaultdict
from fractions import Fraction as Q

from . import compact_angular_ears as ears
from . import compact_angular_speed as speed
from . import compact_angular_inradius as ir
from .compact_angular_flag_groups import am, combine, join, links

DESCRIPTION = "research/global_formulation/compact_angular_speed_bins.md"
SUPPLEMENTS = (ears.DESCRIPTION, speed.DESCRIPTION, ir.DESCRIPTION,
               "research/global_formulation/compact_angular_speed.py",
               "research/global_formulation/compact_angular_ears.py",
               "research/global_formulation/compact_angular_inradius.py",
               "research/global_formulation/compact_incenter_example.py")
CUT = tuple(Q(x,1000) for x in (0,200,280,413,500,900,1000))
FIELDS = ("count","mass","axis","reverse","square")


def unit(*args):
    return {join(*args):1}


def label(c,a,k,f):
    return join("edge_slice",c,a,k,f)


def observations(n,c,T,i,types):
    m = unit("copies",c,T)
    D = combine((1,m),(-1,unit("energy",c,T)),
                *((-1,unit("charge",c,U,T)) for U in types if am.types_together(n,c,T,U)))
    return dict(count=D,mass=m,axis=unit("axis",c,T,i),reverse=unit("reversed",c,T,i),
                square=unit("speed",c,T,i))


def extension(n):
    assert n in (8,9,10) and ears.order_floor() == (200,280,413,500)
    variables,rows = [],[]
    reverse = defaultdict(list)
    edge = defaultdict(list)
    def add(tag,*terms,kind="ge"):
        q = combine(*terms)
        if q:
            rows.append((kind,"slice_"+tag,q))
    for c,types in am.scope(n,False).items():
        cells = defaultdict(list)
        for T in types:
            for i,a in enumerate(am.degrees(T)):
                cells[a].append((Q(ears.individual(T,i),1000),observations(n,c,T,i,types)))
        buckets = defaultdict(list)
        for a,entries in cells.items():
            r = c+a-1
            for f in FIELDS:
                add(join("all",c,a,f),*((1,v[f]) for _,v in entries),
                    *((-1,unit(label(c,a,k,f))) for k in range(6)),kind="eq")
            for k,(b,u) in enumerate(zip(CUT[:-1],CUT[1:],strict=True)):
                names = [label(c,a,k,f) for f in FIELDS]
                variables.extend(names)
                D,M,X,Y,W = map(unit,names)
                Z = combine((1,M),(-1,X))
                tag = join(c,a,k)
                reverse[r,k].extend(((1,X),(-1,Y)))
                edge[r,k].append((X,W))
                buckets[k,"count"].append(D)
                buckets[k,"mass"].append(M)
                add(join("min",tag),(1,W),(-b*b,M))
                add(join("max",tag),(u*u,M),(-1,W))
                add(join("axis",tag),(1,W),(-1,X))
                add(join("height",tag),(1,Z),(-1-ir.RHO*(n-1),D))
                add(join("wall",tag),(1,X),(-ir.RHO,D))
                add(join("other_wall",tag),(1,Y),(-ir.RHO,D))
                add(join("lower",tag),(1,X),(1,Y),(1-am.root(1/(1-b*b)),Z))
                add(join("cost",tag),(2+u*u,X),(2,Y),(-1,W))
                if u<1:
                    add(join("upper",tag),(u*u,Z),(u*u-1,X),(u*u-1,Y))
                    add(join("payment",tag),(1,W),(u*u-1-b*b,X),(u*u-1,Y))
                for j,(p,q,s) in enumerate(speed.TT):
                    add(join("tangent",tag,j),(p,M),(q,X),(s,Y),(-1,W))
                if u<1:
                    usable = [v for low,v in entries if low<u and (k or a==0)]
                    if len(usable)<len(entries):
                        for f in FIELDS:
                            add(join("prefix",tag,f),*((1,v[f]) for v in usable),
                                *((-1,unit(label(c,a,h,f))) for h in range(k+1)))
        for f in ("mass","count"):
            pop = unit("population",c)
            if f=="count":
                pop = combine((1,pop),*((-1,unit("energy",c,T)) for T in types))
            for k,budget in ((1,1),(2,2),(3,3),(4,n)):
                add(join("budget",c,f,k),(budget,pop),
                    *((-1,v) for h in range(k+1) for v in buckets[h,f]),
                    *((1-budget,v) for v in buckets[0,f]))
        capped = {join("vertex_groups",c,links.token(A)):min(3,max(A)) for A in links.partitions(n)}
        add(join("group",c),(1,capped),*((-1,v) for h in range(4) for v in buckets[h,"count"]))
    for (r,k),v in sorted(reverse.items()):
        add(join("reverse",r,k),*v,kind="eq")
        b,u = CUT[k:k+2]
        x,w = (combine(*((1,q) for q in group)) for group in zip(*edge[r,k],strict=True))
        add(join("two_low",r,k),(1,w),(u*u-2,x))
        add(join("two_high",r,k),((1+am.root(1-b*b,True))**2,x),(-1,w))
    return variables,rows


def control(fixture):
    sample = fixture.example()
    F,_,dot,walls,G,V,rays,norms,_ = sample
    z,center = ir.compact_incenter_example.center(sample)
    n = 8
    delta = -dot(z,z)
    f = [-dot(z,w) for w in walls]
    H = [dot(z,p)*dot(z,p)/m for p,m in zip(rays,norms,strict=True)]
    types = sorted({T for group in am.scope(n,False).values() for T in group})
    data = defaultdict(lambda:F(0))
    ends = defaultdict(list)
    for p,I in enumerate(V):
        for i in I:
            ends[frozenset(I)-{i}].append(p)
    edge = {}
    for J,points in ends.items():
        p,w = points
        I = sorted(J)
        C = fixture.inverse([[G[i][j]/2 for j in I] for i in I],F)
        Z = delta+sum((C[a][b]*f[i]*f[j]/2 for a,i in enumerate(I) for b,j in enumerate(I)),F(0))
        h = dot(rays[p],rays[w])
        t2 = 1-norms[p]*norms[w]/(h*h)
        k = next(k for k in range(6) if (t2-CUT[k+1]**2).sign()<0)
        edge[J] = (Z,t2,k)
    hist = [0]*6
    for p,I in enumerate(V):
        parts = am.match_components(I,G,types)
        counts = defaultdict(int)
        c = len(parts)
        data[join("population",c)] += H[p]
        for b,(T,L) in enumerate(parts):
            C = fixture.inverse([[G[i][j] for j in L] for i in L],F)
            e = sum((C[i][j]*f[x]*f[y] for i,x in enumerate(L) for j,y in enumerate(L)),F(0))
            data[join("energy",c,T)] += e
            data[join("copies",c,T)] += H[p]
            for j,(U,_) in enumerate(parts):
                if j!=b:
                    data[join("charge",c,T,U)] += e
            for i,x in enumerate(L):
                a = am.degrees(T)[i]
                J = frozenset(I)-{x}
                w, = set(ends[J])-{p}
                new, = set(V[w])-set(I)
                counts[new] += 1
                Z,t2,k = edge[J]
                hist[k] += 1
                X,Y,W = H[p]-Z,H[w]-Z,H[p]*t2
                for name,u in zip(FIELDS,(delta,H[p],X,Y,W),strict=True):
                    data[label(c,a,k,name)] += u
                for name,u in (("axis",X),("reversed",Y),("speed",W)):
                    data[join(name,c,T,i)] += u
        A = tuple(sorted(counts.values(),reverse=True))
        data[join("vertex_groups",c,links.token(A))] += delta
    variables,rows = extension(n)
    assert all(data[x].sign()>=0 for x in variables)
    for kind,tag,q in rows:
        val = am.element_value(q,data,F)
        assert (val.sign()==0 if kind=="eq" else val.sign()>=0), (tag,val.encoded())
    assert sum(hist)==2*len(edge)
    return dict(variables=len(variables),rows=len(rows),intervals=list(map(str,CUT)),
                oriented_counts=hist,edges=len(edge),center=center)
