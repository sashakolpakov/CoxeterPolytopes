"""Ordinary incidence moments in all ranks and the rational volume rows."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import comb
from . import compact_angular_curvature as curv
from . import compact_angular_model as am,compact_angular_census as census
from .compact_angular_census import gr,kind,comp,join,summ,Row,O,Z,HALF
DESCRIPTION="research/global_formulation/compact_angular_links.md"


def pool(T):
    return am.BIG if T in (curv.I6,curv.IINF) else T


@lru_cache(None)
def deletion(T):
    # Multiplicities of individual new occurrences and ordered pairs.
    r=T[1]
    G=curv.weights(T)
    single,pair=Counter(),Counter()
    for j in range(1,r+1):
        for B in combinations(range(r),j):
            U=curv.split(G,B)
            for i,a in enumerate(U):
                single[j,a]+=1
                for k,b in enumerate(U):
                    if k!=i:
                        pair[j,a,b]+=1
    return single,pair


def choose(a,b):
    return comb(a,b) if 0<=b<=a else 0


def delete(n,s,r,S,M,P):
    """Integrate occurrences on all rank-r subsets of all rank-s faces."""
    out=defaultdict(list)
    out[()].append(comb(s,r)*S[s])
    for (q,D),x in M.items():
        if q!=s:
            continue
        singles,pairs=deletion(D)
        for (a,T),v in singles.items():
            k=choose(s-D[1],r-a)
            if k:
                out[T,].append((k*v)*x)
        for (a,T,U),v in pairs.items():
            if U<T:
                continue
            k=choose(s-D[1],r-a)
            if k:
                out[T,U].append((k*v)*x)
    for (q,D,E),x in P.items():
        if q!=s or r<2:
            continue
        m=s-D[1]-E[1]
        if not x:
            continue
        terms=Counter()
        for (a,T),v in deletion(D)[0].items():
            if a>r-1:
                continue
            for (b,U),w in deletion(E)[0].items():
                if U<T:
                    continue
                k=choose(m,r-a-b)
                if k:
                    terms[T,U]+=k*v*w
        for z,k in terms.items():
            out[z].append(k*x)
    return {q:summ(v) for q,v in out.items()}


def families(p):
    p.registry="face_marginals"
    n=p.n
    T=curv.schema(n)
    S,M,P={},{},{}
    for r in range(n+1):
        S[r]=p.pos("face_units",r)
        for D in T:
            if D[1]<=r:
                M[r,D]=p.pos("face_single",r,D)
        for D,E in combinations_with_replacement(sorted(T),2):
            if D[1]+E[1]<=r:
                x=p.pos("face_twice",r,D,E)
                P[r,D,E]=P[r,E,D]=x
        if r:
            p.identity(join("support_rank",r),r*S[r],summ(D[1]*M[r,D] for D in T if D[1]<=r))
        for D in T:
            if D[1]<r:
                terms=summ(E[1]*P[r,D,E] for E in T if (r,D,E) in P)
                p.identity(join("support_residual",r,D),terms,(r-D[1])*M[r,D])
    p.identity("face_vertex",S[n],p.obj)
    # Aggregate by the single dihedral pool of the parent registry.
    for T0 in sorted({pool(t) for t in T}):
        target=summ(m-e-summ(p.mark[c,V,T0] for V in p.classes[c] if (c,V,T0) in p.mark)
                    for (c,U),(m,e) in p.pop.items() if T0==U)
        p.identity(join("face_marginal",T0),summ(M[n,t] for t in T if pool(t)==T0),target)
    parent=defaultdict(list)
    for c,types in p.classes.items():
        for D,E in combinations_with_replacement(types,2):
            if (c,D,E) not in p.pair:
                continue
            parent[tuple(sorted((D,E)))].append(p.V[join("ordinary_pair",c,D,E)])
    for (D,E),li in parent.items():
        x=summ(v for (r,T0,U),v in P.items() if r==n and (pool(T0),pool(U))==(D,E))
        p.identity(join("face_pair_marginal",D,E),x,summ(li))
    return S,M,P


def links(p,S,M,P):
    """Euler, symmetry and lower bounds on h differences, in each link."""
    n=p.n
    track={}
    H={}
    for r in range(n):
        d=n-r
        values={s:delete(n,s,r,S,M,P) for s in range(r,n+1)}
        keys=set(values[r])
        assert all(set(t)<=keys for t in values.values())
        for sel in sorted(keys):
            f=[values[n-j].get(sel,Row()) for j in range(d+1)]
            h=[summ(((-1)**(k-j)*comb(k,j))*f[k] for k in range(j,d+1))
               for j in range(d+1)]
            tag=join(r,*sel)
            for j in range((d+1)//2):
                p.identity(join("all_faces_symmetric",tag,j),h[j],h[d-j])
            for j in range(1,d//2+1):
                a=int(d-j>=4)
                if j==1:
                    a=max(a,(d+3)//4-1)
                # g_2=1 with missing faces of dimension at most 4 forces
                # a join with a missing face of dimension at least ceil(d/2).
                if j==2 and d>=9:
                    a=max(a,2)
                p.ge(join("all_faces_g",tag,j),h[j]-h[j-1]-a*f[d])
            if not sel:
                H[d]=h
        if d==2:
            track=values[n]
    return H,track


@lru_cache(None)
def defect(D):
    # The Poincare test reconstructs the exceptional orbits. Reuse its
    # source-bound rational table and verify the variable change on reading.
    import json
    from pathlib import Path
    if D!=("E",8):
        return curv.defect(D)
    path=Path(__file__).resolve().parents[2]/"results"/"compact_agcurvature2_data_20261223.json"
    table=json.loads(path.read_bytes())
    assert table["status"]=="CHECKED_POINCARE_ROWS"
    row=table["tables"]["E8"]
    H=tuple(map(Q,row["reduced"]))
    assert H==curv.normalize(tuple(map(Q,row["angles"]))) and H[:2]==(1,0)
    return H


def curvature(p,S,M,P):
    def single(r,k):
        return summ(defect(T)[k]*m for (q,T),m in M.items() if q==r)
    n=p.n
    pair=HALF*summ(defect(T)[2]*defect(U)[2]*x for (r,T,U),x in P.items() if r==n)
    V2=p.pos("surface_content")
    V4=p.pos("four_content")
    v=S[n]
    p.identity("curvature_two",4*S[n-2]+single(n,2),comb(n,2)*v-4*V2)
    p.identity("curvature_three",-8*S[n-3]-2*single(n-1,2)+single(n,3),
               -comb(n,3)*v+4*(n-2)*V2)
    p.identity("curvature_four",16*S[n-4]+4*single(n-2,2)-2*single(n-1,3)+single(n,4)+pair,
               comb(n,4)*v-4*comb(n-2,2)*V2+16*V4)


def corners(p,S,M,P,track):
    """One payment per polygon, with the old triangle and quadrilateral counts."""
    n=p.n
    r=n-2
    p.registry="polygon_counting"
    slots=list(range(1,r+1))
    total={j:p.pos("polygons_once",j) for j in slots}
    tri,quad,exposure=({j:[] for j in slots} for _ in range(3))
    caps=kind.capacities(p)
    # Read every original ordinary corner variable once, grouped by
    # number of retaining components. Build the matching total capacity.
    for key in caps:
        j=key[0]
        tri[j].append(p.V[join("ordinary_tri",*key)]/3)
        quad[j].append(p.V[join("ordinary_quad",*key)]/4)
    for (c,T),(m,e) in p.pop.items():
        y=m-e-summ(p.mark[c,U,T] for U in p.classes[c] if (c,U,T) in p.mark)
        for i,j in combinations(range(T[1]),2):
            exposure[kind.category(c,T,i,j)[0][0]].append(y)
    for c,types in p.classes.items():
        for T,U in combinations_with_replacement(types,2):
            if (c,T,U) not in p.pair:
                continue
            q=p.V[join("ordinary_pair",c,T,U)]
            for a,i in am.freq(T).items():
                for b,j in am.freq(U).items():
                    exposure[kind.outside(c,a,b)[0]].append((HALF if T==U else O)*i*j*q)
    for j in slots:
        u,v=summ(tri[j]),summ(quad[j])
        p.ge(join("polygons_long_count",j),total[j]-u-v)
        p.ge(join("polygons_long_corners",j),summ(exposure[j])-5*total[j]+2*u+v)
    p.identity("polygons_all",summ(total.values()),S[r])
    p.identity("polygons_components",summ(j*v for j,v in total.items()),
               summ(v for (q,_),v in M.items() if q==r))
    p.identity("polygons_twice",summ(j*(j-1)*v for j,v in total.items()),
               summ(v for (q,_,_),v in P.items() if q==r))
    for k in (1,2):
        old=summ((j if k==1 else j*(j-1))*summ(exposure[j]) for j in slots)
        new=summ((2 if k==2 and key[0]!=key[-1] else 1)*v for key,v in track.items() if len(key)==k)
        p.identity(join("polygons_units",k),new,old)
    return summ(summ(li) for li in tri.values()),summ(summ(li) for li in quad.values())


def groups(p):
    count=defaultdict(list)
    tags=defaultdict(list)
    for name,row in p.V.items():
        key=name.split("_")
        if len(key)==3 and key[0]=="ordinary" and key[1].isdigit():
            tags[int(key[1])].append((int(key[2]),row))
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        a,A=gr.catalog()[g]
        assert a==len(P)-1 and a in (2,3,4)
        for q,x in tags.pop(k,[]):
            for h in range(a+1):
                c=census.face_count(U,A,range(a+1),q,{h})
                count[c,a].append(x)
    assert not tags
    return {k:summ(li) for k,li in count.items()}


@lru_cache(None)
def partitions(d):
    return tuple(curv.parts(d,4))


@lru_cache(None)
def subsets(A,d):
    result=Counter()
    for t in product(*(range(j+1) for j in A)):
        if sum(t)==d:
            result[tuple(sorted((i for i in t if i),reverse=True))]+=prodint(
                         comb(j,x) for j,x in zip(A,t,strict=True))
    assert sum(result.values())==comb(sum(A),d)
    return result


def prodint(values):
    v=1
    for x in values:
        v*=x
    return v


def token(P):
    return "".join(map(str,P))


def original_patterns(p,counts):
    n=p.n
    cells=defaultdict(list)
    for c,types in p.classes.items():
        x={A:p.pos("vertex_groups",c,token(A)) for A in partitions(n)}
        p.identity(join("pattern_all",c),summ(x.values()),p.cm[c]-summ(p.pop[c,T][1] for T in types))
        for a in (2,3,4):
            p.identity(join("pattern_count",c,a),summ(A.count(a)*w for A,w in x.items()),counts.get((c,a),Row()))
        for A,u in x.items():
            cells[A].append(u)
    return {A:summ(li) for A,li in cells.items()}


def product_data(d,A,m):
    """The h-vector of the product of one or two simplices."""
    assert sum(A)==d
    H=(1,)
    for r in A:
        H=curv.multiply(H,(1,)*(1+r))
    return [x*m for x in H]


def g_bounds(p,d,r,tag):
    g=[p.pos("link_g",tag,0)]
    if r==d:
        g.append(p.pos("link_g",tag,1))
        p.ge(join("link_many",tag),g[1]-(r-1)*g[0])
    else:
        g.append((r-1)*g[0])
    for j in range(2,d//2+1):
        v=p.pos("link_g",tag,j)
        g.append(v)
        if r<d:
            p.ge(join("link_macaulay",tag,j),comb(r+j-2,j)*g[0]-v)
        # Missing faces of the dual have dimension at most four.
        # For d>=7, a link with g2=1 must be a join of two boundaries.
        a=2 if j==2 and d>=7 else int(d-j>=4)
        if a:
            p.ge(join("link_missing",tag,j),v-a*g[0])
    return [summ(g[:1+min(j,d-j)]) for j in range(d+1)]


def fsum(H,k):
    return summ(comb(j,k)*x for j,x in enumerate(H) if j>=k)


def budget(p,H,patterns,T,Q4):
    n=p.n
    p.registry="face_facets"
    p.identity("partition_triangles",3*T,summ(sum(comb(a,2) for a in A)*v for A,v in patterns.items()))
    for d in range(3,n+1):
        marg=defaultdict(list)
        h=[[] for j in range(d+1)]
        quads=[]
        for A in partitions(d):
            if len(A)>2:
                continue
            tag=join(d,token(A))
            m=p.pos("link_product",tag)
            HH=product_data(d,A,m)
            marg[A].append(summ(HH))
            for s,x in enumerate(HH):
                h[s].append(x)
            if len(A)==2:
                quads.append(comb(A[0]+1,2)*comb(A[1]+1,2)*m)
        for r in range(max(3,(d+3)//4),d+1):
            tag=join(d,r)
            HH=g_bounds(p,d,r,tag)
            for s,x in enumerate(HH):
                h[s].append(x)
            y={}
            for A in partitions(d):
                if len(A)==1 or len(A)>r:
                    continue
                a=y[A]=p.pos("face_groups",d,r,token(A))
                marg[A].append(a)
            p.identity(join("face_groups_total",tag),summ(y.values()),summ(HH))
            t=summ(sum(comb(i,2) for i in A)*v for A,v in y.items())/3
            q=p.pos("link_quads",tag)
            quads.append(q)
            b=fsum(HH,2)
            inc=comb(d,2)*summ(HH)
            p.ge(join("link_remainder",tag),b-t-q)
            p.ge(join("link_sizes",tag),inc-5*b+2*t+q)
            if r<d:
                p.ge(join("link_max_size",tag),(r+2)*(b-t-q)+3*t+4*q-inc)
        for A,li in marg.items():
            p.identity(join("subdivide",d,token(A)),summ(li),
                       summ(subsets(B,d)[A]*v for B,v in patterns.items()))
        for j in range(d+1):
            p.identity(join("total_links",d,j),summ(h[j]),H[d][j])
        p.identity(join("quad_links",d),summ(quads),comb(n-2,d-2)*Q4)


def add(p):
    n=p.n
    assert n in (8,9,10) and not p.light
    base=(len(p.V),len(p.eq),len(p.B))
    S,M,P=families(p)
    H,track=links(p,S,M,P)
    curvature(p,S,M,P)
    T,Q4=corners(p,S,M,P,track)
    patterns=original_patterns(p,groups(p))
    budget(p,H,patterns,T,Q4)
    m,e,b=base
    return dict(variables=len(p.V)-m,equalities=len(p.eq)-e,inequalities=len(p.B)-b)


def measure(fixture,p,F,values):
    _,_,dot,walls,G0,V,points,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    n=p.n
    assert n==8
    faces=defaultdict(list)
    graph={i:{} for i in range(len(G0))}
    for v,I in enumerate(V):
        for r in range(n+1):
            for J in combinations(sorted(I),r):
                faces[frozenset(J)].append(v)
        for i,j in combinations(I,2):
            a=-G0[i][j]
            if a==0:
                continue
            if a==1:
                m=3
            elif a*a==2:
                m=4
            else:
                assert a==F(HALF,HALF)
                m=5
            graph[i][j]=graph[j][i]=m
    edges={}
    for v,I in enumerate(V):
        for i in I:
            q,=set(faces[frozenset(I)-{i}])-{v}
            h,=set(V[q])-set(I)
            edges[v,i]=h
    observations=Counter()
    def take(coef,*tag):
        key=join(*tag)
        assert key in p.V,key
        observations[key]+=coef
    def group(X,I):
        return tuple(sorted(Counter(edges[X,i] for i in I).values(),reverse=True))
    total=[Z]*(n+1)
    stats=Counter()
    for I,B in faces.items():
        U=curv.split(graph,I)
        r=len(I)
        d=n-r
        take(1,"face_units",r)
        for T,k in Counter(U).items():
            take(k,"face_single",r,T)
        for T,W in combinations_with_replacement(sorted(set(U)),2):
            k=U.count(T)*(U.count(W)-int(T==W))
            if k:
                take(k,"face_twice",r,T,W)
        for j,x in enumerate(curv.full(U,curv.angles)):
            total[d+j]+=x*(-1)**d
        if not d:
            A=group(B[0],I)
            take(1,"vertex_groups",len(U),token(A))
        if d==2:
            take(1,"polygons_once",len(U))
        if d<3:
            continue
        f=Counter(n-len(J) for J in faces if I<=J)
        assert f[d]==1 and f[0]==len(B)
        a=f[d-1]-d
        choices=Counter(group(v,set(V[v])-I) for v in B)
        if a<=2:
            A,=choices
            assert len(A)==a and prodint(k+1 for k in A)==f[0]
            take(1,"link_product",join(d,token(A)))
            stats["products"]+=1
        else:
            r0=min(a,d)
            tag=join(d,r0)
            h=[sum((-1)**(k-j)*comb(k,j)*f[k] for k in range(j,d+1)) for j in range(d+1)]
            assert h[0]==1 and h[1]==a
            take(1,"link_g",tag,0)
            if a>=d:
                take(h[1]-1,"link_g",tag,1)
            for j in range(2,d//2+1):
                take(h[j]-h[j-1],"link_g",tag,j)
            for A,w in choices.items():
                take(w,"face_groups",d,r0,token(A))
            take(sum(1 for J,L in faces.items() if len(J)==n-2 and I<=J and len(L)==4),"link_quads",tag)
            stats["other"]+=1
    take(-total[2],"surface_content")
    take(total[4],"four_content")
    for key,x in observations.items():
        assert x>=0 and not values.get(key,F(0)).sign()
        values[key]=delta*x
    return dict(observed_faces=len(faces),categories=dict(stats),nonzero=sum(x!=0 for x in observations.values()),
                surfaces=str(-total[2]),four_content=str(total[4]))


def measured_control(fixture):
    speed,im=census.speed,census.im
    matching=kind.matching
    side=kind.side
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    sample=fixture.example()
    p,F,d,total,stats=side.measurements(Replay)
    matching.pol.add(p)
    matching.turn.measure(Replay,p,F,d)
    matching.table(p)
    order={k:i for i,k in enumerate(matching.ex.template_list())}
    for k,t,z,x,y in matching.ex.measurement(sample,fixture):
        tag=matching.name(order[k],*t)
        for label,v in zip(("cellz","cellx","celly"),(z,x,y),strict=True):
            d[label+"_"+tag]+=v
    capacity=kind.add(p)
    stats["sizes"]=kind.measure(Replay,p,d,capacity)
    assert stats["sizes"]["corners"]==1148
    speed.add(p)
    stats['tangents']=speed.measure(Replay,p,F,d)
    assert stats['tangents']['corners']==1148
    index=im.add(p)
    stats['images']=im.measure(Replay,p,d,index)
    stats['domain']=census.add(p,index)
    stats['census']=census.measure(Replay,p,F,d,index)
    stats['links']=add(p)
    stats['links_measured']=measure(Replay,p,F,d)
    print('Link lift',stats['links'],stats['links_measured'],flush=True)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
