"""The global simplex incidences of closing walls. See compact_angular_groups.md."""
from functools import lru_cache
from fractions import Fraction as Q
from collections import defaultdict,Counter
from itertools import combinations,permutations
from math import comb
from . import conic,compact_angular_model as am,compact_angular_dual as cert
from . import compact_angular_walks as walks,compact_endpoint_reach as core,compact_distances as base
from .compact_angular_model import join,linear_sum as linear,down,up,THRESHOLDS,BIG
from .compact_distances import O,Z,HALF,root,Row
DESCRIPTION="research/global_formulation/compact_angular_groups.md"


def pairs(S):
    return combinations(S,2)


def choose_key(A,T):
    """The first a+1 labels are sides. All other labels are retained."""
    J=sorted(set(range(len(A)))-set(T))
    return min((core.sub(A,u+v),u+v) for u in permutations(T) for v in permutations(J))


@lru_cache(None)
def catalog():
    cases=set()
    for A in core.cores():
        for a in range(1,len(A)):
            for T in combinations(range(len(A)),a+1):
                cases.add((a,choose_key(A,T)[0]))
    return tuple(sorted(cases))


def heavy(m):
    return m>=4


@lru_cache(None)
def contact(A,h,i):
    """Projection length factor at h for the normal indexed by i."""
    K=tuple(j for j in range(len(A)) if j not in (h,i))
    C=core.inverse(core.sub(A,K))
    v=[core.weight(A[i][j]) for j in K]
    u=[core.weight(A[h][j]) for j in K]
    w=[sum((x*y for x,y in zip(v,row,strict=True)),Z) for row in C]
    k=1-sum((x*y for x,y in zip(v,w,strict=True)),Z)
    q=core.weight(A[h][i])+sum((x*y for x,y in zip(u,w,strict=True)),Z)
    assert 0<k<=1
    return q,O/k


@lru_cache(None)
def lengths(A,h,i):
    s,a=contact(A,h,i)
    t,b=contact(A,i,h)
    assert s==t
    return down(t),max(O,down(t*root(a*b)))


@lru_cache(None)
def corner(A,h,i,j):
    """Forced angle, path length, and exact bond in the ambient chamber."""
    G=core.omit(A,h)
    u,v=i-int(i>h),j-int(j>h)
    K=core.correlate(G)
    k=K[u][v]
    seen={u}
    for d in range(1,len(G)):
        seen|={x for x in range(len(G)) if any(G[x][y]>2 for y in seen)}
        if v in seen:
            assert k>0 and (d==1)==(A[i][j]>2)
            return d,am.excess(k,False)
    assert k==0
    return 100,Z


@lru_cache(None)
def touch(A,h,i):
    """Necessary rooted incidence features after removing the missing side h."""
    I=tuple(j for j in range(len(A)) if j!=h)
    J={i}
    while True:
        K=J|{j for j in I if any(A[j][x]>2 for x in J)}
        if K==J:
            break
        J=K
    deg=sum(A[i][j]>2 for j in I)
    presence=any(A[a][b]>=4 for a,b in pairs(J))
    return len(J),deg,presence,contact(A,h,i)[1]


def weight_key(g,J):
    return join("side",g,"p"+"".join(map(str,sorted(J))))


def take(p,name):
    return p.V[name]


def cosine_table(A,S):
    K=tuple(j for j in range(len(A)) if j not in S)
    C=core.inverse(core.sub(A,K))
    B={h:[core.weight(A[h][j]) for j in K] for h in S}
    X=[[Z]*len(S) for _ in S]
    for h,i in pairs(S):
        F={j:[sum((x*y for x,y in zip(B[j],r,strict=True)),Z) for r in C] for j in (h,i)}
        def cost(a,b):
            return sum((x*y for x,y in zip(B[a],F[b],strict=True)),Z)
        k=core.weight(A[h][i])+cost(h,i)
        d=(1-cost(h,h))*(1-cost(i,i))
        assert d>0
        y=k/root(d,True)
        if len(S)>2:
            assert 0<=y<1
        X[h][i]=X[i][h]=down(y)
    return X


def sumrow(q):
    return Row(conic.plus(*q))


# For each directed axis these thresholds are pointwise lower tests on
# the vertex observed with that missing side, and are also stratified
# by whether the exchange itself is heavy.
def tests(r,d,h,j):
    result=[]
    if h:
        result.append("visible")
    for i in (2,3,4):
        if r>=i:
            result.append("rank"+str(i))
    for i in (1,2,3):
        if d>=i:
            result.append("degree"+str(i))
    for i in (Q(6,5),Q(7,5),Q(9,5),Q(11,5),Q(29,10),Q(4),Q(6)):
        if j>=i:
            result.append("scale"+str(int(i*10)))
    if h and d>=2:
        result.append("interior_visible")
    return result


def vertex_side(p):
    available=defaultdict(list)
    for (c,T),(m,e) in p.pop.items():
        for i,d in enumerate(am.degrees(T)):
            name=join(c,T,i)
            x=take(p,"axis_"+name)
            y=take(p,"heavy_exchange_"+name)
            z=m-x
            if T==BIG:
                k=down((1+root(5))/4)
                low,high=O/(1-k*k),Q(10**9)
            else:
                A,B=cert.Cpair(T)
                low,high=A[i][i],B[i][i]
                available["single"].append(take(p,join("wall",c,T,i,i)))
            q=up(1/low)
            available["schur"].append(q*(m+x))
            h=am.near_heavy(T,i,i)
            for t in tests(T[1],d,h,high):
                available[t,"edge"].append(z)
                available[t,"energy"].append(x)
                available[t,"heavy"].append(y)
                available[t,"other"].append(z-y)
            if d==0:
                available["isolated"].append(x)
    return {k:sumrow(q) for k,q in available.items()}


def simple_face(p,g,a,A,demand,loads):
    p.registry=join("simplex",g)
    S=tuple(range(a+1))
    B={T:p.pos(weight_key(g,T)) for T in walks.subsets(S) if len(T)<=a}
    def get(*J):
        return sumrow(x for T,x in B.items() if not set(T).intersection(J))
    U={i:get(i) for i in S}
    E={tuple(sorted((i,j))):get(i,j) for i,j in pairs(S)}
    Y={i:B[i,] for i in S}
    demand["single"].append(a*sumrow(Y.values()))
    for h in S:
        demand["axis"].append(a*U[h])
        loads[a].append(U[h])
        if a>=3:
            assert sum(heavy(A[h][i]) for i in S if i!=h)<=1
    G=cosine_table(A,S)
    for i,j in pairs(S):
        q,l=lengths(A,i,j)
        v=E[i,j]
        title=join(g,i,j)
        demand["edge"].append(2*v)
        demand["schur"].append(2*q*v)
        if heavy(A[i][j]):
            demand["heavy"].append(2*v)
        if A[i][j]!=core.DOT:
            demand["finite_remaining"].append(2*(p.n-a)*v)
        if a>=2 and G[i][j]>0:
            k=G[i][j]
            p.ge("side_walk_"+title,B[i,j]-down(k*k/(1-k*k))*(Y[i]+Y[j]))
        # X_i^2 at the two ends can have very different values.
        for h in (HALF,O,Q(2)):
            p.ge(join("side_length",title,h.numerator,h.denominator),
                U[i]+U[j]+h*(U[i]-v)+(U[j]-v)/h-2*l*v)
        for h,s in ((i,j),(j,i)):
            r,d,t,b=touch(A,h,s)
            x=U[h]-v
            if d==0:
                demand["isolated"].append(Y[s])
            for label in tests(r,d,t,b):
                demand[label,"edge"].append(v)
                demand[label,"energy"].append(x)
                demand[label,"heavy" if heavy(A[h][s]) else "other"].append(v)
    for J in walks.subsets(S):
        if len(J)<3:
            continue
        z=get(*J)
        w=sum((lengths(A,i,j)[1]-1 for i,j in pairs(J)),Z)
        if w:
            p.ge(join("mean_height",g,"".join(map(str,J))),
                 sumrow(U[i] for i in J)-(len(J)+2*w/len(J))*z)
        if len(J)!=3:
            continue
        demand["triangle"].append(z)
        for h in J:
            i,j=sorted(set(J)-{h})
            d,e=corner(A,h,i,j)
            if A[i][j]>2:
                demand["bond"].append(z)
            for k in (2,3,7):
                if d<=k:
                    demand["near",k].append(z)
            for t in THRESHOLDS:
                if e>t:
                    demand["excess",t].append((e-t)*z)


def groups(p):
    assert not p.light
    demand=defaultdict(list)
    loads=defaultdict(list)
    for g,(a,A) in enumerate(catalog()):
        simple_face(p,g,a,A,demand,loads)
    d={k:sumrow(x) for k,x in demand.items()}
    budget=vertex_side(p)
    p.registry="group_marginals"
    R=range(1,p.n-1)
    def total(*tag):
        return sumrow(p.corner[(r,*tag)] for r in R)
    Q4=sumrow(p.V[join("quadrilaterals",r)] for r in R)
    silent=sumrow(p.V[join("silent",r)] for r in R)
    T3=sumrow(p.V[join("triangles",r)] for r in R)
    p.identity("group_axes",d["axis"],p.n*p.total)
    p.identity("group_edges",d["edge"],p.edges)
    p.identity("group_triangles",d["triangle"],T3)
    p.identity("group_heavies",d["heavy"],p.hidden)
    p.ge("group_load_price",(11*(p.n//2)+4*(p.n%2))*p.total-9*T3-4*p.hidden)
    for key,v in d.items():
        if type(key)==tuple and key[1] in ("edge","heavy","other","energy"):
            p.ge(join("group_forced",*key),budget.get(key,Row())-v)
    p.ge("group_schur",budget["schur"]-d["schur"])
    p.ge("group_single",d["single"]-budget["single"])
    p.ge("group_isolated",d["isolated"]-budget["isolated"])
    p.ge("group_finite",d["finite_remaining"]-4*silent)
    p.ge("group_bond",total("bond")-d["bond"]-Q4+silent)
    for t in (2,3,7):
        p.ge(join("group_path",t),total("near",t)-d["near",t]-(Q4 if t==7 else Row()))
    for j,t in enumerate(THRESHOLDS):
        p.ge(join("group_excess",j),total("excess",t)-d["excess",t]
            -max(Z,Q(1,6)-t)*(Q4-silent)-max(Z,Q(1,26)-t)*silent)
    # Each simplex occupies a distinct subset of the n axes at each vertex.
    for a in range(2,5):
        p.ge(join("simplex_load",a),(p.n//a)*p.total-sumrow(q for r in range(a,5) for q in loads[r]))
    return d


def compile_model(n,mode):
    p=am.compile_model(n,False,mode)
    walks.add_count(p)
    groups(p)
    return p


def export(p):
    P,obj=p.finish()
    P["metadata"].update(uniform_strengthening_level=p.level+2,actual_polytope_lift=DESCRIPTION)
    # The incidence coordinates for isolated edges have the fewest local constraints.
    P["variables"]=sorted(P["variables"],key=lambda s:0 if s.startswith("side_") else 1)
    return P,obj


def measured_groups(fixture,F,V,G,f,H,delta,d):
    """Locate each maximal group geometrically and allocate its measured walk weights."""
    cache={}
    def z2(I):
        L=tuple(sorted(I))
        if L not in cache:
            if not L:
                cache[L]=delta
            else:
                C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
                cache[L]=delta+sum((C[i][j]*f[u]*f[v]/2 for i,u in enumerate(L)
                                    for j,v in enumerate(L)),F(0))
        return cache[L]
    def label(i,j):
        if i==j:
            return 1
        x=-G[i][j]
        if (x-2).sign()>0:
            return 0
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        assert x*x==1+x
        return 5
    titles={t:j for j,t in enumerate(catalog())}
    def core_key(S,R):
        a=len(S)-1
        for k in range(5-a):
            for K in combinations(R,k):
                nodes=(*S,*K)
                A=tuple(tuple(label(i,j) for i in nodes) for j in nodes)
                B,perm=choose_key(A,tuple(range(a+1)))
                if (a,B) in titles:
                    return titles[a,B],tuple(nodes[j] for j in perm[:a+1])
        raise ValueError((S,R))
    faces=defaultdict(set)
    for v,I in enumerate(V):
        assert z2(I)==H[v]
        J=set(I)
        blocks=defaultdict(list)
        for i in I:
            B,=[set(B) for B in V if B!=I and J-{i}<=set(B)]
            h,=B-J
            blocks[h].append(i)
        for h,L in blocks.items():
            assert 1<=len(L)<=4
            S=tuple(sorted([*L,h]))
            R=tuple(sorted(J-set(L)))
            faces[S,R].add(v)
    count=Counter()
    active=set()
    for (T,R),vertices in faces.items():
        a=len(T)-1
        count[a]+=1
        assert len(vertices)==a+1
        assert {frozenset(V[k]) for k in vertices}=={frozenset(R)|(frozenset(T)-{j}) for j in T}
        g,S=core_key(T,R)
        active.add(g)
        values={}
        for J in walks.subsets(tuple(range(a+1))):
            if len(J)==a+1:
                continue
            val=z2((*R,*(S[j] for j in J)))-sum((v for B,v in values.items() if set(B)<=set(J)),F(0))
            assert val.sign()>=0
            d[weight_key(g,J)]+=val
            values[J]=val
    assert sum(a*(a+1)*n//2 for a,n in count.items())==164
    assert sum(comb(a+1,3)*n for a,n in count.items())==132
    return dict(group_count=dict(count),measured_templates=len(active),catalog_size=len(titles),
                all_template_counts=dict(Counter(a for a,A in titles)))


def measured_control(fixture):
    from .compact_all_vertices import bracket
    from .compact_angular_model import near_heavy,match_components,realize,degrees
    from .compact_distances import code
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    f=[-dot(z,y) for y in walls]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    n=8
    program=compile_model(n,2)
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
    group=measured_groups(fixture,F,V,G,f,H,delta,d)
    return dict(groups=group,measured8=realize(program,F,d,total),
                components=dict(hist),incidences=sum(m*w for m,w in seen.items()))
