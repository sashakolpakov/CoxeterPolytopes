"""Packing short groups with a common square class at a vertex."""
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from . import compact_angular_conjugates as gal,compact_angular_separators as path
from . import compact_angular_common as common,compact_angular_directions as dr
from . import compact_angular_sizes as kind
from . import compact_angular_model as am,compact_angular_groups as gr
from . import compact_angular_images as im,compact_angular_moments as mixed
from . import compact_angular_matching as mat,compact_angular_transport as tr
from . import compact_angular_completion as comp,compact_angular_dual as cert
from .compact_distances import Row,O,Z,root
from .compact_angular_model import join,up,down

DESCRIPTION="research/global_formulation/compact_angular_classes.md"
summ=gr.sumrow
CAP=Q(9,10)
TARGETS=(O,Q(3,2),Q(3),Q(10))


@lru_cache(100000)
def nearby(n,k,t,u,l,h):
    """Determine a height only when the admissible matches agree."""
    vals=gal.single_heights(n,k,t,u)
    if not vals:
        return None
    b=gal.diagonal(u)
    W=set()
    for g in vals:
        z=gal.add(gal.ONE,gal.prod(g,b))
        if gal.rational(z,l)>=0 and (h is None or gal.rational(z,h)<=0):
            W.add(g)
    if len(W)==1:
        return next(iter(W))
    return None


def add_singles(p,k,graph,back,order,data):
    for t,V in graph.items():
        if not V:
            continue
        heights={u:nearby(p.n,k,t,u,l,h) for u,(l,h,*rest) in V.items()}
        vals=set(heights.values())
        z,x,_=tr.read(p,order[k],t)
        if len(vals)==1:
            g=next(iter(vals))
            if g is not None and gal.rational(g,1)<=0:
                data[g].append((1,z+x,((t,x),),False))
            continue
        # If only the reverse end forces the pairing, use its reverse
        # observation as the weight of this end. Do not also use the row.
        for u,g in heights.items():
            if len(back[u])==1 and g is not None and gal.rational(g,1)<=0:
                z,_,x=tr.read(p,order[mat.reverse(k)],u)
                data[g].append((1,z+x,((t,x),),False))


def occurrences(p):
    data=defaultdict(list)
    reps=mat.ex.representatives(p.n)
    order={k:i for i,k in enumerate(mat.ex.template_list())}
    for k,r,L,R,_ in common.graph(p.n):
        add_singles(p,k,L,R,order,data)
        if k!=r:
            add_singles(p,r,R,L,order,data)
    for k,(b,U,P) in enumerate(comp.completions(p.n)):
        H=gal.group_heights(U)
        if not any(g and gal.rational(g,O)<=0 for g in H):
            continue
        M=dr.images(p,k,U)
        for h,g in enumerate(H):
            if g is None or gal.rational(g,O)>0:
                continue
            a=len(H)-1
            m=dr.vertex(M,h)[0]
            obs=[]
            _,l,u,bound,_=dr.effects(U,P)[h]
            exclusive=gal.rational(g,bound)<0
            for i in range(a+1):
                if h==i:
                    continue
                options=im.roots(P,h,i,reps)
                if len(options)==1:
                    t=next(iter(options))
                    x=summ(v[0] for B,v in M.items() if h not in B and i in B)
                    obs.append((t,x))
            data[g].append((a,m,tuple(obs),exclusive))
    return dict(data)


def classes(data):
    """First separate signs, then square classes of heights up to 9/10."""
    parts=defaultdict(list)
    for g in sorted(data):
        if gal.rational(g,CAP)>0:
            continue
        choices=parts[gal.fingerprint(g)]
        for L in choices:
            if gal.square_root(gal.prod(g,L[0])) is not None:
                L.append(g)
                break
        else:
            choices.append([g])
    return tuple(tuple(v) for rows in parts.values() for v in rows)


def conflicts(G):
    """A deterministic cover of incompatible pairs by cliques."""
    graph={g:set() for g in G}
    for a,b in combinations(G,2):
        if not gal.compatibility(a,b):
            graph[a].add(b)
            graph[b].add(a)
    found=set()
    for a in G:
        for b in sorted(graph[a]):
            if b<a or any(a in V and b in V for V in found):
                continue
            S={a,b}
            joint=graph[a]&graph[b]
            while joint:
                c=max(joint,key=lambda v:(len(joint&graph[v]),v))
                S.add(c)
                joint&=graph[c]
            assert all(y in graph[x] for x,y in combinations(S,2))
            found.add(frozenset(S))
    return sorted(tuple(sorted(t)) for t in found)


def envelope(p,tag,B,G,mass):
    any_use=0
    seen=set()
    for s in range(1,8):
        ratio={}
        for g in G:
            a=gal.conj(g,s)
            ratio[g]=gal.scale(a,gal.sign(a))
        for t in TARGETS:
            high=tuple(g for g in G if gal.sign(gal.sub(ratio[g],gal.prod(gal.vec(t),g)))>0)
            if not high:
                continue
            low=tuple(g for g in G if g not in high and
                      gal.sign(gal.sub(gal.prod(gal.vec(t),ratio[g]),g))>=0)
            key=high,low
            if key in seen:
                continue
            seen.add(key)
            lhs=summ(mass[g,0] for g in high)+summ(mass[g,1] for g in low)/p.n
            p.ge(join("field_ratio",tag,any_use),B-lhs)
            any_use+=1
    return any_use


def packing(p,idx,G,D,B,mass):
    ranks=defaultdict(list)
    seen={}
    exclusive=[]
    for number,g in enumerate(G):
        u=p.pos("field_seen",idx,number)
        seen[g]=u
        m,r=mass[g,0],mass[g,1]
        p.ge(join("seen_max",idx,number),B-u)
        p.ge(join("seen_marked",idx,number),p.n*u-r)
        if not gal.compatibility(g,g):
            p.ge(join("seen_unique",idx,number),u-m)
        for a,v,obs,alone in D[g]:
            if alone:
                exclusive.append(v)
            ranks[a].append(v)
    if exclusive:
        p.ge(join("field_limit",idx),B-summ(exclusive))
    p.ge(join("field_rank",idx),p.n*B-summ(mass[g,1] for g in G))
    for a in sorted(ranks):
        if a<=1:
            continue
        p.ge(join("field_occurrence",idx,a),(p.n//a)*B-summ(v for b in ranks if b>=a for v in ranks[b]))
    cliques=conflicts(G)
    for j,K in enumerate(cliques):
        p.ge(join("field_exclusive",idx,j),B-summ(seen[g] for g in K))
    return len(cliques)


def fraction(T,i):
    if T==am.BIG:
        return Q(1,2)
    return down(1/sum(cert.data_at(T)[3][i],Z))


def resources(p,cls,D,C):
    reps=mat.ex.representatives(p.n)
    limits=defaultdict(list)
    book={}
    for idx,G in enumerate(cls):
        B=C[idx]
        terms=defaultdict(lambda:[[],[]])
        for g in G:
            for a,m,obs,alone in D[g]:
                for t,x in obs:
                    terms[t][0].append(m)
                    terms[t][1].append(x)
        # Keep all occurrences of each forced type, even at vertices
        # where only one of its marked nodes carries a known height.
        population=[]
        cost=[]
        for T in sorted({t[0] for t in terms}):
            N=p.pos("field_component",idx,T)
            E=p.pos("field_energy",idx,T)
            book[idx,T]=N,E
            limits[T,0].append(N)
            limits[T,1].append(E)
            limits[T,2].append(N-E)
            p.ge(join("field_local",idx,T),N-E)
            p.ge(join("field_copies",idx,T),(p.n//T[1])*B-N)
            population.append(T[1]*N)
            cost.append(E)
            pack=[]
            for i in sorted(set(reps[T].values())):
                if (T,i) not in terms:
                    continue
                a=sum(j==i for j in reps[T].values())
                v,x=map(summ,terms[T,i])
                p.ge(join("field_axes",idx,T,i),a*N-v)
                p.ge(join("field_expense",idx,T,i),a*E-x)
                pack.append(fraction(T,i)*x)
            p.ge(join("field_square",idx,T),E-summ(pack))
        p.ge(join("field_total",idx),p.n*B-summ(population))
        p.ge(join("field_budget",idx),B-summ(cost))
    for T in sorted({T for T,j in limits}):
        m,e=(summ(v[j] for (c,U),v in p.pop.items() if T==U) for j in (0,1))
        for j,x in enumerate((m,e,m-e)):
            p.ge(join("field_shared",T,j),x-summ(limits[T,j]))
    return book


def add(p):
    p.registry="height_classes"
    data=occurrences(p)
    mass={(g,j):summ((a if j else 1)*v for a,v,obs,alone in row)
          for g,row in data.items() for j in (0,1)}
    cls=classes(data)
    C={idx:p.pos("field_population",idx) for idx in range(len(cls))}
    signs=defaultdict(list)
    for g in sorted(data):
        signs[gal.fingerprint(g)].append(g)
    S={}
    cnt=Counter(known_height_values=len(data),classes=len(cls),signs=len(signs),
                observed_groups=sum(map(len,data.values())))
    for idx,(f,G) in enumerate(signs.items()):
        b=S[f]=p.pos("field_sign",idx)
        p.ge(join("field_signatures",idx),p.n*b-summ(mass[g,1] for g in G))
        p.ge(join("field_lift",idx),b-summ(C[j] for j,L in enumerate(cls) if gal.fingerprint(L[0])==f))
        cnt["ratio_rows"]+=envelope(p,"sign"+str(idx),b,G,mass)
    p.ge("field_total_signatures",p.total-summ(S.values()))
    for idx,G in enumerate(cls):
        cnt["clique_rows"]+=packing(p,idx,G,data,C[idx],mass)
        cnt["ratio_rows"]+=envelope(p,str(idx),C[idx],G,mass)
    book=resources(p,cls,data,C)
    cnt["component_splits"]=len(book)
    return dict(cnt),cls,tuple(signs),tuple(book)


def make(n,mode):
    p=path.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=path.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+14)
    return P,obj


def measure(fixture,p,F,d,registry):
    stats,cls,signs,book=registry
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    def height(v,h):
        x=dot(rays[v],walls[h])
        b=x*x/(2*norms[v])
        return gal.add(gal.vec(b.a),gal.scale(gal.pack([0,0,0,0,1,0,0,0]),b.b.numerator,b.b.denominator))
    f=[-dot(z,w) for w in walls]
    old={g:(idx,j) for idx,L in enumerate(cls) for j,g in enumerate(L)}
    measured=Counter()
    for v,I in enumerate(V):
        P=set(I)
        items=set()
        for i in I:
            J,=[A for A in V if A!=I and P-{i}<=set(A)]
            h,=set(J)-P
            if (-G[i][h]-2).sign()<=0:
                items.add(height(v,h))
        compatible={gal.fingerprint(g) for g in items if gal.rational(g,1)<=0}
        assert len(compatible)<=1
        H=dot(rays[v],z)
        m=H*H/norms[v]
        if compatible and (s:=next(iter(compatible))) in signs:
            d[join("field_sign",signs.index(s))]+=m
            measured["sign_vertices"]+=1
        points={old[g] for g in items if g in old}
        if not points:
            continue
        idx,={a for a,b in points}
        d[join("field_population",idx)]+=m
        for i,j in points:
            d[join("field_seen",i,j)]+=m
        measured["class_vertices"]+=1
        for T,L in am.match_components(I,G,mat.ex.components(p.n)):
            if (idx,T) not in book:
                continue
            R=fixture.inverse([[G[i][j] for j in L] for i in L],F)
            e=sum((f[i]*f[j]*R[a][b] for a,i in enumerate(L) for b,j in enumerate(L)),F(0))
            d[join("field_component",idx,T)]+=m
            d[join("field_energy",idx,T)]+=e
            measured["component_observations"]+=1
    return dict(measured)


def measured_control(fixture):
    quad=path.quad
    speed,census=quad.speed,quad.census
    transport=tr
    matching=mat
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
    stats['domain']=quad.census.add(p,index)
    stats['census']=quad.census.measure(Replay,p,F,d,index)
    stats['pairs']=transport.add(p)
    stats['directions']=dr.add(p)
    stats['measurements']=dr.point_checks(Replay)
    stats['moments']=quad.mixed.add(p)
    stats['moments_measured']=quad.mixed.measure(Replay,p,F,d)
    stats['quad']=quad.add(p)
    stats['quad_measured']=quad.measure(Replay,p,F,d)
    stats['separators']=path.add(p)
    stats['separators_measured']=path.measure(Replay,p,F,d)
    stats['symbols']=path.symbolic()
    registry=add(p)
    stats['packing']=registry[0]
    stats['packing_measured']=measure(Replay,p,F,d,registry)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
