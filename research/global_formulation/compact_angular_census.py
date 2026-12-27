"""The constant part of the face weights and the shared retaining component count."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
from math import comb
from . import compact_angular_model as am,compact_angular_groups as gr
from . import compact_angular_images as im,compact_angular_branches as branch
from . import compact_angular_sizes as kind,compact_angular_speed as speed
from . import compact_angular_completion as comp,compact_angular_covariance as cov
from . import compact_angular_extension as ex,compact_angular_walks as walks
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_census.md"
summ=gr.sumrow


def ranks(p):
    """d[c,T] is delta times the number of occurrences, on the same scale as m."""
    p.registry="ordinary_counts"
    population={}
    copies={}
    pairs={}
    caps=defaultdict(list)
    for c,types in p.classes.items():
        population[c]=p.cm[c]-summ(p.pop[c,T][1] for T in types)
        for T in types:
            m,e=p.pop[c,T]
            copies[c,T]=m-e-summ(p.mark[c,V,T] for V in types if (c,V,T) in p.pair)
            for i,j in combinations(range(T[1]),2):
                caps[kind.category(c,T,i,j)[0]].append(copies[c,T])
        for T,U in combinations_with_replacement(types,2):
            if (c,T,U) not in p.pair:
                continue
            tag=join(c,T,U)
            q=pairs[c,T,U]=pairs[c,U,T]=p.pos("ordinary_pair",tag)
            avail=p.pair[c,T,U]-p.mark[c,T,U]-p.mark[c,U,T]
            p.ge(join("ordinary_pair_cap",tag),avail-q)
            for a,i in am.freq(T).items():
                for b,j in am.freq(U).items():
                    caps[kind.outside(c,a,b)].append((HALF if T==U else O)*i*j*q)
        for T in types:
            V=[U for U in types if (c,T,U) in pairs]
            p.identity(join("ordinary_pair_count",c,T),summ(pairs[c,T,U] for U in V),(c-1)*copies[c,T])
            p.identity(join("ordinary_pair_rank",c,T),summ(U[1]*pairs[c,T,U] for U in V),(p.n-T[1])*copies[c,T])
    return population,copies,pairs,{k:summ(v) for k,v in caps.items()}


def face_count(U,A,S,q,missing):
    """Components after retaining precisely those sides not indexed by missing."""
    J=[i for i in S if i not in missing]
    return q+len(J)-sum(len(U[i][i][1][1]) for i in J)-sum(A[i][j]!=2 for i,j in combinations(J,2))


def possibilities(n,U,P,A,capacities,reps):
    S=tuple(range(len(P)))
    for q in branch.check(n,U,P)[0]:
        # Demand only components that can occur at this number of parts.
        hrows=[]
        choice=True
        for h in S:
            c=face_count(U,A,S,q,{h})
            if not 1<=c<=n:
                choice=False
                break
            pool={}
            for i in S:
                if i!=h:
                    J,L=im.cases(P,h,i)
                    pool[i]={(T,r) for T,r in im.roots(P,h,i,reps) if T[1]<=n-c+1 and (c>1 or T[1]==n)}
                    if not pool[i]:
                        choice=False
            corners={}
            for i,j in combinations(pool,2):
                r=face_count(U,A,S,q,{h,i,j})
                keys={(r,*b) for b in im.corners(P,h,i,j)[0] if (r,*b) in capacities}
                if not keys:
                    choice=False
                corners[i,j]=tuple(sorted(keys))
            hrows.append((c,pool,corners))
        if choice:
            yield q,hrows


def prices(p,k,U):
    lo,hi=cov.response(cov.entry_tokens(U))
    S=range(len(U))
    def trace(M,rounder):
        return summ(rounder((1 if i==j else 2)*M[i][j])*p.V[im.qname(k,i,j)]
                    for i,j in combinations_with_replacement(S,2))
    return trace(lo[()],down),trace(hi[()],up)


def share(p,index,cap):
    ids=ex.representatives(p.n)
    ledger=defaultdict(list)
    grouped=defaultdict(list)
    count=Counter()
    for g,U,P in comp.completions(p.n):
        k=index[g,U]
        a,A=gr.catalog()[g]
        p.registry=join("ordinary_shape",k)
        l,u=prices(p,k,U)
        terms=[]
        for q,rows in possibilities(p.n,U,P,A,cap,ids):
            d=p.pos("ordinary",k,q)
            s=p.pos("baseheight",k,q)
            count["splits"]+=1
            p.ge(join("ordinary_cap",k,q),s-d)
            terms.append(s)
            grouped[g].append(s)
            for h,(c,pool,corners) in enumerate(rows):
                ledger["groups",c,a].append(d)
                for i,roots in pool.items():
                    if len(roots)==1:
                        T,b=next(iter(roots))
                        ledger["axis",c,T,b].append(d)
                        ledger["energy",c,T,b].append(s-d)
                        # Different marked components give ordered pairs of copies.
                        J,_=im.cases(P,h,i)
                        for K,V in P[h]:
                            if J==K:
                                continue
                            other={R for R,L in V}
                            if len(other)==1:
                                ledger["partners",c,T,b,next(iter(other))].append(d)
                for (i,j),keys in corners.items():
                    for key in keys:
                        ledger["possible",key].append(d)
                    if len(keys)==1:
                        ledger["forced",keys[0]].append(d)
                        ledger["base",keys[0]].append(s)
                    r=keys[0][0]
                    ledger["triangle",r].append(d)
        p.ge(join("ordinary_shape_lower",k),summ(terms)-l)
        p.ge(join("ordinary_shape_upper",k),u-summ(terms))
        if not terms:
            vanish=[p.V[im.qname(k,i,j)] for i,j in combinations_with_replacement(range(a+1),2)]
            for i,j in combinations(range(a+1),2):
                if join("shape_excess",k,i,j) in p.V:
                    vanish.append(p.V[join("shape_excess",k,i,j)])
            p.ge(join("ordinary_shape_vanish",k),-summ(vanish))
            count["empty"]+=1
        else:
            count["active"]+=1
    for g,(a,A) in enumerate(gr.catalog()):
        if a>=2:
            p.identity(join("ordinary_group",g),summ(grouped[g]),p.V[gr.weight_key(g,())])
    return {k:summ(v) for k,v in ledger.items()},dict(count)


def margins(p,pop,copies,pairs,ledger):
    reps=ex.representatives(p.n)
    for c,types in p.classes.items():
        for b in range(2,5):
            p.ge(join("ordinary_groups",c,b),(p.n//b)*pop[c]-
                 summ(ledger.get(("groups",c,a),Row()) for a in range(b,5)))
        p.ge(join("ordinary_directions",c),p.n*pop[c]-
             summ(a*ledger.get(("groups",c,a),Row()) for a in range(2,5)))
        for T in types:
            for i,m in Counter(reps[T].values()).items():
                tag=join(c,T,i)
                d=copies[c,T]
                z=p.pop[c,T][0]
                x=summ(p.V[join("axis",c,T,j)] for j,u in reps[T].items() if u==i)
                used=ledger.get(("axis",c,T,i))
                if used is not None:
                    p.ge(join("ordinary_axis",tag),m*d-used)
                    p.ge(join("ordinary_energy",tag),m*(z-d)-x-ledger["energy",c,T,i])
                for U in types:
                    val=ledger.get(("partners",c,T,i,U))
                    if val is not None:
                        p.ge(join("ordinary_partner",tag,U),m*pairs.get((c,T,U),Row())-val)


def polygons(p,cap,ledger):
    cells=defaultdict(list)
    p.registry="ordinary_polygons"
    for key,q in cap.items():
        r,label,d,t=key
        tag=join(*key)
        x=p.pos("ordinary_tri",tag)
        y=p.pos("ordinary_quad",tag)
        p.ge(join("ordinary_long",tag),q-x-y)
        p.ge(join("ordinary_tri_required",tag),x-ledger.get(("forced",key),Row()))
        p.ge(join("ordinary_tri_possible",tag),ledger.get(("possible",key),Row())-x)
        p.ge(join("ordinary_base",tag),p.V[join("size_z",3,tag)]-ledger.get(("base",key),Row()))
        for j,v in ((3,x),(4,y),(5,q-x-y)):
            p.ge(join("ordinary_weight",j,tag),p.V[join("size_z",j,tag)]-v)
        cells[r,"triangle"].append(x)
        cells[r,"quad"].append(y)
        if label>2:
            cells[r,"bonded"].append(y)
        if 0<d<=7:
            cells[r,"path"].append(y)
    poly=[]
    for r in range(1,p.n-1):
        T=summ(cells[r,"triangle"])/3
        Q4=summ(cells[r,"quad"])/4
        R=p.pos("ordinary_silent",r)
        B=summ(cells[r,"bonded"])
        p.identity(join("ordinary_tri_total",r),3*T,ledger.get(("triangle",r),Row()))
        p.ge(join("ordinary_quad_path",r),summ(cells[r,"path"])-Q4)
        p.ge(join("ordinary_quad_bond",r),B-Q4+R)
        p.ge(join("ordinary_quad_bond4",r),4*(Q4-R)-B)
        p.ge(join("ordinary_quad_silent",r),p.V[join("silent",r)]-R)
        p.ge(join("ordinary_quad_visible",r),p.V[join("quadrilaterals",r)]-p.V[join("silent",r)]-Q4+R)
        poly.append(2*T+Q4)
    q=8*summ(poly)-(p.n*(p.n-6)+5*(p.n%2))*p.obj
    whole,=[b["entries"][0][0] for b in p.B if b["name"]=="walk_height_count"]
    p.ge("ordinary_count",q)
    p.ge("ordinary_nonempty_walk_count",whole-q)


def add(p,index):
    pop,copies,pairs,cap=ranks(p)
    assert set(cap)==set(kind.capacities(p))
    ledger,stats=share(p,index,cap)
    margins(p,pop,copies,pairs,ledger)
    polygons(p,cap,ledger)
    return stats


def make(n,mode):
    p=kind.make(n,mode)
    speed.add(p)
    index=im.add(p)
    add(p,index)
    return p


def finish(p):
    P,obj=speed.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+8)
    names=("ordinary_","baseheight_")
    P["variables"]=sorted(P["variables"],key=lambda k:0 if k.startswith(names) else 1)
    return P,obj


def measure(fixture,p,F,d,index):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    ts=sorted(set(T for group in p.classes.values() for T in group))
    corners=defaultdict(list)
    for I in V:
        chosen=am.match_components(I,G,ts)
        c=len(chosen)
        seq=[T for T,L in chosen]
        for T,U in combinations_with_replacement(p.classes[c],2):
            if seq.count(T) and seq.count(U):
                n=seq.count(T)*(seq.count(U)-int(T==U))
                if n:
                    d[join("ordinary_pair",c,T,U)]+=n*delta
        items={s:(k,T,j,am.degrees(T)[j]) for k,(T,L) in enumerate(chosen) for j,s in enumerate(L)}
        for i,j in combinations(I,2):
            a,T,u,b=items[i]
            h,W,v,k=items[j]
            key=kind.category(c,T,u,v)[0] if a==h else kind.outside(c,b,k)
            corners[tuple(sorted(set(I)-{i,j}))].append(key)
    sizes=Counter()
    for P in corners.values():
        sizes[len(P)]+=1
        if len(P) in (3,4):
            for cell in P:
                d[join("ordinary_tri" if len(P)==3 else "ordinary_quad",*cell)]+=delta
            if len(P)==4 and all(cell[1]==2 for cell in P):
                d[join("ordinary_silent",P[0][0])]+=delta
    faces=0
    for g,U,S,R in comp.measured_sides(G,V):
        k=index[g,U]
        count=len(am.match_components(R,G,ts))
        C=fixture.inverse([[G[i][j]/2 for j in R] for i in R],F)
        f=[-dot(z,walls[i]) for i in R]
        value=delta+sum((C[i][j]*f[i]*f[j]/2 for i in range(len(R)) for j in range(len(R))),F(0))
        d[join("baseheight",k,count)]+=value
        d[join("ordinary",k,count)]+=delta
        faces+=1
    assert sum(sizes.values())==316 and faces==18
    return dict(vertices=len(V),face_counts=dict(sizes),marked_simplexes=faces)


def measured_control(fixture):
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
    stats['domain']=add(p,index)
    stats['census']=measure(Replay,p,F,d,index)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
