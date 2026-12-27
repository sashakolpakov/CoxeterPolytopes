"""Shared frequencies, projection heights and corner counts of two groups.

A profile is an identification of the marks touched by two entering walls.
Only the connected system of their contacts is transported.
"""
from functools import lru_cache
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations,product
from . import compact_angular_squares as tw,compact_angular_crossings as crs
from . import compact_angular_balances as bal,compact_angular_network as net
from . import compact_angular_gale as gale,compact_angular_slots as slot
from . import compact_angular_census as census,compact_angular_model as am
from . import compact_angular_legs as leg,compact_angular_conjugates as alg
from . import compact_angular_groups as gr,compact_angular_sizes as kind
from . import compact_angular_matching as mat,compact_angular_transport as tr
from . import compact_angular_directions as dr,compact_angular_images as im
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down

DESCRIPTION="research/global_formulation/compact_angular_margins.md"
summ=gr.sumrow


def active(rows):
    return sum(T[1] for T,b,U,V in rows)


def classes(records):
    """The uniform frequency on a reversible connected system, up to one factor."""
    seen={}
    for r in sorted(records):
        if r in seen:
            continue
        todo=[r]
        seen[r]=O
        ok=True
        for v in todo:
            for u,c in Counter(records[v][1]).items():
                a=records[u][1].count(v)
                assert a
                b=c*seen[v]/a
                if u not in seen:
                    todo.append(u)
                    seen[u]=b
                elif seen[u]!=b:
                    ok=False
                assert active(v[2])==active(u[2])
        scale=sum(seen[x] for x in todo)
        if ok:
            yield {x:seen[x]/scale for x in todo}
        else:
            yield {}


def steps(n,key,r,items):
    """For each directed move, its speed and the resulting pair profile."""
    s,t,D,m=r
    if not 2<=m<=6:
        return
    for rows,next_item in ((D,t),(tw.transpose(D),s)):
        for j in tw.markings(rows,1,next_item[1]):
            W,l=tw.transition(rows,m,j)
            a=tw.identify(W,0)
            if a[0]<2 or a not in items:
                continue
            b=tw.identify(W,1)
            if b not in items:
                continue
            k,p=j
            T,d,U,V=rows[k]
            v=leg.differences((T,d,0,V))[1][p]
            speed=alg.div(next_item[1],v)
            assert alg.sign(speed)>0 and alg.rational(speed,1)<0
            yield tw.absolute(a,b,W,l),speed


def grouping(n,key):
    I,R,_=tw.profiles(n,key)
    items=set(I)
    action={}
    for r,(q,moves) in R.items():
        step=Counter(steps(n,key,r,items))
        assert Counter(x for (x,u),k in step.items() for _ in range(k))==Counter(moves)
        action[r]=step
    for r,K in action.items():
        assert all((r,u) in action[s] for s,u in K)
    for W in classes(R):
        for r,v in W.items():
            for (s,u),k in action[r].items():
                assert v*k==W[s]*action[s][r,u]
    return I,R,action


def values(u):
    l,h=leg.enclosure(u)
    assert 0<=l<1
    return max(Z,down(1-h)),down(O/root(1-l,True))


def assign(p,key,records,moves,stats):
    """Three measurements per profile, two of which scale with frequency."""
    out={}
    group={}
    for j,C in enumerate(classes(records)):
        if not C:
            stats["inconsistent"]+=1
            continue
        D=p.pos("profile_ordinary",key,j)
        B=p.pos("profile_base",key,j)
        p.ge(join("profile_common",key,j),B-D)
        group[j]=C
        for i,(r,f) in enumerate(C.items()):
            m=p.pos("profile_height",key,j,i)
            p.ge(join("profile_positive",key,j,i),m-f*B)
            out[r]=(f*D,f*B,m,j,i)
        stats["classes"]+=1
        stats["records"]+=len(C)
        for i,(r,f) in enumerate(C.items()):
            d,b,m,_,_=out[r]
            for k,(s,u) in enumerate(moves[r]):
                tag=join(key,j,i,k)
                l,c=values(u)
                rev=out[s][2]*(f/C[s])
                p.ge(join("profile_height_ratio",tag),rev-l*m)
                if r<=s:
                    p.ge(join("profile_distance",tag),m+rev-(1+c)*b)
                stats["moves"]+=1
    return out,group

def limits(n,items,profiles):
    # Distinct group occurrences may have equal records.
    I={s:i for i,s in enumerate(items)}
    K=[0]*len(items)
    for s,t,rows,m in profiles:
        K[I[s]]|=1<<I[t]
        K[I[t]]|=1<<I[s]
    orders=tuple(s[0] for s in items)
    prices=crs.tariffs(n,items,K)
    data=[]
    for s in items:
        V=tuple(net.active_bits(K[I[s]]))
        L=tuple(sum(1<<h for h,j in enumerate(V) if K[k]>>j&1) for k in V)
        G=tuple(items[j] for j in V)
        data.append([{t:v for t,v in zip(G,r,strict=True) if v}
                     for r in crs.tariffs(n-s[0],G,L)] if V else [])
    return prices,data


def partners(p,key,obs,items,profile,stats):
    """Charge the conditional populations of partners at every group."""
    n=p.n
    prices,local=limits(n,items,profile)
    adj=defaultdict(list)
    for (s,t,R,b),v in profile.items():
        adj[s].append((t,v))
        adj[t].append((s,v))
    for b,cap in enumerate([p.obj,p.total-p.obj]):
        for j,Y in enumerate(prices):
            r=summ(v*(obs[s][1] if b==0 else obs[s][-1]-obs[s][1])
                   for s,v in zip(items,Y,strict=True) if v)
            p.ge(join("available",key,b,j),cap-r)
    for idx,s in enumerate(items):
        _,d,z,m=obs[s]
        if not adj[s]:
            continue
        for j,Y in enumerate(local[idx]):
            used=[[],[],[]]
            for t,(a,b,w,k,i) in adj[s]:
                if t not in Y:
                    continue
                for H,v in zip(used,(a,w-a,b-a),strict=True):
                    H.append(Y[t]*v)
            for k,(cap,W) in enumerate(zip((d,m-d,z),used,strict=True)):
                if W:
                    p.ge(join("partner_choice",key,idx,j,k),cap-summ(W))
                    stats["partner_limits"]+=1


def potentials(items):
    sizes=sorted({s[0] for s in items})
    groups=[{s:s[0] for s in items},{s:1 for s in items},
            {s:s[0]*(s[0]-1)//2 for s in items}]
    groups.extend({s:1 for s in items if s[0]==b} for b in sizes)
    groups.extend({s:s[0] for s in items if s[0]>=b} for b in sizes[1:])
    for r in (1,2,3):
        groups.append({s:sum(int(4*max(Z,O-r*net.value("speed",u,True))) for _,_,u in leg.observation(s)[1])
                       for s in items})
    return groups


def squares(p,key,obs,items,profile,stats):
    """Conditional counts give the exact cross term for every pair of prices."""
    n=p.n
    pay=potentials(items)
    for i,Y in enumerate(pay):
        charges=set((s[0],v) for s,v in Y.items() if v)
        if not charges:
            continue
        R=[{0} for _ in range(n+1)]
        for v in range(n+1):
            for a,c in charges:
                if v>=a:
                    R[v].update(z+c for z in R[v-a])
        counts=sorted(R[n])
        trials=list(zip(counts,counts[1:]))
        if len(trials)>12:
            trials=[trials[int(j*(len(trials)-1)/11)] for j in range(12)]
        for h,cap in enumerate((p.obj,p.total-p.obj,p.total)):
            def value(d,m):
                return (d,m-d,m)[h]
            A=summ(c*value(obs[s][1],obs[s][-1]) for s,c in Y.items() if c)
            Q2=summ(c*c*value(obs[s][1],obs[s][-1]) for s,c in Y.items() if c)
            L=Q2+summ((2*Y[s]*Y[t])*value(d,m)
                       for (s,t,R,l),(d,b,m,j,k) in profile.items() if Y.get(s) and Y.get(t))
            if len(counts)==1:
                continue
            p.ge(join("corner_square_cap",key,i,h),counts[-1]*A-L)
            if h<2:
                for j,(x,y) in enumerate(trials):
                    p.ge(join("corner_square",key,i,h,j),L-(x+y)*A+x*y*cap)
                    stats["square_prices"]+=1
            if p.level==2:
                p.psd(join("corner_matrix",key,i,h),[[cap,A],[A,L]])
    # The three-mark family has the same population as the transverse second moment.
    if key=="three":
        for minimum in (3,4):
            for rate in (0,1,2):
                w=crs.charges(n,minimum,rate,obs)
                assert set(w)=={s for s in items if s[0]>=minimum}
                W=summ(v*v*obs[s][-1] for s,v in w.items() if v)
                W+=summ(2*w[s]*w[t]*r[2] for (s,t,A,m),r in profile.items() if w.get(s) and w.get(t))
                y=p.V[join("mark_second",minimum,rate)]
                p.identity(join("shared_pair_square",minimum,rate),W,y)

def reserves(p):
    """Group angular rows by the ambient label, path and angle interval."""
    n=p.n
    D=bal.ordinary(p)
    counts=defaultdict(list)
    for c,V in p.classes.items():
        for T in V:
            for i,j in combinations(range(T[1]),2):
                counts[kind.category(c,T,i,j)[0]].append(D[c,T][0])
            for U in V:
                if (c,T,U) not in p.pair:
                    continue
                for a,i in am.freq(T).items():
                    for b,j in am.freq(U).items():
                        counts[kind.outside(c,a,b)].append(HALF*i*j*D[c,T,U][0])
    result=defaultdict(list)
    for X in kind.capacities(p):
        r,a,l,k=X
        cat=X[1:]
        tag=join(*X)
        base=summ(counts[X])
        q=p.V[join("ordinary_quad",tag)]
        for h in (4,5):
            label=join(h,tag)
            d=q if h==4 else base-p.V[join("ordinary_tri",tag)]-q
            z=p.V[join("size_z",label)]
            m=z+p.V[join("size_b",label)]+p.V[join("size_c",label)]
            w=p.V[join("face_speed",label)]
            for j,v in enumerate((d,z-d,m-d,w,2*m-w)):
                result[h,*cat,j].append(v)
            if h==4:
                for j,v in enumerate((d,z-d)):
                    result["opposite",a,int(l!=0),j].append(v)
                    result["adjacent",a,int(l!=0),j].append(2*v)
                if a==2:
                    un=p.V[join("right_count",tag)]
                    ub=z-p.V[join("face_bonded",label)]
                    for j,v in enumerate((un,ub-un)):
                        result["no_bond",*cat,j].append(v)
                    for j,v in enumerate((d-un,z-ub-d+un)):
                        result["some_bond",*cat,j].append(v)
                    if l:
                        nu=p.V.get(join("lambert_count",tag),Row())
                        nz=p.V.get(join("lambert_mass",tag),Row())
                        for j,v in enumerate((nu,nz-nu)):
                            result["lambert",*cat,j].append(v)
                        for j,v in enumerate((un-nu,ub-un-nz+nu)):
                            result["multiple",*cat,j].append(v)
    return {k:summ(v) for k,v in result.items()}


def adjacent(rows,i,j,side):
    """Release i, acquire the exterior on side and read its angle with j."""
    a,b=j
    T,r,U,V=rows[a]
    L=(U,V)[side]
    label=min(5,dict(L).get(b,2))
    pos=any(i[0]!=a or i[1] not in tw.sh.paths(tw.sh.graph(T,r),b,l) for l,m in L)
    return label,int(pos)


def speeds(rows,side,g):
    S={}
    for a,b in tw.markings(rows,side,g):
        T,r,U,V=rows[a]
        drop=leg.differences((T,r,0,(U,V)[side]))[1][b]
        speed=alg.div(g,drop)
        S[a,b]=net.value("speed",speed),1-net.value("speed",speed,True)
    return S


def bill(p,key,profile,cap,stats):
    """A charged corner determines both partners uniquely."""
    need=defaultdict(list)
    for (s,t,R,l),(d,b,m,k,h) in profile.items():
        quad=set(tw.corners(R,l,s,t))
        x,y=speeds(R,0,s[1]),speeds(R,1,t[1])
        charge=(d,b-d)
        def mark(*tag):
            for j,v in enumerate(charge):
                need[*tag,j].append(v)
        for i,j in product(x,y):
            a,r=i
            c,u=j
            cat=kind.category(1,R[a][0],r,u)[0][1:] if a==c else (2,0,0)
            size=4 if (i,j) in quad else 5
            mark(size,*cat)
            need[size,*cat,2].append(m-d)
            for z in (0,1):
                need[size,*cat,3+z].append((x[i][z]+y[j][z])*m)
            stats["billed_corners"]+=1
            if size==5:
                continue
            e=adjacent(R,i,j,0)
            f=adjacent(R,j,i,1)
            g=min(5,l),int(l>2 or tw.sum_excluding(R,i,j)[2]!=alg.ZERO)
            mark("opposite",*g)
            mark("adjacent",*e)
            mark("adjacent",*f)
            if cat[0]!=2:
                continue
            if any(k[0]!=2 for k in (e,f,g)):
                mark("some_bond",*cat)
                continue
            mark("no_bond",*cat)
            if cat[1]:
                mark("multiple" if e[1] or f[1] or g[1] else "lambert",*cat)
    for k,V in need.items():
        p.ge(join("bill",key,*k),cap.get(k,Row())-summ(V))
        stats["bills"]+=1


def add(p,masses):
    cap=reserves(p)
    obs=crs.observations(p,masses)
    tables={}
    logs={}
    for key in ("three","near"):
        stats=Counter()
        p.registry=join("profiles",key)
        I,R,action=grouping(p.n,key)
        assert set(I)<=set(obs)
        rows,group=assign(p,key,R,action,stats)
        tables[key]=(set(I),rows,group)
        partners(p,key,obs,I,rows,stats)
        squares(p,key,obs,I,rows,stats)
        bill(p,key,rows,cap,stats)
        logs[key]=dict(stats)
    # The controls have exactly the same meaning on the intersection.
    i=0
    common=tables["three"][0]&tables["near"][0]
    ex,ey=(tables[k][1] for k in ("three","near"))
    for r in sorted(set(ex)|set(ey)):
        if r[0] in common and r[1] in common:
            x,y=(t.get(r,(Row(),)*3) for t in (ex,ey))
            for j in range(3):
                p.identity(join("shared_profile",i,j),x[j],y[j])
            i+=1
    logs["shared_profiles"]=i
    return tables,logs


def measure(fixture,p,F,d,tables):
    _,controls=tw.measured(fixture)
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    logs=Counter()
    for a,h,w,r in controls:
        I=V[a]
        # Components orthogonal to both exterior walls are fixed by the exchange.
        T={j for j in I if G[j][h].sign() or G[j][w].sign()}
        while True:
            Y=T|{j for j in I if any(G[j][k].sign() for k in T)}
            if Y==T:
                break
            T=Y
        assert len(T)==active(r[2])
        S=sorted(set(I)-T)
        C=fixture.inverse([[G[i][j]/2 for j in S] for i in S],F) if S else []
        f=[-dot(z,walls[i]) for i in S]
        b=delta+sum((C[i][j]*f[i]*f[j]/2 for i in range(len(S)) for j in range(len(S))),F(0))
        m=dot(z,rays[a])*dot(z,rays[a])/norms[a]
        for key,(items,rows,group) in tables.items():
            if r[0] in items and r[1] in items:
                _,_,_,j,i=rows[r]
                d[join("profile_ordinary",key,j)]+=delta
                d[join("profile_base",key,j)]+=b
                d[join("profile_height",key,j,i)]+=m
                logs[key]+=1
                logs["with_fixed"]+=int(bool(S))
    return dict(logs)


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    bal.add(p,masses)
    crs.add(p,masses)
    add(p,masses)
    return p


def finish(p):
    P,obj=crs.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+20)
    return P,obj


def measured_control(fixture):
    occ=net.occ
    path=occ.path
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
    registry=occ.add(p)
    stats['packing']=registry[0]
    stats['packing_measured']=occ.measure(Replay,p,F,d,registry)
    data,stats["network"],masses=net.add(p,registry)
    stats["net_measured"]=net.measure(Replay,p,F,d,data,masses)
    stats["net_symbolic"]=net.symbolic()
    stats["balance"],(base,areas)=bal.add(p,masses)
    stats["rectangles"]=bal.measure_rectangles(Replay,F,d,areas)
    stats["section_measured"]=bal.measure_speeds(Replay,p,F,d,base)
    stats["finite_symbolic"]=bal.symbolic(F)
    rates,stats["crossings"]=crs.add(p,masses)
    stats["crossings_measured"]=crs.measure(Replay,p,F,d,rates)
    tables,stats["profiles"]=add(p,masses)
    stats["profiles_measured"]=measure(Replay,p,F,d,tables)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
