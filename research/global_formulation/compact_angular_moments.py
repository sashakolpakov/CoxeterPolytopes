"""The first and second moments of the same wall and edge heights."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_directions as dr,compact_angular_common as common
from . import compact_angular_transport as transport,compact_angular_speed as speed
from . import compact_angular_matching as mat,compact_angular_strips as strip
from . import compact_angular_model as am,compact_angular_dual as cert
from . import compact_angular_groups as gr,compact_angular_census as census
from . import compact_angular_images as im,compact_angular_sizes as kind
from . import compact_angular_branches as branch,compact_angular_completion as comp
from . import compact_angular_covariance as cov
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_moments.md"

summ=gr.sumrow
KEEP=1-Q(1,10**10)
SAMPLES=tuple(Q(j,20) for j in (1,3,5,7,9,11,14,17))


def first(p,c,T,m,e):
    n=T[1]
    I=range(n)
    if T==am.BIG:
        for i in I:
            v=p.pos("direct_first",c,T,i)
            yield v,v/KEEP
        return
    tag=join(c,T)
    W=[[p.V[join("wall",tag,min(i,j),max(i,j))] for i in I] for j in I]
    g=[p.pos("first",tag,i) for i in I]
    if p.level==2:
        p.psd(join("center_cov",tag),[[m]+g]+[[g[i]]+W[i] for i in I])
    v,V,K,R,_=cert.data_at(T)
    for i in I:
        # H f_i >= X_j f_i for every j, on the same occurrence.
        for j in I:
            p.ge(join("first_contact",tag,i,j),
                 g[i]-summ(down(KEEP*v[j][a])*W[i][a] for a in I))
    # The mean direction has a nonnegative combination of unit duals.
    # Use the sum of all directions as one explicit positive test.
    low=[summ(down(v[i][a])*g[a] for a in I) for i in I]
    high=[summ(up(V[i][a]/KEEP)*g[a] for a in I) for i in I]
    radius=root(sum(R[i][j] for i in I for j in I),True)
    for s in SAMPLES:
        p.ge(join("first_mean",tag,s.numerator,s.denominator),
             up(s*radius)*m+up(radius/s)*e-2*summ(low))
    yield from zip(low,high,strict=True)


def envelopes(p):
    by_root=defaultdict(lambda:[[],[],[],[],[]])
    counts=mat.ex.representatives(p.n)
    for (c,T),(m,e) in p.pop.items():
        p.registry=join("first",c,T)
        for i,(a,b) in enumerate(first(p,c,T,m,e)):
            tag=join(c,T,i)
            x=p.V[join("axis",tag)]
            t=p.V[join("turn",tag)]
            w=p.V[join("speed",tag)]
            p.ge(join("first_lower",tag),b-x)
            p.ge(join("first_turn",tag),t-a)
            for j,s in enumerate(SAMPLES):
                p.ge(join("first_square",tag,j),s*s*m+x-2*s*a)
                p.ge(join("turn_square",tag,j),s*s*m+w-2*s*t)
            for target,value in zip(by_root[T,counts[T][i]],(a,b,t,w,x),strict=True):
                target.append(value)
    return {t:tuple(map(summ,V)) for t,V in by_root.items()}


def cell_prices(l,u):
    """Coefficients of a linear bound in m, x, y. Bounds enclose tanh L."""
    assert 0<=l<=u<=1 and u>0
    # A=HX, r=X/H. r <= t <= u, y/m=(t-r)^2/(1-t^2).
    # The lower bound r>=x/mu and two supports use the same measurements.
    high=(u/2,1/(2*u),-(1/u-u)/2)
    simple=(Z,1/u,Z)
    low=(l/2,1/u-l/(2*u*u),-(1/l-l)/2) if l else simple
    # A+B=t*(m+y) and an upper bound on B, with m'=m-x+y.
    both=(l-u/2,(1/u)/2,l-(u+1/u)/2)
    return tuple(tuple((up if x==3 else down)(v) for v in row)
                 for x,row in enumerate((simple,low,both,high)))


def rate(l,u):
    return down(root(l)),up(root(u,True))


def aggregate(p,tables,t,l,u,weights,forced):
    """Clip lower bounds to zero if the placement is only possible."""
    rows=cell_prices(l,u)
    z,x,y=weights
    m=(z[0]+x[0],z[1]+x[1])
    returns=[]
    for j,price in enumerate(rows):
        if not forced and j!=3:
            returns.append(Row())
            continue
        returns.append(summ(alpha*value[int((j==3)==(alpha>=0))]
                            for alpha,value in zip(price,(m,x,y),strict=True)))
    # Lower envelope for A, upper envelope, and the two speed margins.
    values=returns+[l*m[0] if forced else Row(),u*m[1],
                    down(l*l)*m[0] if forced else Row(),up(u*u)*m[1]]
    for target,v in zip(tables[t],values,strict=True):
        if v:
            target.append(v)





@lru_cache(None)
def hidden(P,h):
    """Components touching only h among the sides, invisible after deleting h."""
    S=range(len(P))
    def count(r,required,high):
        ans=Counter()
        for (D,L),num in branch.demands(P[r])[int(high)].items():
            if required<={i for i,v,m in L}:
                ans[D]+=num
        return ans
    all_h=Counter()
    for r in S:
        if r!=h:
            all_h|=count(r,{h},False)
    for j in S:
        if h!=j:
            r=next(i for i in S if i!=h and i!=j)
            all_h-=count(r,{h,j},True)
    return all_h


def extras(P,h,i):
    u=hidden(P,h).copy()
    for J,pool in P[h]:
        if i not in J and len(s:={T for T,L in pool})==1:
            u[next(iter(s))]+=1
    return u


def put(ledger,t,d,m,x):
    for D,b in d.items():
        if b:
            ledger[t,D][0].append(b*m)
            ledger[t,D][1].append(b*x)


def groups(p,tables,ledger):
    reps=mat.ex.representatives(p.n)
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        M=dr.images(p,k,U)
        for h,(speeds,gl,gu,low,charges) in enumerate(dr.effects(U,P)):
            for i,(l,u) in speeds.items():
                def place(B):
                    if h in B:
                        return None if i in B else 2
                    return int(i in B)
                weights=im.aggregate(M,place)
                opts=im.roots(P,h,i,reps)
                for t in sorted(opts):
                    aggregate(p,tables,t,*rate(l,u),weights,len(opts)==1)
                if len(opts)==1:
                    z,x,y=weights
                    put(ledger,next(iter(opts)),extras(P,h,i),z[0]+x[0],x[0])


def refined(p,k,r,rows,reverse,tables,ledger,order,seen):
    a,b=order[k],order[r]
    # Hall comparisons use the common graph with the newly inadmissible edges removed.
    left={t:transport.read(p,a,t) for t in rows}
    right={u:transport.read(p,b,u) for u in reverse}
    class Extra:
        @staticmethod
        def ge(name,q):
            if q and name not in seen:
                p.ge("common_"+name,q)
            elif q and q!=seen[name]:
                p.ge("common_"+name,q)
    transport.hall(Extra,a,b,rows,left,right)
    # A matching consumes entire other components at the starting vertex.
    for t,pairs in rows.items():
        z,x,y=left[t]
        tag=mat.name(a,*t)
        if not pairs:
            p.ge(join("common_empty",tag),-z-x-y)
            continue
        l=min(v[0] for v in pairs.values())
        u=max(v[1] for v in pairs.values()) if all(v[1] is not None for v in pairs.values()) else None
        lower,upper=rate(1-1/l,1-1/u if u else O)
        aggregate(p,tables,t,lower,upper,tuple((v,v) for v in left[t]),True)
        # The row minimum uses the forward observations. If a reverse
        # entry forces this row, pay its residual using the reversed data.
        base=None
        for s in pairs.values():
            terms=Counter(dict(s[2]))
            base=terms if base is None else base&terms
        put(ledger,t,base,z+x,x)
        for u0,item in pairs.items():
            if len(reverse[u0])==1:
                z0,y0,x0=right[u0]
                put(ledger,t,Counter(dict(item[2]))-base,z0+x0,x0)
        cost=down(root(l)-1)
        name=join("paired_sides",tag,0)
        row=x+y-cost*z
        if seen.get(name)!=row:
            p.ge("common_"+name,row)
        if u is not None:
            name=join("finite_partner",tag)
            row=(u-1)*z-x-y
            if seen.get(name)!=row:
                p.ge("common_"+name,row)


def edges(p,tables,ledger):
    order={k:i for i,k in enumerate(mat.ex.template_list())}
    seen={b["name"]:b["entries"][0][0] for b in p.B if len(b["entries"])==1}
    kept=Counter()
    for k,r,rows,reverse,stats in common.graph(p.n):
        kept.update(stats)
        refined(p,k,r,rows,reverse,tables,ledger,order,seen)
        if k!=r:
            refined(p,r,k,reverse,rows,tables,ledger,order,seen)
    for k,points in mat.indices(p.n).items():
        if k[0]!=1 or k[1][0][1]!=0:
            continue
        for t in points:
            l=mat.entry(p.n,k,t)[1]
            hi=strip.root_data(t)[2]
            prices=rate(max(l*l,1-1/hi),O)
            obs=transport.read(p,order[k],t)
            aggregate(p,tables,t,*prices,tuple((v,v) for v in obs),True)
    return dict(kept)


def pay(p,ledger):
    reps=mat.ex.representatives(p.n)
    for ((T,i),D),li in ledger.items():
        m,x=map(summ,li)
        a=sum(v==i for v in reps[T].values())
        keys=[c for c in p.classes if (c,T,D) in p.pair]
        mult=summ(p.pair[c,T,D] for c in keys)
        energy=summ(p.mark[c,T,D] for c in keys)
        p.ge(join("extra_mass",T,i,D),a*mult-m)
        p.ge(join("extra_axis",T,i,D),a*energy-x)


def add(p):
    margin=envelopes(p)
    tables=defaultdict(lambda:[[] for _ in range(8)])
    ledger=defaultdict(lambda:[[],[]])
    groups(p,tables,ledger)
    stats=edges(p,tables,ledger)
    pay(p,ledger)
    assert set(tables)<=set(margin)
    for t,(a,b,T,V,x) in margin.items():
        l,u,v,h,L,H,m,M=map(summ,tables[t])
        for j,z in enumerate((b-l,b-u,b-v,h-a,T-L,H-T,V-m,M-V)):
            p.ge(join("first_direction",*t,j),z)
    return dict(pressure_cells=len(ledger),rooted=len(margin),common=stats)


def make(n,mode):
    p=dr.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=dr.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+11)
    return P,obj



def qroot(x,keep=KEEP):
    """Return a rational in [KEEP sqrt(x), sqrt(x)] by exact comparisons."""
    assert x.sign()>0
    a,b=Z,O
    while (x-b*b).sign()>=0:
        a,b=b,2*b
    while (a*a-keep*keep*x).sign()<0:
        c=(a+b)/2
        if (x-c*c).sign()>=0:
            a=c
        else:
            b=c
    assert a>0 and (x-a*a).sign()>=0
    return a


def measure(fixture,p,F,d):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    f=[-dot(z,w) for w in walls]
    ts=sorted(set(T for group in p.classes.values() for T in group))
    counts=Counter()
    tangent=defaultdict(lambda:F(0))
    for index,(I,v,s) in enumerate(zip(V,rays,norms,strict=True)):
        q=dot(z,v)
        m=q*q/s
        H=qroot(m/2)
        data=am.match_components(I,G,ts)
        c=len(data)
        for T,L in data:
            for a,i in enumerate(L):
                j,=[j for j,B in enumerate(V) if index!=j and set(I)-{i}<=set(B)]
                b=dot(v,rays[j])
                t2=1-s*norms[j]/(b*b)
                t=qroot(t2,1-Q(1,10**20))
                assert (t2-t*t).sign()>=0 and (t-t2).sign()>=0
                tangent[c,T,a]+=m*t
            if T==am.BIG:
                C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
                for i in range(2):
                    w=sum((f[j]*C[i][a] for a,j in enumerate(L)),F(0))
                    x=w*w/(2*C[i][i])
                    d[join("direct_first",c,T,i)]+=qroot(m*x)
                    counts["dihedral_terms"]+=1
            else:
                for i,j in enumerate(L):
                    d[join("first",c,T,i)]+=H*f[j]
                    counts["wall_terms"]+=1
    assert sum(counts.values())==328
    # The earlier upper envelope on each turn need not satisfy the new
    # square. Recompute all moments and losses on these measured edges.
    for c,T in p.pop:
        mass=d[join("copies",c,T)]
        for i in range(T[1]):
            d[join("turn",c,T,i)]=tangent[c,T,i]
        for i,j in combinations(range(T[1]),2):
            _,k=mat.turn.row_targets(T,i,j)
            loss=mass*k-tangent[c,T,i]-tangent[c,T,j]
            d[join("loss",c,T,i,j)]=loss if loss.sign()>0 else F(0)
    counts["measured_turns"]=328
    return dict(counts)



def measured_control(fixture):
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
    stats['domain']=census.add(p,index)
    stats['census']=census.measure(Replay,p,F,d,index)
    stats['pairs']=transport.add(p)
    stats['directions']=dr.add(p)
    stats['measurements']=dr.point_checks(Replay)
    stats['moments']=add(p)
    stats['moments_measured']=measure(Replay,p,F,d)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
