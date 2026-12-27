"""A closing wall constrains every direction through the same vertex."""
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,permutations
from . import compact_angular_transport as transport,compact_angular_strips as strip
from . import compact_angular_matching as mat,compact_angular_speed as speed
from . import compact_angular_model as am,compact_angular_groups as gr
from . import compact_angular_images as im,compact_angular_sizes as kind
from . import compact_angular_census as census,compact_angular_branches as branch
from . import compact_angular_completion as comp,compact_angular_covariance as cov
from . import compact_angular_dual as cert,compact_endpoint_reach as core
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_directions.md"
summ=gr.sumrow


@lru_cache(None)
def orbit(T,i,j):
    """Ordered pair of distinct roots, up to the type's automorphisms."""
    A=comp.mark.labels(T)
    code=comp.rooted(A,i,j,set())
    return next((T,a,b) for a,b in permutations(range(T[1]),2)
                if comp.rooted(A,a,b,set())==code)


@lru_cache(None)
def cosine(T,i,j):
    return core.weight(5) if T==am.BIG else cert.data_at(T)[2][i][j]


@lru_cache(None)
def project(T,L):
    """For j off the marks, lower coefficients of the inverse-positive extension."""
    A=comp.mark.labels(T)
    R=tuple(i for i in range(T[1]) if i not in L)
    if not R:
        return {}
    if T==am.BIG:
        return {R[0]:(down(core.weight(5)),)}
    low,high=cert.Cpair(T)
    E=core.inverse(core.sub(A,R))
    return {j:tuple(down(root(low[i][i]/high[j][j])*
                     sum((E[r][s]*core.weight(A[b][i]) for s,b in enumerate(R)),Z))
                     for i in L) for r,j in enumerate(R)}


def speeds(L,H,h):
    """Lower and upper enclosures of the squared edge tangents at h."""
    W={}
    for i in range(len(L)):
        if i!=h:
            l=Z if not L[h][i] else max(Z,1-H[h][h]*H[i][i]/L[h][i]**2)
            u=1-L[h][h]*L[i][i]/H[h][i]**2
            assert 0<=l<=u<=1 and u
            W[i]=down(l),up(u)
    return W


@lru_cache(None)
def factors(profile):
    D,links=profile
    C=core.inverse(comp.mark.labels(D))
    return tuple(tuple((i,x) for i,v,m in links if (x:=C[v][r]*core.weight(m)))
                 for r in range(D[1]))


def prices(L,H,h,used):
    """Bound gamma_h squared from above and every exterior gamma squared below."""
    gl=down(1/H[h][h])
    gu=up(1/L[h][h]) if L[h][h] else None
    values=list(L[h])
    values.extend(sum((v*L[h][i] for i,v in r),Z) for r in used)
    low=down(min(values)**2/(4*H[h][h]))
    return gl,gu,low


@lru_cache(65536)
def balance(k,l,u,d):
    """If t_i^2 lies in [l,u] and t_i t_j >= k, bound t_i^2+t_j^2."""
    assert 0<=l<=u<=1 and u>0 and 0<=d<=1
    x=max(l,min(k,u))
    return max(l+d,down(x+k*k/x) if x else Z)


def marked(P,h,W,low):
    """Compulsory prices for each ordered pair orbit with first mark in this group."""
    ans=Counter()
    for J,options in P[h]:
        pooled=None
        for T,L in options:
            vals=Counter()
            outgoing=project(T,L)
            floors={r:max(low,down(sum((v/root(W[i][1],True) for i,v in zip(J,a,strict=True)),Z)**2))
                    for r,a in outgoing.items()}
            for i,a in zip(J,L,strict=True):
                l,u=W[i]
                for b in range(T[1]):
                    if b==a:
                        continue
                    key=orbit(T,a,b)
                    if b in L:
                        d=W[J[L.index(b)]][0]
                        q=l+d
                    else:
                        k=cosine(T,a,b)
                        d=max(floors[b],down(k*k/u))
                        q=balance(k,l,u,min(O,d))
                    vals[(0,*key)]+=d
                    vals[(1,*key)]+=q
            pooled=vals if pooled is None else pooled&vals
        assert pooled is not None
        ans.update(pooled)
    return ans





@lru_cache(2048)
def effects(U,P):
    tokens=cov.entry_tokens(U)
    L,H=(W[()] for W in cov.response(tokens))
    used=tuple(r for q in branch.candidates(P) if max(branch.charge(tokens,q))<1
               for r in factors(q))
    observations=[]
    for h in range(len(U)):
        W=speeds(L,H,h)
        gl,gu,low=prices(L,H,h,used)
        target=down(low/(1+low))
        charges=marked(P,h,W,target)
        observations.append((W,gl,gu,low,charges))
    return tuple(observations)


def images(p,k,U):
    """Read the common images already present in the parent model."""
    class View:
        level=1
        V=p.V

        @staticmethod
        def ge(name,q):
            pass

        @staticmethod
        def pos(*items):
            return p.V[join(*items)]
    return im.weights(View,k,U)


def vertex(W,h):
    return tuple(summ(v[t] for B,v in W.items() if h not in B) for t in (0,1))


def singletons(p,indices):
    """One best lower and upper length on each oriented singleton entry."""
    order={k:i for i,k in enumerate(mat.ex.template_list())}
    for k,rows in strip.table(p.n):
        for t,e in rows.items():
            if not e:
                continue
            l=min(v[0] for v in e.values())
            u=max(v[1] for v in e.values()) if all(v[1] is not None for v in e.values()) else None
            yield t,down(1-1/l),up(1-1/u) if u else O,transport.read(p,order[k],t)
    for k,points in indices.items():
        if k[0]==1 and k[1][0][1]==0:
            for t in points:
                w=mat.entry(p.n,k,t)[1]
                l=max(w*w,1-1/strip.root_data(t)[2])
                yield t,down(l),O,transport.read(p,order[k],t)


def single(p,pairs,rooted):
    for t,l,u,(z,x,y) in singletons(p,mat.indices(p.n)):
        T,a=t
        m=z+x
        for out,q in zip(rooted[t][:5],(l*m,u*m,m,x,y),strict=True):
            out.append(q)
        for b in range(T[1]):
            if b!=a:
                k=cosine(T,a,b)
                d=down(k*k/u)
                key=orbit(T,a,b)
                pairs[(0,*key)].append(d*m)
                pairs[(1,*key)].append(balance(k,l,u,min(d,O))*m)


def consume(p,k,g,U,P,pairs,rooted,reps,totals):
    a,A=gr.catalog()[g]
    M=images(p,k,U)
    for h,(W,gl,gu,low,charges) in enumerate(effects(U,P)):
        m,v=vertex(M,h)
        for key,value in charges.items():
            if value:
                pairs[key].append(value*m)
        for i,(l,u) in W.items():
            options=im.roots(P,h,i,reps)
            for t in sorted(options):
                if len(options)==1:
                    rooted[t][0].append(l*m)
                rooted[t][5].append(u*v)
        # For every mark in this group, every other direction is either in this
        # same group or has the common lower bound from the positive coefficients.
        outgoing=sum((W[i][0] for i in W),Z)
        totals["other"].append(((p.n-a)*a*down(low/(1+low))+(a-1)*outgoing)*m)
        for s in LEVELS:
            strong=low>=s
            smaller=gu is not None and gu<s
            if strong or smaller:
                totals["heights",s].append((p.n if strong and smaller else a)*m)





LEVELS=(Q(1,40),Q(1,20),Q(1,10),Q(3,20),Q(1,4),Q(1,3),HALF,Q(3,4),O,Q(3,2),Q(2))


def add(p):
    reps=mat.ex.representatives(p.n)
    pairs=defaultdict(list)
    rooted=defaultdict(lambda:[[] for _ in range(6)])
    totals=defaultdict(list)
    single(p,pairs,rooted)
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        consume(p,k,g,U,P,pairs,rooted,reps,totals)
    available=defaultdict(list)
    speeds=defaultdict(list)
    for c,T in p.pop:
        S=[p.V[join("speed",c,T,i)] for i in range(T[1])]
        for i,v in enumerate(S):
            speeds[T,reps[T][i]].append(v)
        for i,j in permutations(range(T[1]),2):
            s=orbit(T,i,j)
            available[(0,*s)].append(S[j])
            available[(1,*s)].append(S[i]+S[j])
    assert set(pairs)<=set(available) and set(rooted)<=set(speeds)
    for key,demand in pairs.items():
        p.ge(join("direction_min",*key),summ(available[key])-summ(demand))
    for t,V in speeds.items():
        l,u,m,x,y,w=map(summ,rooted[t])
        v=summ(V)
        p.ge(join("direction_required",*t),v-l)
        p.ge(join("direction_upper",*t),w+u-v)
        for j,(a,b,c) in enumerate(speed.TT[:8]):
            p.ge(join("direction_tangent",*t,j),w+a*m+b*x+c*y-v)
    allspeed=summ(v for a in speeds.values() for v in a)
    p.ge("direction_other",(p.n-1)*allspeed-summ(totals["other"]))
    for j,s in enumerate(LEVELS):
        p.ge(join("direction_separation",j),p.n*p.total-summ(totals["heights",s]))
    return dict(ordered_pairs=len(pairs)//2,rooted_directions=len(speeds),thresholds=len(LEVELS))


def make(n,mode):
    p=transport.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=transport.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+10)
    return P,obj


def point_checks(fixture):
    def sq(x):
        return x*x
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    old={(g,U):P for g,U,P in comp.completions(8)}
    ts=mat.ex.components(8)
    d=Counter()
    for g,U,S,R in comp.measured_sides(G,V):
        P=old[g,U]
        markedset=set(S)
        merged=set(R)|markedset
        for h,(W,gl,gu,low,charges) in enumerate(effects(U,P)):
            B=merged-{S[h]}
            v,=[j for j,I in enumerate(V) if set(I)==B]
            H=rays[v]
            x=sq(dot(H,walls[S[h]]))/(2*norms[v])
            assert (x-gl).sign()>=0 and (gu is None or (gu-x).sign()>=0)
            d['group_vertices']+=1
            speed={}
            for j in B:
                w,=[w for w,I in enumerate(V) if v!=w and B-{j}<=set(I)]
                i,=set(V[w])-B
                y=sq(dot(H,walls[i]))/(2*norms[v])
                t=speed[j]=1-norms[v]*norms[w]/sq(dot(H,rays[w]))
                if j in markedset:
                    assert i==S[h]
                    l,u=W[S.index(j)]
                    assert (t-l).sign()>=0 and (u-t).sign()>=0
                    d['measured_group_edges']+=1
                else:
                    assert i!=S[h] and (y-low).sign()>=0 and (t-y/(1+y)).sign()>=0
                    d['external_directions']+=1
            available=defaultdict(lambda:F(0))
            for T,L in am.match_components(V[v],G,ts):
                for a,b in permutations(range(T[1]),2):
                    i,j=L[a],L[b]
                    if i in markedset:
                        mark=orbit(T,a,b)
                        available[(0,*mark)]+=speed[j]
                        available[(1,*mark)]+=speed[i]+speed[j]
            for key,price in charges.items():
                assert (available[key]-price).sign()>=0,(g,h,key)
                d['local_pair_checks']+=1
    assert d['measured_group_edges']==296
    return dict(d)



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
    stats['directions']=add(p)
    stats['measurements']=point_checks(Replay)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
