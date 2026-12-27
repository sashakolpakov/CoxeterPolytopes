"""Shared simplex moments at all vertices. See compact_angular_images.md."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from collections import defaultdict,Counter
from . import compact_angular_groups as gr,compact_angular_model as am
from . import compact_angular_completion as comp,compact_angular_covariance as cov
from . import compact_angular_matching as mat,compact_angular_sizes as kind
from . import compact_angular_extension as ex,compact_angular_walks as walks
from .compact_distances import O,Z,Row
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_images.md"
CELL=("cellz","cellx","celly")
MEAS=("z","b","c")


def qname(k,i,j):
    return join("shape",k,min(i,j),max(i,j))


def matrix(p,k,m):
    p.registry=join("shape",k)
    S=range(m)
    for i,j in combinations_with_replacement(S,2):
        p.pos(qname(k,i,j))
    M=[[p.V[qname(k,i,j)] for j in S] for i in S]
    if p.level==2:
        p.psd(join("shape_cov",k),M)
    for i,j in combinations(S,2):
        for r,s in ((1,1),(2,1),(1,2)):
            p.ge(join("shape_square",k,i,j,r,s),r*r*M[i][i]+s*s*M[j][j]-2*r*s*M[i][j])
    return M


def weights(p,k,U):
    """Lower and upper positive linear images, with an independent excess per tail pair."""
    S=tuple(range(len(U)))
    M=matrix(p,k,len(S))
    J=tuple(combinations_with_replacement(S,2))
    def compute(C,rounding):
        return gr.sumrow(rounding((1 if i==j else 2)*C[i][j])*M[i][j] for i,j in J if C[i][j])
    lo,hi=cov.response(cov.entry_tokens(U))
    W={}
    for B,L in lo.items():
        a=compute(L,down)
        if hi[B] is None:
            a=a+p.pos("shape_excess",k,*B)
            b=a
        else:
            b=compute(hi[B],up)
        W[B]=a,b
    return W


def cases(P,h,i):
    for J,pool in P[h]:
        if i in J:
            return J,pool
    raise AssertionError((P,h,i))


def roots(P,h,i,reps):
    J,pool=cases(P,h,i)
    return {(D,reps[D][L[J.index(i)]]) for D,L in pool}


@lru_cache(None)
def pair_type(T,i,j):
    """Unordered pair of nodes up to label-preserving tree symmetry."""
    if i>j:
        return pair_type(T,j,i)
    A=comp.mark.labels(T)
    def code(a,b):
        return min(comp.rooted(A,a,b,set()),comp.rooted(A,b,a,set()))
    key=code(i,j)
    return next((T,a,b) for a,b in combinations(range(T[1]),2) if code(a,b)==key)


def corners(P,h,i,j):
    J,pool=cases(P,h,i)
    if j not in J:
        return {(2,0,0)},{None}
    data=[(T,L[J.index(i)],L[J.index(j)]) for T,L in pool]
    classes={kind.category(1,T,x,y)[0][1:] for T,x,y in data}
    roots={pair_type(T,x,y) for T,x,y in data}
    return classes,roots


def aggregate(W,place):
    rows=[[[],[]] for _ in MEAS]
    for B,(l,u) in W.items():
        d=place(B)
        if d is not None:
            rows[d][0].append(l)
            rows[d][1].append(u)
    return [(gr.sumrow(l),gr.sumrow(u)) for l,u in rows]


def emit(p,k,g,U,P,record,reps,ids):
    W=weights(p,k,U)
    a,A=gr.catalog()[g]
    S=tuple(range(a+1))
    for B,(l,u) in W.items():
        record["walk",gr.weight_key(g,B)].append((l,u))
    for h in S:
        for i in S:
            if h==i:
                continue
            K=ids[ex.rooted_key(a,A,h,i)]
            types=roots(P,h,i,reps)
            def axis(B):
                if h in B:
                    return None if i in B else 2
                return int(i in B)
            rows=aggregate(W,axis)
            for T,r in sorted(types):
                name=mat.name(K,T,r)
                for t,(l,u) in enumerate(rows):
                    record["axis",join(CELL[t],name)].append((l if len(types)==1 else Row(),u))
        for i,j in combinations([v for v in S if v!=h],2):
            keys,exact=corners(P,h,i,j)
            def corner(B):
                return None if h in B else int(i in B)+int(j in B)
            rows=aggregate(W,corner)
            for key in sorted(keys):
                for t,(l,u) in enumerate(rows):
                    record["class",key,t].append((l if len(keys)==1 else Row(),u))
            if len(exact)==1 and None not in exact:
                for t,(l,u) in enumerate(rows):
                    record["pair",next(iter(exact)),t].append((l,Row()))


def limits(p,tag,need,values,upper=True):
    l=gr.sumrow(x for x,y in values)
    u=gr.sumrow(y for x,y in values)
    if l:
        p.ge(join("shape_lower",tag),need-l)
    if upper:
        p.ge(join("shape_upper",tag),u-need)



def constraints(p,record,ids):
    for g,(a,A) in enumerate(gr.catalog()):
        if a<2:
            continue
        for B in walks.subsets(tuple(range(a+1))):
            if len(B)>a:
                continue
            name=gr.weight_key(g,B)
            limits(p,name,p.V[name],record.pop(("walk",name),[]))
    for k,options in mat.indices(p.n).items():
        if k[0]==1:
            continue
        for T,r in options:
            for label in CELL:
                name=join(label,mat.name(ids[k],T,r))
                limits(p,name,p.V[name],record.pop(("axis",name),[]))
    totals=defaultdict(list)
    for key in kind.capacities(p):
        for t,s in enumerate(MEAS):
            totals[key[1:],t].append(p.V[join("size",s,3,*key)])
    for (key,t),li in totals.items():
        limits(p,join("class",*key,t),gr.sumrow(li),record.pop(("class",key,t),[]))
    pairs=defaultdict(list)
    for (c,T),(m,e) in p.pop.items():
        for i,j in combinations(range(T[1]),2):
            s=pair_type(T,i,j)
            z=p.V[join("projection","in",c,T,i,j)]
            x=p.V[join("axis",c,T,i)]+p.V[join("axis",c,T,j)]
            for t,b in enumerate(kind.amounts(m,z,x)):
                pairs[s,t].append(b)
    for (key,t),li in pairs.items():
        limits(p,join("pair",*key,t),gr.sumrow(li),record.pop(("pair",key,t),[]),False)
    assert not record,list(record)[:5]


def add(p):
    reps=ex.representatives(p.n)
    ids={k:i for i,k in enumerate(ex.template_list())}
    record=defaultdict(list)
    index={}
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        assert (g,U) not in index
        index[g,U]=k
        emit(p,k,g,U,P,record,reps,ids)
    constraints(p,record,ids)
    return index


def make(n,mode):
    p=kind.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=kind.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+7)
    return P,obj


def measure(fixture,p,d,index):
    active=set()
    count=0
    for F,g,U,M,W in cov.samples(fixture):
        k=index[g,U]
        active.add(k)
        for i,j in combinations_with_replacement(range(len(U)),2):
            d[qname(k,i,j)]+=M[i][j]
        assert all(join("shape_excess",k,i,j) not in p.V for i,j in combinations(range(len(U)),2))
        count+=1
    assert count==18
    return dict(simplexes=count,distinct=len(active),cover_size=len(index))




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
    index=add(p)
    stats['images']=measure(Replay,p,d,index)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
