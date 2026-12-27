"""Use the reversal relation as linear tests on the original endpoint masses."""
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import lru_cache
from . import compact_angular_matching as mat,compact_angular_strips as strip
from . import compact_angular_census as census,compact_angular_speed as speed
from . import compact_angular_groups as gr,compact_angular_model as am
from . import compact_angular_images as im,compact_angular_sizes as kind
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_transport.md"


def read(p,k,t):
    name=mat.name(k,*t)
    return tuple(p.V[join(label,name)] for label in im.CELL)


@lru_cache(None)
def cost(l,a,b):
    return down((root((a+b)**2+4*a*b*(l-1))-a-b)/2)


def hall(p,i,j,allrows,left,right):
    """Each occurrence has one reverse even when its two labels disagree."""
    active={t:frozenset(r) for t,r in allrows.items() if r}
    sets=sorted(set(active.values()),key=lambda s:(len(s),sorted(s)))
    for number,shore in enumerate(sets):
        if len(shore)==len(right):
            continue
        sources=[t for t,v in active.items() if v<=shore]
        for e,q in enumerate((0,2,1)):
            p.ge(join("reverse_neighborhood",i,number,e),gr.sumrow(right[t][q] for t in sorted(shore))-
                   gr.sumrow(left[t][e] for t in sources))
    return len(sets)


def price_rows(p,k,i,j,graph,L,R):
    """Two sets of potentials minorize the cost on every allowed pair."""
    if i>j:
        return
    rows=strip.nonempty(graph)
    active=sorted(set().union(*(set(b) for b in rows.values())))
    if not rows or not active:
        return
    for d in range(3):
        def coeff(t):
            c=strip.root_data(t)[0]
            return O if d==0 else down(O/c) if d==1 else down(O/root(c,True))
        A={t:coeff(t) for t in rows}
        B={t:coeff(t) for t in active}
        demand=gr.sumrow(A[t]*L[t][1] for t in rows)+gr.sumrow(B[t]*R[t][1] for t in active)
        val={t:{u:cost(r[0],A[t],B[u]) for u,r in e.items()} for t,e in rows.items()}
        transpose=defaultdict(dict)
        for t,e in val.items():
            for u,c in e.items():
                transpose[u][t]=c
        # Start with the row minima. For the second choice split off the
        # square-root cost suggested by the two diagonal entries.
        for variant in (0,1):
            if variant==0:
                a={t:min(v.values()) for t,v in val.items()}
            else:
                a={t:down(root(strip.root_data(t)[0]))*A[t] for t in rows}
            b={u:min(x-a[t] for t,x in v.items()) for u,v in transpose.items()}
            a={t:min(x-b[u] for u,x in v.items()) for t,v in val.items()}
            assert all(a[t]+b[u]<=x for t,e in val.items() for u,x in e.items())
            p.ge(join("paired_length",i,d,variant),demand-gr.sumrow(a[t]*L[t][0] for t in rows)
                  -gr.sumrow(b[t]*R[t][0] for t in active))


def cell_prices(p,i,t,row,obs,w):
    z,x,y=obs
    tag=mat.name(i,*t)
    if not row:
        p.ge(join("no_partner",tag),-z-x-y)
        return
    l=min(v[0] for v in row.values())
    h=max((v[1] for v in row.values())) if all(v[1] is not None for v in row.values()) else None
    if h is not None:
        p.ge(join("finite_partner",tag),(h-1)*z-x-y)
    w[t].append(down((l-1)/l)*(z+x))
    for b,(a,c) in enumerate(((O,O),(3,O),(O,3))):
        p.ge(join("paired_sides",tag,b),a*x+c*y-cost(l,a,c)*z)


def add(p):
    sizes=Counter()
    order={k:i for i,k in enumerate(mat.ex.template_list())}
    graph=mat.indices(p.n)
    charges=defaultdict(list)
    for k,rows in strip.table(p.n):
        i=order[k]
        r=mat.reverse(k)
        j=order[r]
        lside={t:read(p,i,t) for t in graph[k]}
        rside={t:read(p,j,t) for t in graph[r]}
        sizes["neighborhoods"]+=hall(p,i,j,rows,lside,rside)
        sizes["cells"]+=len(rows)
        for t,v in rows.items():
            if not v:
                sizes["empty_cells"]+=1
            cell_prices(p,i,t,v,lside[t],charges)
        price_rows(p,k,i,j,rows,lside,rside)
    # The same edge speed variables apply to all exchanges.
    speed_sum=defaultdict(list)
    reps=mat.ex.representatives(p.n)
    for c,T in p.pop:
        for i,u in reps[T].items():
            speed_sum[T,u].append(p.V[join("speed",c,T,i)])
    for k,pts in graph.items():
        if k[0]==1 and k[1][0][1]!=0:
            continue
        for t in pts:
            z,x,y=read(p,order[k],t)
            tau=mat.entry(p.n,k,t)[1]
            charges[t].append(down(tau*tau)*(z+x))
    for t,S in speed_sum.items():
        p.ge(join("paired_speed",*t),gr.sumrow(S)-gr.sumrow(charges[t]))
    return dict(sizes)


def make(n,mode):
    p=census.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=census.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+9)
    return P,obj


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
    stats['pairs']=add(p)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
