"""The common table of rooted component and simplex descriptions of an oriented edge."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_polar as pol,compact_angular_turn as turn
from . import compact_angular_extension as ex,compact_angular_intersection as ix
from . import compact_angular_groups as gr,compact_angular_model as am,compact_angular_perspective as side
from .compact_distances import Row,O,Z,root
from .compact_angular_model import join,down,up
DESCRIPTION="research/global_formulation/compact_angular_matching.md"


def reverse(k):
    a,A=k
    return ex.rooted_key(a,A,1,0)


def table_observations(p):
    obs={}
    for k,entries in ex.template_list().items():
        z=[];x=[];y=[]
        a,A=k
        S=tuple(range(a+1))
        for g,h,i in entries:
            for B in gr.walks.subsets(S):
                if h in B and i in B:
                    continue
                L=y if h in B else x if i in B else z
                L.append(p.V[gr.weight_key(g,B)])
        obs[k]=tuple(map(gr.sumrow,(z,x,y)))
    return obs


def old_margins(p):
    old=defaultdict(lambda:[[] for _ in range(5)])
    reps=ex.representatives(p.n)
    for (c,T),(m,e) in p.pop.items():
        for i,j in reps[T].items():
            tag=join(c,T,i)
            x=p.V["axis_"+tag]
            v=(m-x,x,p.V["reversed_"+tag],p.V["heavy_exchange_"+tag],p.V["turn_"+tag])
            for row,u in zip(old[T,j],v,strict=True):
                row.append(u)
    return {k:tuple(map(gr.sumrow,l)) for k,l in old.items()}


def indices(n):
    allowed=ix.permitted(n)
    bad={g for k,E in ex.template_list().items() if not allowed[k] for g,h,i in E}
    return {k:tuple(sorted(allowed[k])) for k,E in ex.template_list().items()
            if any(g not in bad for g,h,i in E)}


def name(k,T,i):
    return join(k,T,i)


def row_lower(n,k):
    full=ix.edge_table(n)
    all_entries={full[id] for id in ex.template_list()[k]}
    assert len(all_entries)==1 and None not in all_entries
    return next(iter(all_entries))


def entry(n,k,t):
    return tuple(map(max,row_lower(n,k),ex.occupations(n)[k][t]))


def table(p):
    p.registry="matched_orientations"
    positions={k:i for i,k in enumerate(ex.template_list())}
    rows=table_observations(p)
    cols=old_margins(p)
    graph=indices(p.n)
    demand=defaultdict(lambda:[[] for _ in range(5)])
    costs={}
    for k,(z,x,y) in rows.items():
        d=positions[k]
        if k not in graph:
            p.ge(join("group_vanish",d),-z-x-y)
            continue
        a,A=k
        p.registry=join("marked",d)
        answer=[[] for _ in range(3)]
        cost=[]
        for t in graph[k]:
            tag=name(d,*t)
            pts=tuple(p.pos(s,tag) for s in ("cellz","cellx","celly"))
            for col,v in zip(answer,pts,strict=True):
                col.append(v)
            u,v,w=pts
            l,tau,c0,c1,q=entry(p.n,k,t)
            p.ge(join("cell_length",tag),v+w-(l-1)*u)
            for dst,b in zip(demand[t],(u,v,w,u if A[0][1]>=4 else Row(),tau*(u+v)),strict=True):
                dst.append(b)
            _,_,a0,b0,floor=row_lower(p.n,k)
            cost.append(down(floor*root(c0*b0))*u)
        costs[k]=gr.sumrow(cost)
        for j,vals in enumerate(answer):
            p.identity(join("cells",d,j),gr.sumrow(vals),rows[k][j])
    for k in graph:
        l=reverse(k)
        if l<k:
            continue
        z,x,y=rows[k]
        _,_,a,b,q=row_lower(p.n,k)
        assert row_lower(p.n,l)[2:]==(b,a,q)
        assert rows[l][0]==z
        p.ge(join("cell_reverse",positions[k]),x+y+(1+up(q*root(a*b,True)))*z-costs[k]-costs[l])
    for t,v in cols.items():
        for j,l in enumerate(demand[t]):
            x=gr.sumrow(l)
            if j<4:
                p.identity(join("carrier",*t,j),x,v[j])
            else:
                p.ge(join("carrier_turn",*t),v[j]-x)


def make(n,mode):
    p=pol.make(n,mode)
    table(p)
    return p


def transport_order(p):
    """Prefer a short spanning forest of the table edges as equality pivots."""
    order={k:i for i,k in enumerate(ex.template_list())}
    from collections import deque
    priority={}
    for label in ("cellz","cellx","celly"):
        g=defaultdict(list)
        for k,pts in indices(p.n).items():
            a,A=k
            h=int(label=="cellz" and A[0][1]>=4)
            for T,i in pts:
                left=(0,order[k])
                right=(1,h,T,i)
                var=join(label,name(order[k],T,i))
                g[left].append((right,var))
                g[right].append((left,var))
        seen=set()
        for base in sorted(g,key=lambda j:(-len(g[j]),j)):
            if base in seen:
                continue
            q=deque([(base,0)])
            seen.add(base)
            while q:
                x,d=q.popleft()
                for y,var in sorted(g[x],key=lambda v:-len(g[v[0]])):
                    if y not in seen:
                        seen.add(y)
                        priority[var]=-d-1
                        q.append((y,d+1))
    return priority


def finish(p):
    P,obj=pol.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+5)
    priority=transport_order(p)
    assert set(priority)<=set(p.V)
    P["variables"]=sorted(P["variables"],key=lambda k:priority.get(k,int(k.startswith("cell"))))
    return P,obj


def measured_control(fixture):
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    sample=fixture.example()
    p,F,d,total,stats=side.measurements(Replay)
    pol.add(p)
    turn.measure(Replay,p,F,d)
    table(p)
    order={k:i for i,k in enumerate(ex.template_list())}
    seen=Counter()
    for k,t,z,x,y in ex.measurement(sample,fixture):
        tag=name(order[k],*t)
        for label,v in zip(("cellz","cellx","celly"),(z,x,y),strict=True):
            d[label+"_"+tag]+=v
        seen[tag]+=1
    assert sum(seen.values())==328
    stats.update(measured8=side.default_check(p,F,d,total),active_entries=len(seen),
                 domains=[dict(dimension=n,entries=sum(map(len,indices(n).values()))) for n in (8,9,10)])
    return stats
