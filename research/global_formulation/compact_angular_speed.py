"""Charge the two squared hyperbolic tangents to every polygon corner."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter,defaultdict
from . import compact_angular_model as am,compact_angular_groups as gr
from . import compact_angular_sizes as kind,compact_angular_turn as turn
from . import compact_angular_matching as matching,compact_angular_perspective as side
from .compact_distances import Row,O,Z,root,HALF
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_speed.md"


@lru_cache(None)
def support(x,y):
    assert 0<x<1 and 0<y<1
    r=x*x
    s=(1-r)*y*y/(1-y*y)
    f=(x+y)/(1+x*y)
    b=f*(1-f*f)*(1/x+y)/(1-r)
    c=f*(1-f*f)*y/s
    a=f*f-b*r-c*s
    assert a>=0 and b>0 and c>0
    return up(a),up(b),up(c)


TT=tuple(support(Q(i,20),Q(j,20)) for i,j in
         [(i,i) for i in (1,3,5,7,9,11,14,17)]+
         [(i,j) for i in (2,6,11) for j in (2,6,11) if i!=j])


def bound(p,tag,w,m,x,y,full=True):
    p.ge(join("speed_cap",tag),m-w)
    p.ge(join("speed_paid",tag),w-x)
    for i,(a,b,c) in enumerate(TT if full else TT[:8]):
        p.ge(join("speed_tangent",tag,i),a*m+b*x+c*y-w)


def quad(k,c):
    """Lower bound given the corner cosine and a bound on the sum over all corners."""
    assert 0<=k<1 and 0<c<=HALF
    return down(2*k if k>=c else 2*c/(1+c-k))


def axes(p):
    inside=defaultdict(lambda:[[],[]])
    outer=defaultdict(lambda:[[],[]])
    samples=defaultdict(list)
    reps=matching.ex.representatives(p.n)
    p.registry="edge_tangent_squares"
    for (c,T),(m,e) in p.pop.items():
        rows=[]
        for i,a in enumerate(am.degrees(T)):
            tag=join(c,T,i)
            x=p.V[join("axis",tag)]
            y=p.V[join("reversed",tag)]
            w=p.pos("speed",tag)
            bound(p,tag,w,m,x,y)
            p.ge(join("speed_turn",tag),p.V[join("turn",tag)]-w)
            samples[T,reps[T][i]].append(w)
            rows.append((w,y))
            if T[1]<p.n:
                for j,v in enumerate((w,y)):
                    outer[c,a][j].append((p.n-T[1])*v)
        for i,j in combinations(range(T[1]),2):
            t=kind.category(c,T,i,j)[0]
            for dst,a,b in zip(inside[t],rows[i],rows[j],strict=True):
                dst.append(a+b)

    # A lower bound for every edge in the two-endpoint table.
    charges=defaultdict(list)
    ids={k:i for i,k in enumerate(matching.ex.template_list())}
    for k,options in matching.indices(p.n).items():
        for t in options:
            tag=matching.name(ids[k],*t)
            _,tau,*rest=matching.entry(p.n,k,t)
            m=p.V[join("cellz",tag)]+p.V[join("cellx",tag)]
            if tau:
                charges[t].append(down(tau*tau)*m)
    for t,v in samples.items():
        p.ge(join("speed_root",*t),gr.sumrow(v)-gr.sumrow(charges[t]))

    # Aggregate over ordered degree pairs on different components.
    for (c,a),rows in outer.items():
        tot=[[],[]]
        for b in range(4):
            key=join(c,a,b)
            if "exposure_"+key not in p.V:
                continue
            x=p.V["exposure_"+key]
            z=p.V[join("projection","out",c,min(a,b),max(a,b))]
            m=(2 if a==b else 1)*z+x+p.V[join("exposure",c,b,a)]
            w=p.pos("cross_speed",key)
            y=p.pos("cross_return",key)
            bound(p,join("out",key),w,m,x,y,False)
            t=kind.outside(c,a,b)
            for dst,s,u in zip(inside[t],tot,(w,y),strict=True):
                dst.append(u)
                s.append(u)
        for j in range(2):
            p.identity(join("speed_cross",c,a,j),gr.sumrow(tot[j]),gr.sumrow(rows[j]))
    return {k:tuple(gr.sumrow(x) for x in v) for k,v in inside.items()}


def add(p):
    caps=kind.capacities(p)
    side_data=axes(p)
    assert set(caps)==set(side_data)
    count=defaultdict(list)
    reverse=defaultdict(list)
    for key,(k,t,*old) in caps.items():
        r,label,d,bucket=key
        if label>2:
            k=max(HALF,k)  # a direct bond is present before any projection
        p.registry=join("face_speed",*key)
        rows=[[],[]]
        for j in (3,4,5):
            tag=join(j,*key)
            z,b,c=[p.V[join("size",s,tag)] for s in ("z","b","c")]
            m=z+b+c
            x=b+2*c
            w=p.pos("face_speed",tag)
            y=p.pos("face_return",tag)
            rows[0].append(w)
            rows[1].append(y)
            bound(p,join("face",tag),w,2*m,x,y,False)
            reverse[r,j].append(x-y)
            if j==4:
                u=z if label!=2 else p.pos("face_bonded",tag)
                if label==2:
                    p.ge(join("face_bonded_cap",tag),z-u)
                count[r].append(u)
                f,g=quad(k,Q(1,8)),quad(k,HALF)
                assert g>=f
                p.ge(join("speed_four",tag),w-f*m-(g-f)*u)
                if label!=2:
                    assert k>=HALF
            if j==5:
                p.ge(join("speed_five",tag),w-down(1+k*k)*m)
        for i,need in enumerate(side_data[key]):
            p.identity(join("speed_size",*key,i),gr.sumrow(rows[i]),need)
    for (r,j),v in reverse.items():
        p.identity(join("speed_reverse",r,j),gr.sumrow(v),Row())
    for r,v in count.items():
        p.identity(join("speed_bonds",r),gr.sumrow(v),4*(p.V[join("quadrilaterals",r)]-p.V[join("silent",r)]))


    triangle_returns(p,side_data)


def triangle_returns(p,side_data):
    given=defaultdict(list)
    forced=defaultdict(list)
    actual=defaultdict(list)
    for key in side_data:
        r,label,d,t=key
        given[label].append(p.V[join("face_return",3,*key)])
        actual[label].append(p.V[join("face_speed",3,*key)])
    margins=matching.ix.edge_table(p.n)
    for g,(a,A) in enumerate(gr.catalog()):
        if a<2:
            continue
        S=tuple(range(a+1))
        W={B:p.V[gr.weight_key(g,B)] for B in gr.walks.subsets(S) if len(B)<=a}
        for h in S:
            m=gr.sumrow(v for B,v in W.items() if h not in B)
            y={i:gr.sumrow(v for B,v in W.items() if h in B and i not in B) for i in S if i!=h}
            for i,j in combinations([v for v in S if v!=h],2):
                label=min(A[i][j],5)
                given[label].append(-y[i]-y[j])
                lower=Z
                for w in (i,j):
                    row=margins[g,h,w]
                    if row:
                        lower+=row[1]*row[1]
                forced[label].append(down(lower)*m)
    for label in given:
        p.identity(join("triangle_returns",label),gr.sumrow(given[label]),Row())
        p.ge(join("triangle_speeds",label),gr.sumrow(actual[label])-gr.sumrow(forced[label]))


def make(n,mode):
    p=kind.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=kind.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+7)
    keys=("face_speed_","face_return_","face_bonded_","cross_return_","cross_speed_")
    P["variables"]=sorted(P["variables"],key=lambda k:0 if k.startswith(keys) else 1)
    return P,obj


def measure(fixture,p,F,d):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    ts=sorted(set(t for u in p.classes.values() for t in u))
    polygons=defaultdict(list)
    for v,I in enumerate(V):
        chosen=am.match_components(I,G,ts)
        c=len(chosen)
        data={}
        for a,(T,L) in enumerate(chosen):
            for u,i in enumerate(L):
                w,=[w for w,A in enumerate(V) if v!=w and set(I)-{i}<=set(A)]
                zeta=dot(rays[v],rays[w])
                t=1-norms[v]*norms[w]/(zeta*zeta)
                assert t.sign()>0 and (1-t).sign()>0
                # The squared height of the edge comes directly from its retaining walls.
                J=tuple(sorted(set(I)-{i}))
                C=fixture.inverse([[G[i][j]/2 for j in J] for i in J],F)
                f=[-dot(z,walls[j]) for j in J]
                e=-dot(z,z)+sum((C[r][s]*f[r]*f[s]/2 for r in range(len(J))
                                        for s in range(len(J))),F(0))
                y=H[w]-e
                d[join("speed",c,T,u)]+=H[v]*t
                data[i]=(a,T,u,am.degrees(T)[u],H[v]*t,y)
        for i,j in combinations(I,2):
            a,T,u,r,w,y=data[i]
            b,U,k,s,h,x=data[j]
            if a!=b:
                for g,l,W,Y in ((r,s,w,y),(s,r,h,x)):
                    d[join("cross_speed",c,g,l)]+=W
                    d[join("cross_return",c,g,l)]+=Y
                key=kind.outside(c,r,s)
            else:
                key=kind.category(c,T,u,k)[0]
            polygons[tuple(sorted(set(I)-{i,j}))].append((key,w+h,x+y,H[v]))
    sizes=Counter()
    for J,rows in polygons.items():
        j=min(5,len(rows))
        sizes[j]+=1
        bonded=any(key[1]!=2 for key,w,y,m in rows)
        if bonded and j==4:
            C=fixture.inverse([[G[i][k]/2 for k in J] for i in J],F)
            f=[-dot(z,walls[i]) for i in J]
            a=-dot(z,z)+sum((C[r][s]*f[r]*f[s]/2 for r in range(len(J))
                                    for s in range(len(J))),F(0))
        for key,w,y,m in rows:
            d[join("face_speed",j,*key)]+=w
            d[join("face_return",j,*key)]+=y
            if bonded and j==4 and key[1]==2:
                d[join("face_bonded",j,*key)]+=a
    return dict(sizes=dict(sizes),corners=sum(map(len,polygons.values())))


def measured_control(fixture):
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
    add(p)
    stats['tangents']=measure(Replay,p,F,d)
    assert stats['tangents']['corners']==1148
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
