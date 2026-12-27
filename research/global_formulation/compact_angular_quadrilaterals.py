"""One charge on each pair of opposite sides at a quadrilateral."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from . import compact_angular_lambert as shape,compact_angular_moments as mixed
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
DESCRIPTION="research/global_formulation/compact_angular_quadrilaterals.md"
summ=gr.sumrow


def partitions(p):
    """Keep the two kinds of quadrilaterals in ordinary and polygon-height counts."""
    d0=defaultdict(list)
    z0=defaultdict(list)
    p.registry="right_angle_counts"
    costs=shape.shapes(p.n)
    ok=defaultdict(list)
    for (c,T),(m,e) in p.pop.items():
        for i,j in combinations(range(T[1]),2):
            key=kind.category(c,T,i,j)[0]
            if key[2]>=2 and key[2]<=7 and shape.possible(p.n,T,i,j):
                ok[key].append(p.V[join("projection","in",c,T,i,j)])
    cases={}
    for key,(k,K,*_) in kind.capacities(p).items():
        q,label,d,bucket=key
        if label!=2:
            continue
        tag=join(4,*key)
        z,b,c=[p.V[join("size",s,tag)] for s in ("z","b","c")]
        visible=p.V[join("face_bonded",tag)]
        silent=z-visible
        ordinary=p.V[join("ordinary_quad",*key)]
        w=p.pos("right_count",*key)
        p.ge(join("right_mass",tag),silent-w)
        p.ge(join("right_other_count",tag),ordinary-w)
        p.ge(join("right_other_cap",tag),visible-ordinary+w)
        d0[q,"all"].append(w)
        if d:
            d0[q,"acute"].append(w)
            z0[q,"acute"].append(silent)
        if ok[key]:
            L=p.pos("lambert_mass",*key)
            D=p.pos("lambert_count",*key)
            p.ge(join("lambert_cap",tag),summ(ok[key])-L)
            p.ge(join("lambert_weight",tag),L-D)
            p.ge(join("lambert_count_cap",tag),w-D)
            p.ge(join("lambert_residual",tag),silent-w-L+D)
            d0[q,"single"].append(D)
            z0[q,"single"].append(L)
            cases[key]=L
        # Compulsory minimum on the sum of cosines, with the previous
        # bonded improvement kept on the polygon rather than vertex mass.
        f,g=speed.quad(k,costs[q]["lower"]),speed.quad(k,HALF)
        assert g>=f
        velocity=p.V[join("face_speed",tag)]
        p.ge(join("right_speed",tag),velocity-f*(z+b+c)-(g-f)*visible)
    for q in range(1,p.n-1):
        ordinary=p.V[join("ordinary_silent",q)]
        weighted=p.V[join("silent",q)]
        p.identity(join("right_total",q),summ(d0[q,"all"]),4*ordinary)
        for v,t,N in ((d0,0,ordinary),(z0,1,weighted)):
            positive=summ(v[q,"acute"])
            single=summ(v[q,"single"])
            diff=positive-single
            p.ge(join("right_single",q,t),N-single)
            p.ge(join("right_multiple",q,t),diff-2*(N-single))
            p.ge(join("right_limit",q,t),4*(N-single)-diff)
        p.ge(join("right_nonempty",q),weighted-ordinary-
             summ(z0[q,"single"])+summ(d0[q,"single"]))
    return cases,z0


def labels(n):
    active=defaultdict(set)
    eligible=Counter()
    for T in mat.ex.components(n):
        I=range(T[1])
        for i in sorted(set(mat.ex.representatives(n)[T].values())):
            for j in I:
                if not 2<=am.paths(T)[i][j]<=7:
                    continue
                permitted=shape.possible(n,T,i,j)
                for m in {a for a,b in permitted}:
                    eligible[T,i,m]+=1
    for c,types in am.scope(n,False).items():
        for T in types:
            for i,j in combinations(range(T[1]),2):
                if 2<=am.paths(T)[i][j]<=7:
                    active[kind.category(c,T,i,j)[0]].update(shape.possible(n,T,i,j))
    return active,eligible





@lru_cache(None)
def places(k,t):
    """Maximum eligible unbonded directions, allowing unseen components."""
    a,A=k
    T,i=t
    B=next(X for X in mat.ex.cparts(A,(0,)) if 1 in X)
    # Starting with nonneighbors of i excludes all its bonds, including
    # every prescribed contact in K. Remove further compulsory failures.
    excluded={j for j in range(2,len(A)) if A[1][j]==2 and
              (j<=a or A[0][j]!=2)}
    r=am.degrees(T)[i]
    return 1+r+len(excluded),max(0,T[1]-1-r-len(excluded&set(B)))


def charge(p,cases,volumes):
    active,eligible=labels(p.n)
    order={k:i for i,k in enumerate(mat.ex.template_list())}
    all_capacity=[]
    positive_capacity=[]
    price=defaultdict(list)
    for K,points in mat.indices(p.n).items():
        a,A=K
        m=A[0][1]
        for t in points:
            T,i=t
            z=transport.read(p,order[K],t)[0]
            loss,count=places(K,t)
            if m:
                all_capacity.append(max(0,p.n-loss)*z)
                positive_capacity.append(count*z)
            c=min(count,eligible[T,i,m])
            if c:
                price[m].append(c*z)
    S=summ(p.V[join("silent",q)] for q in range(1,p.n-1))
    J=summ(v for q in range(1,p.n-1) for v in volumes[q,"acute"])
    p.ge("right_finite_capacity",summ(all_capacity)-down(2+2*root(Q(4,3)))*S)
    p.ge("right_positive_capacity",summ(positive_capacity)-J)
    budget={m:summ(rows) for m,rows in price.items()}
    menus=({2,3,4,5,6,7},{4,5,6,7},{5,6,7},{0,2,3},{0,4,5,6,7},{2,3},
           {0,2,4,6,7},{0,2,3,4,5},{0,3,4,5,6,7},{0},{3},{4},{5},{6,7})
    used=0
    for j,M in enumerate(menus):
        need=summ(min(int(a in M)+int(b in M) for a,b in active[k])*u for k,u in cases.items())
        if need:
            p.ge(join("right_label",j),summ(budget[m] for m in budget if m in M)-need)
            used+=1
    return used


def add(p):
    cases,volumes=partitions(p)
    count=charge(p,cases,volumes)
    return dict(eligible_lambert_classes=len(cases),nonempty_menu_charges=count)


def make(n,mode):
    p=mixed.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=mixed.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+12)
    return P,obj


def measure(fixture,p,F,d):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    ts=mat.ex.components(p.n)
    corners=defaultdict(list)
    for v,I in enumerate(V):
        chosen=am.match_components(I,G,ts)
        loc={node:(k,T,i) for k,(T,L) in enumerate(chosen) for i,node in enumerate(L)}
        c=len(chosen)
        for i,j in combinations(I,2):
            R=tuple(sorted(set(I)-{i,j}))
            a,T,r=loc[i]
            b,U,s=loc[j]
            key=kind.category(c,T,r,s)[0] if a==b else kind.outside(c,am.degrees(T)[r],am.degrees(U)[s])
            corners[R].append(key)
    counts=Counter()
    for R,points in corners.items():
        if len(points)!=4 or any(k[1]!=2 for k in points):
            continue
        active=[k for k in points if k[2]]
        counts[len(active)]+=1
        assert active
        for k in points:
            d[join("right_count",*k)]+=delta
        if len(active)==1:
            C=fixture.inverse([[G[i][j]/2 for j in R] for i in R],F)
            f=[-dot(z,walls[j]) for j in R]
            w=delta+sum((C[r][s]*f[r]*f[s]/2 for r in range(len(R)) for s in range(len(R))),F(0))
            d[join("lambert_count",*active[0])]+=delta
            d[join("lambert_mass",*active[0])]+=w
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
    stats['moments']=mixed.add(p)
    stats['moments_measured']=mixed.measure(Replay,p,F,d)
    stats['quad']=add(p)
    stats['quad_measured']=measure(Replay,p,F,d)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
