"""Removing a retaining wall between the two pairs of opposite sides."""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from . import compact_angular_quadrilaterals as quad,compact_angular_lambert as shape
from . import compact_angular_model as am,compact_angular_sizes as kind
from . import compact_angular_speed as speed,compact_angular_images as im
from . import compact_angular_directions as dr,compact_angular_groups as gr
from . import compact_angular_completion as comp,compact_angular_matching as mat
from . import compact_angular_transport as transport
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_separators.md"

summ=gr.sumrow
THIRD=Q(1,3)


@lru_cache(25000)
def path(T,x,y):
    L=am.paths(T)
    return tuple(sorted([j for j in range(T[1]) if L[x][j]+L[j][y]==L[x][y]],
                        key=lambda j:L[x][j]))


@lru_cache(50000)
def compatible(n,T,x,y,m,l,u):
    """A positive Lambert corner with squared speed in [l,u] on its first edge."""
    if x==y:
        return False
    if not any(a==m for a,b in shape.possible(n,T,x,y)):
        return False
    k,K=shape.angle(T,x,y)
    if u<k:
        return False
    low=max(Z,(l-K)/(1-l)) if l<1 else None
    if low is None:
        return False
    high=(u-k)/(1-u) if u<1 else None
    r=n-T[1]
    L=shape.spectrum(*shape.attachments(T,x,y),r)
    R=shape.spectrum(*shape.attachments(T,y,x),r)
    for c,a,b,label in L:
        if label!=m:
            continue
        lo=max(low,Q(a,shape.UNIT))
        hi=high
        if b is not None:
            hi=Q(b,shape.UNIT) if hi is None else min(hi,Q(b,shape.UNIT))
        if hi is not None and hi<lo:
            continue
        for d,j,h,_ in R:
            if c+d>r:
                break
            if lo*j>K*shape.UNIT:
                continue
            if hi is not None and h is not None and hi*h<k*shape.UNIT:
                continue
            return True
    return False


def estimates(n,T,L,J,W,i,m):
    """Capacities for an edge with specified marks in its original component."""
    D=am.paths(T)
    x=L[J.index(i)]
    l,u=W[i]
    tag=Counter()
    for y in range(T[1]):
        if y in L or D[x][y]<2:
            continue
        route=path(T,x,y)
        assert len(route)==1+D[x][y]
        inside=frozenset(L).intersection(route[1:-1])
        if not inside:
            continue
        d=D[x][y]
        tag["path",d]+=len(inside)
        tag["one",d]+=1
        if d>7:
            continue
        if any(D[x][v]>len(inside) for v in inside):
            continue
        if not compatible(n,T,x,y,m,l,u):
            continue
        # In this branch the entering wall has no contacts.
        # The normalized old projection along v equals k_xv/t_x.
        direction=route[1]
        def observed(v):
            k,K=kind.category(1,T,x,v)[1:]
            if v not in L:
                return k*k<=u
            a,b=W[J[L.index(v)]]
            return l<=K*K*b and k*k*a<=u
        if all(observed(v) for v in range(T[1]) if D[x][v]==D[direction][v]+1):
            tag["three",d]+=len(inside)
            tag["candidate",d]+=1
    return tag


def resources(p):
    output=defaultdict(list)
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        W0=dr.images(p,k,U)
        a,A=gr.catalog()[g]
        for h,(W,*_) in enumerate(dr.effects(U,P)):
            height=dr.vertex(W0,h)[0]
            for i,(l,u) in W.items():
                output["mandatory_speed"].append(l*height)
                J,pool=im.cases(P,h,i)
                if len(J)<=1:
                    continue
                tag=Counter()
                for T,L in pool:
                    tag|=estimates(p.n,T,L,J,W,i,A[h][i])
                ze=summ(v[1] for B,v in W0.items() if i not in B and h not in B)
                for key,value in tag.items():
                    output[key].append(value*ze)
    order={k:i for i,k in enumerate(mat.ex.template_list())}
    for K,points in mat.indices(p.n).items():
        a,A=K
        for t in points:
            z,x,y=transport.read(p,order[K],t)
            if a==1:
                output["single"].append(z+x)
                output["sx"].append(x)
                output["sy"].append(y)
                continue
            loss,count=quad.places(K,t)
            c=max(0,p.n-loss)
            output["multi"].append(c*z)
            output["multi_path"].append(count*z)
            output["total_slots"].append(c*(a-1)*z)
    return {t:summ(v) for t,v in output.items()}


def constraints(p,B):
    """Separate polygons with all positive paths going through one retaining node."""
    p.registry="shared_paths"
    costs=shape.shapes(p.n)
    requested=defaultdict(list)
    free=defaultdict(list)
    paid=defaultdict(list)
    by_length=defaultdict(list)
    angles=defaultdict(list)
    acute=defaultdict(list)
    capacity=kind.capacities(p)
    for key,(k,K,*_) in capacity.items():
        q,label,d,bucket=key
        if label!=2:
            continue
        tag=join(4,*key)
        z,b,c=[p.V[join("size",s,tag)] for s in ("z","b","c")]
        visible=p.V[join("face_bonded",tag)]
        silent=z-visible
        L=p.V.get(join("lambert_mass",*key),Row()) if d else Row()
        r=p.pos("through",*key)
        x=p.pos("no_simplex",*key)
        # At zero cosine the three remaining Lambert corners are taken together.
        if d:
            if L:
                requested["three",d].append((d-1)*L)
                requested["candidate",d].append(L)
                requested["total_slots"].append((d-1)*L)
        else:
            assert bucket==0
            L=3*summ(p.V[join("lambert_mass",*k0)] for k0 in capacity
                     if k0[0]==q and k0[2] and join("lambert_mass",*k0) in p.V)
        y=silent-r-L
        p.ge(join("through_complement",tag),y-x)
        free[q].append(y)
        paid[q].append(r)
        requested["multi"].append(silent-x)
        if d:
            by_length[q,d].append(y)
            angles[q].append(K*y)
            acute[q].append(r)
            requested["one",d].append(r+L)
            requested["path",d].append(r+(d-1)*L)
            requested["multi_path"].append(silent-x)
        # The vertex weights have excess over the common polygon measure.
        # Only the latter is split, once per corner.
        a=costs[q]["lower"]
        f=down(speed.quad(k,a))
        g=down(speed.quad(k,min(HALF,max(a,Q(2,p.n-q+1)))))
        j=down(speed.quad(k,min(HALF,max(a,Q(4,p.n+4-q)))))
        h=down(speed.quad(k,HALF))
        assert 0<=f<=g<=j<=h<=2
        base=f*(b+c)+g*r+j*(y-x)+max(Q(2,3),j)*x+h*visible
        base+=max(f,2*k)*L if d else summ(3*speed.quad(Z,min(HALF,v[0]))*
            p.V[join("lambert_mass",*k0)] for k0,v in capacity.items()
            if k0[0]==q and k0[2] and join("lambert_mass",*k0) in p.V)
        velocity=p.V[join("face_speed",tag)]
        p.ge(join("through_speed",tag),velocity-base)
    for q in range(1,p.n-1):
        D=summ(free[q])/4
        C=summ(paid[q])/4
        A=summ(acute[q])
        p.ge(join("through_two",q),A-2*C)
        p.ge(join("through_max",q),4*C-A)
        p.ge(join("through_positive",q),summ(angles[q])-Q(4,p.n+4-q)*D)
        requested["total_slots"].append(C)
        for d in range(2,p.n+1):
            if 2*d<=p.n+2-q:
                continue
            p.ge(join("through_lengths",q,d),summ((d-r)*summ(by_length[q,r])
                  for r in range(2,d))-(2*d-p.n-2+q)*D)
    for t,v in requested.items():
        if not v:
            continue
        fraction=4 if t=="total_slots" else 1
        key=t if isinstance(t,tuple) else (t,)
        p.ge(join("through_resource",*key),B.get(t,Row())-fraction*summ(v))
    # A vertex with at least two singleton edges pays one third per edge.
    total=summ(p.V[join("speed",c,T,i)] for c,T in p.pop for i in range(T[1]))
    m=B["single"]
    needed=Q(p.n,3*(p.n-1))*(m-p.total)
    p.ge("through_singleton_total",total-B["mandatory_speed"]-needed)
    for j,(a,b,c) in enumerate(speed.TT):
        p.ge(join("through_singleton_tangent",j),a*m+b*B["sx"]+c*B["sy"]-needed)
    return len(requested)


def add(p):
    B=resources(p)
    return dict(resource_channels=len(B),charged=constraints(p,B))


def make(n,mode):
    p=quad.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=quad.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+13)
    return P,obj


def measure(fixture,p,F,d):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    ts=mat.ex.components(p.n)
    corners=defaultdict(list)
    stats=Counter()
    def exchange(I,i):
        w,=[v for v,J in enumerate(V) if J!=I and set(I)-{i}<=set(J)]
        u,=set(V[w])-set(I)
        return w,u
    for v,I in enumerate(V):
        chosen=am.match_components(I,G,ts)
        loc={node:(k,T,i,L) for k,(T,L) in enumerate(chosen) for i,node in enumerate(L)}
        c=len(chosen)
        family=defaultdict(set)
        length={}
        for i in I:
            w,u=exchange(I,i)
            family[u].add(i)
            y=dot(rays[v],rays[w])
            length[i]=y*y/(norms[v]*norms[w])-1
        for i,j in combinations(I,2):
            R=tuple(sorted(set(I)-{i,j}))
            a,T,r,X=loc[i]
            b,U,s,Y=loc[j]
            key=kind.category(c,T,r,s)[0] if a==b else kind.outside(c,am.degrees(T)[r],am.degrees(U)[s])
            route={X[t] for t in path(T,r,s)[1:-1]} if a==b else set()
            groups=(family[exchange(I,i)[1]],family[exchange(I,j)[1]])
            single=max(map(len,groups))==1
            if single:
                stats["singleton_pairs"]+=1
                assert (length[i]*length[j]-Q(1,4)).sign()>=0
            corners[R].append((key,route,single,groups))
    for R,points in corners.items():
        if len(points)!=4 or any(key[1]!=2 for key,*_ in points):
            continue
        routes=[x for key,x,*_ in points if x]
        assert routes
        intersect=set.intersection(*routes)
        C=fixture.inverse([[G[i][j]/2 for j in R] for i in R],F)
        f=[-dot(z,walls[j]) for j in R]
        w=delta+sum((C[r][s]*f[r]*f[s]/2 for r in range(len(R)) for s in range(len(R))),F(0))
        if not intersect:
            assert any(not x&y for x,y in combinations(routes,2))
        for key,route,single,pair in points:
            assert intersect<=pair[0]|pair[1]
            if intersect and len(routes)>=2:
                d[join("through",*key)]+=w
            if single:
                assert not intersect
                d[join("no_simplex",*key)]+=w
        stats["silent_quads"]+=1
        stats["with_separator"]+=int(bool(intersect))
        stats["lambert"]+=int(len(routes)==1)
        stats["marked_opposite_edges"]+=2*len(intersect)
    return dict(stats)


def symbolic():
    # Exact two-edge cutoff. In a simple three-node chain,
    # the squared cosine at its end to the middle equals 1/3.
    X=("A",3)
    assert shape.angle(X,0,1)==(THIRD,THIRD)
    # The product constant occurs with two dotted exchanges between
    # isolated walls. Their new walls meet at label three.
    a=Q(3,2)
    assert (a-1)*(a-1)==Q(1,4) and 2*(1-1/a)==Q(2,3)
    # X is the positive corner of the three-dimensional prism test.
    # The first opposite pair has label eight, the second is dotted.
    # Across the first edge, t^2=1-(1-k^2)/A^2 with A^2=(2+sqrt2)/3.
    k=Q(1,9)
    l,h=((O-(1-k)*3/(2+root(Q(2),flag))) for flag in (False,True))
    assert compatible(3,X,0,2,7,down(l),up(h))
    assert h<THIRD
    return dict(short_edge_threshold=True,product_equality=True,projected_large_label=True)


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
    stats['domain']=quad.census.add(p,index)
    stats['census']=quad.census.measure(Replay,p,F,d,index)
    stats['pairs']=transport.add(p)
    stats['directions']=dr.add(p)
    stats['measurements']=dr.point_checks(Replay)
    stats['moments']=quad.mixed.add(p)
    stats['moments_measured']=quad.mixed.measure(Replay,p,F,d)
    stats['quad']=quad.add(p)
    stats['quad_measured']=quad.measure(Replay,p,F,d)
    stats['separators']=add(p)
    stats['separators_measured']=measure(Replay,p,F,d)
    stats['symbols']=symbolic()
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
