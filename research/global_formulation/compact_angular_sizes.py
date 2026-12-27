"""Separate the observations charged to triangles, quadrilaterals and longer polygons."""
from functools import lru_cache
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from . import compact_angular_groups as gr,compact_angular_model as am,compact_angular_dual as cert
from . import compact_angular_perspective as side,compact_angular_incidence as mark,compact_endpoint_reach as core
from .compact_distances import O,Z,HALF,Row,root
from .compact_angular_model import join,down,up
DESCRIPTION="research/global_formulation/compact_angular_sizes.md"
POINTS=tuple(Q(i,16) for i in (1,3,5,7,10,14,20,32))
PRICES=tuple(Q(i,10) for i in (1,3,5,7,8,9))


@lru_cache(None)
def category(c,T,i,j):
    if i>j:
        return category(c,T,j,i)
    a,b=am.degrees(T)[i],am.degrees(T)[j]
    d=am.paths(T)[i][j]
    if T==am.BIG:
        l,h=down((O+root(5))/4),O
    else:
        k,K=cert.data_at(T)[2:4]
        l,h=k[i][j],K[i][j]
    label=mark.labels(T)[i][j]
    r=c+a+b-2-int(d==1)
    return (r,label,d,int(l*10)),l,h


def outside(c,a,b):
    return (c+a+b-2,2,0,0)


def amounts(m,z,x):
    return (z,2*(m-z)-x,x-m+z)


def capacities(p):
    parts=defaultdict(lambda:[[],[],[]])
    interval={}
    def gather(k,l,h,m,z,x):
        a,b=interval.get(k,(l,h))
        interval[k]=(min(a,l),max(b,h))
        for dst,row in zip(parts[k],amounts(m,z,x),strict=True):
            dst.append(row)
    for (c,T),(m,e) in p.pop.items():
        for i,j in combinations(range(T[1]),2):
            x=p.V[join("axis",c,T,i)]+p.V[join("axis",c,T,j)]
            z=p.V[join("projection","in",c,T,i,j)]
            gather(*category(c,T,i,j),m,z,x)
    for c in range(2,p.n+1):
        for a in range(4):
            for b in range(a,4):
                tag=join("projection","out",c,a,b)
                if tag not in p.V:
                    continue
                z=p.V[tag]
                x=(HALF if a==b else O)*(p.V[join("exposure",c,a,b)]+p.V[join("exposure",c,b,a)])
                gather(outside(c,a,b),Z,Z,z+x,z,x)
    return {k:(*interval[k],*(gr.sumrow(q) for q in v)) for k,v in sorted(parts.items())}


def charged(s,capacity):
    is3,exact,near=defaultdict(list),defaultdict(list),defaultdict(list)
    for key,(l,h,z,b,c) in capacity.items():
        _,label,d,t=key
        for j in range(3):
            y=s[key,3][j]
            is3[label,j].append(y)
            if d:
                exact[label,d,j].append(y)
            for i,u in enumerate(PRICES):
                if h>=u:
                    near[label,i,j].append(y)
    return is3,exact,near


def triangles(p,s,capacity):
    have=charged(s,capacity)
    need=tuple(defaultdict(list) for _ in range(3))
    for g,(a,A) in enumerate(gr.catalog()):
        if a<2:
            continue
        S=tuple(range(a+1))
        W={frozenset(B):p.V[gr.weight_key(g,B)] for B in gr.walks.subsets(S) if len(B)<=a}
        for h in S:
            G=core.correlate(core.omit(A,h))
            for i,j in combinations([q for q in S if q!=h],2):
                d,_=gr.corner(A,h,i,j)
                l=G[i-int(i>h)][j-int(j>h)]
                label=min(5,A[i][j])
                W0=[[],[],[]]
                for B,w in W.items():
                    if h not in B:
                        W0[int(i in B)+int(j in B)].append(w)
                for r,q in enumerate(W0):
                    y=gr.sumrow(q)
                    need[0][label,r].append(y)
                    if d<100:
                        need[1][label,d,r].append(y)
                    for t,u in enumerate(PRICES):
                        if l>=u:
                            need[2][label,t,r].append(y)
    for j,rows in enumerate(need):
        for k,v in rows.items():
            remaining=gr.sumrow(have[j].get(k,[]))-gr.sumrow(v)
            tag=join("triangle_margin",j,*k)
            if j:
                p.ge(tag,remaining)
            else:
                p.identity(tag,remaining,Row())


def bounds(l,h,z,b,c):
    lo=down(l*l/(1-l*l))
    upper=[up((1-l)/(1+l))*z+up(O/(1+l))*b]
    if l:
        upper.append(up((1-l)/(1+l))*z+up((1-l)/(l*(1+l)))*c)
    return lo,upper


def local(p,tag,l,h,z,b,c):
    lo,upper=bounds(l,h,z,b,c)
    w=p.pos("size_width",tag)
    q=p.pos("size_angle",tag)
    p.ge("size_minimum_"+tag,c-lo*b)
    if h<1:
        p.ge("size_maximum_"+tag,up(h/(1-h))*b-c)
    for i,x in enumerate(upper):
        p.ge(join("size_width_cap",tag,i),x-w)
    p.ge("size_angle_cap_"+tag,(Q(1,4)+am.excess(h,True)/2)*z-q)
    for j,r in enumerate(POINTS):
        a,u,v=side.pi_units(l,r,r)
        assert u==v
        p.ge(join("size_support",tag,j),q-a*z+u*b)
    return q,w


def add(p):
    capacity=capacities(p)
    S={}
    B=defaultdict(list)
    for key,(l,h,z,b,c) in capacity.items():
        r,label,d,t=key
        p.registry=join("size",*key)
        for j in (3,4,5):
            tag=join(j,*key)
            a,u,v=S[key,j]=tuple(p.pos("size_"+s,tag) for s in ("z","b","c"))
            q,w=local(p,tag,l,h,a,u,v)
            B[r,j,"z"].append(a)
            B[r,j,"angle"].append(q)
            B[r,j,"width"].append(w)
            if label>2:
                B[r,j,"bond"].append(a)
            for m in (2,3,7):
                if 0<d<=m:
                    B[r,j,"path"+str(m)].append(a)
        for t,v in enumerate((z,b,c)):
            p.identity(join("size_totals",*key,t),v,gr.sumrow(S[key,j][t] for j in (3,4,5)))
    for r in range(1,p.n-1):
        T=p.V[join("triangles",r)]
        Q4=p.V[join("quadrilaterals",r)]
        silent=p.V[join("silent",r)]
        for j in (3,4,5):
            def total(k):
                return gr.sumrow(B[r,j,k])
            z=total("z")
            if j==3:
                p.identity(join("size_triangles",r),z,3*T)
                p.ge(join("size_triangles2",r),total("path2")-T)
                p.ge(join("size_triangles3",r),total("path3")-2*T)
            if j==4:
                p.identity(join("size_quadrilaterals",r),z,4*Q4)
                p.ge(join("size_quads7",r),total("path7")-Q4)
                p.ge(join("size_quads_bond",r),total("bond")-Q4+silent)
                p.ge(join("size_quads_silent",r),4*(Q4-silent)-total("bond"))
            p.ge(join("size_cost",r,j),z-j*total("angle"))
            scale={3:Q(1,3),4:O,5:down(1+2/root(5,True))}[j]
            p.ge(join("size_width_sum",r,j),total("width")-scale*z)
    triangles(p,S,capacity)
    return capacity


def measure(fixture,p,d,capacity):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    f=[-dot(z,y) for y in walls]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    cache={}
    def z2(I):
        L=tuple(sorted(I))
        if L not in cache:
            if not L:
                cache[L]=delta
            else:
                C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
                cache[L]=delta+sum((C[i][j]*f[u]*f[v]/2 for i,u in enumerate(L)
                                    for j,v in enumerate(L)),F(0))
        return cache[L]

    polygons=defaultdict(list)
    types=sorted(set(t for v in p.classes.values() for t in v))
    for v,I in enumerate(V):
        groups=am.match_components(I,G,types)
        c=len(groups)
        info={j:(h,T,i,am.degrees(T)[i]) for h,(T,L) in enumerate(groups) for i,j in enumerate(L)}
        e={j:z2(set(I)-{j}) for j in I}
        for i,j in combinations(I,2):
            a,T,u,h=info[i]
            b,U,w,k=info[j]
            key=category(c,T,u,w)[0] if a==b else outside(c,min(h,k),max(h,k))
            R=tuple(sorted(set(I)-{i,j}))
            values=amounts(H[v],z2(R),2*H[v]-e[i]-e[j])
            assert all(x.sign()>=0 for x in values)
            polygons[R].append((key,values))
    for turns in polygons.values():
        j=min(len(turns),5)
        for key,values in turns:
            for s,x in zip(("z","b","c"),values,strict=True):
                d[join("size_"+s,j,*key)]+=x
    positive=0
    for key,(l,h,*old) in capacity.items():
        for j in (3,4,5):
            tag=join(j,*key)
            z,b,c=(d["size_"+s+"_"+tag] for s in ("z","b","c"))
            if not z.sign():
                assert not b.sign() and not c.sign()
                continue
            positive+=1
            _,upper=bounds(l,h,z,b,c)
            v=upper[0]
            for f in upper[1:]:
                if (v-f).sign()>0:
                    v=f
            d["size_width_"+tag]=v
            best=F(0)
            for r in POINTS:
                a,y,w=side.pi_units(l,r,r)
                q=z*a-b*y
                if (q-best).sign()>0:
                    best=q
            d["size_angle_"+tag]=best
    return dict(active_size_classes=positive,polygon_count=len(polygons),
              corners=sum(map(len,polygons.values())),classes=len(capacity))


from . import compact_angular_matching as matching


def make(n,mode):
    p=matching.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=matching.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+6)
    P["variables"]=sorted(P["variables"],key=lambda k:0 if k.startswith("size_") else 1)
    return P,obj


def measured_control(fixture):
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
    capacity=add(p)
    stats["sizes"]=measure(Replay,p,d,capacity)
    assert stats["sizes"]["corners"]==1148
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
