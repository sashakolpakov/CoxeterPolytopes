"""Pairwise corner disks and sums over an entire polygon."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_sizes as sz
from .compact_angular_sizes import am,gr,Row,Z,O,join,up,down,root
DESCRIPTION="research/global_formulation/compact_angular_disks.md"
TAGS=tuple(Q(i,20) for i in (1,2,4,6,8,10,12,14,16,17,18,19))+(Q(49,50),Q(99,100))


def value(u,l):
    assert 0<=u<=1 and 0<=l<1
    return 2*(u-l)/((1-u)*(1+l) if u<l else (1+u)*(1-l))


@lru_cache(None)
def lines(l):
    # 1+phi <= a+b*sinh(r)^2. Round the constants separately.
    R=[(Q(2),Z)]
    for u in sorted(set(TAGS+(l,))):
        if not u:
            continue
        w=(1-l)/(1+l)*(1+u)**2/u if u<l else (1+l)/(1-l)*(1-u)**2/u
        a=1+value(u,l)-w*u*u/(1-u*u)
        assert a>=0 and w>0
        R.append((up(a),up(w)))
    return tuple(R)


@lru_cache(None)
def radius(j,l):
    if j==4:
        return O/(1-l)
    assert j==5
    return max((s*s+2*s)/(1+s*s-2*s*l) for s in (O,Q(9,8),Q(5,4),Q(11,8),Q(3,2),Q(13,8)))


@lru_cache(None)
def threshold(j,l):
    m=radius(j,l)
    assert m>=(1+l*l)/(1-l*l)
    return max(l,down(root((m-1)/(m+1))))


def schemes(j,l):
    return (("disk",l),("opposite",threshold(j,l)))


def add(p,capacity=None):
    if capacity is None:
        capacity=sz.capacities(p)
    a=len(p.B)
    bins=defaultdict(list)
    for key,(lower,h,*_) in capacity.items():
        assert 0<=lower<=h<=1 and lower<1
        for j in (4,5):
            tag=join(j,*key)
            p.registry="corner_disks"
            z,b,c=[p.V[join("size_"+s,tag)] for s in ("z","b","c")]
            for name,l in schemes(j,lower):
                w=p.pos(name+"_radial",tag)
                d=p.pos(name+"_deficit",tag) if l else Row()
                p.ge(join(name,"part",tag),w-z+d)
                if l:
                    p.ge(join(name,"max_deficit",tag),up(2*l/(1+l))*z-d)
                for k,(u,t) in enumerate(lines(l)):
                    p.ge(join(name,"tangent",tag,k),u*z+t*(b+c)-w)
                bins[name,key[0],j].append((key,l,w-z,d,z,b+c))
    for (name,r,j),T in sorted(bins.items()):
        tag=join(j,r)
        cover=1 if name=="disk" else 2
        factor=Q(j-2) if cover==1 else Q(j-4,2)
        total=gr.sumrow(z for k,l,s,d,z,x in T)*Q(cover,j)
        p.ge(join(name,"paid",tag),gr.sumrow(s-factor*d for k,l,s,d,z,x in T))
        p.ge(join(name,"once",tag),total-gr.sumrow(down((1+l)/(2*l))*d for k,l,s,d,z,x in T if l))
        if name=="disk":
            v=radius(j,Z)
            def cost(l):
                A=root(O/(1-l*l))-1
                B=root(v*radius(j,l))-(1+v)/2
                assert radius(j,l)>=v>=1 and radius(j,l)>=O/(1-l*l) and B>=0
                return down((4*A+(2*j-6)*B)/j)
            p.ge(join("disk_radial_sum",tag),gr.sumrow(x-cost(l)*z for k,l,s,d,z,x in T))
        last=None
        for i,level in enumerate((Z,Q(1,3),Q(1,2),Q(2,3),Q(4,5),Q(9,10))):
            demand=gr.sumrow(z-up((1-l*l)/(l*l))*x for k,l,s,d,z,x in T if l and l>=level)
            if demand and demand!=last:
                p.ge(join(name,"sector",tag,i),total-demand)
            last=demand
    return dict(added_blocks=len(p.B)-a,bins=len(bins),classes=len(capacity))


def measure(p,d,F,capacity):
    active=Counter()
    for key,(lower,h,*_) in capacity.items():
        for j in (4,5):
            tag=join(j,*key)
            z,b,c=[d[join("size_"+s,tag)] for s in ("z","b","c")]
            for name,l in schemes(j,lower):
                w=2*z
                for u,t in lines(l):
                    f=u*z+t*(b+c)
                    if (f-w).sign()<0:
                        w=f
                d[name+"_radial_"+tag]=w
                if l:
                    d[name+"_deficit_"+tag]=z-w if (z-w).sign()>0 else F(0)
                active["nonzero"]+=int(z.sign()>0)
                active[name+"_negative"]+=int((w-z).sign()<0)
    assert active["nonzero"]
    return dict(active)


def verify_distance(K,L,V):
    """cos^2 at the two ends and cosh^2 distance, all in the control field."""
    # V >= (1+sqrt(K*L))^2/((1-K)*(1-L)).
    g=V*(1-K)*(1-L)-1-K*L
    assert g.sign()>=0 and (g*g-4*K*L).sign()>=0
    return int((g*g-4*K*L).sign()==0)


def approximate(K):
    a,b=0,10**8
    while a+1<b:
        t=(a+b)//2
        if (K-Q(t*t,10**16)).sign()>=0:
            a=t
        else:
            b=t
    assert (K-Q(a*a,10**16)).sign()>=0 and (K-Q(b*b,10**16)).sign()<0
    return Q(a,10**8)


def pairs(fixture):
    F,_,dot,walls,G,V,P,a,actual=fixture.example()
    poly=defaultdict(list)
    for p,I in enumerate(V):
        C=fixture.inverse([[G[i][j] for j in I] for i in I],F)
        for i,j in combinations(range(len(I)),2):
            J=tuple(sorted(set(I)-{I[i],I[j]}))
            k=C[i][j]*C[i][j]/(C[i][i]*C[j][j])
            assert C[i][j].sign()>=0 and (k-1).sign()<0
            poly[J].append((p,k))
    stats=Counter()
    for J,T in poly.items():
        b=len(T)
        if b<4:
            continue
        stats["nontriangles"]+=1
        low={p:approximate(k) for p,k in T}
        m0=min(b,5)
        bounds={p:radius(m0,low[p]) for p,k in T}
        for (p,k),(q,l) in combinations(T,2):
            pos=dot(P[p],P[q])
            D=pos*pos/(a[p]*a[q])
            eq=verify_distance(k,l,D)
            same=len(set(V[p])&set(V[q]))==len(V[p])-1
            assert not (same and eq)
            if not same:
                assert (D-bounds[p]*bounds[q]).sign()>=0
                stats["opposite_product"]+=1
            stats["adjacent" if same else "nonadjacent"]+=1
            stats["both_positive"]+=int(k.sign()>0 and l.sign()>0)
            stats["equality"]+=eq
        for key,z,E,u in actual.values():
            A=[dot(z,P[p]) for p,k in T]
            # Reconstruct the one squared height of this polygon at this centre.
            U=fixture.inverse([[G[i][j] for j in J] for i in J],F)
            f=[dot(z,walls[i]) for i in J]
            common=-dot(z,z)+sum((f[i]*f[j]*v for i,row in enumerate(U) for j,v in enumerate(row)),F(0))
            assert common.sign()>0
            count=0
            occupied=set()
            for (p,k),e in zip(T,A,strict=True):
                m=e*e/a[p]
                assert (m-common).sign()>=0
                count+=int(((1-k)*m-common).sign()<0)
                rate=threshold(m0,low[p])
                if ((1-rate*rate)*m-common).sign()<0:
                    occupied.add(p)
            assert count<=1
            assert len(occupied)<=2
            if len(occupied)==2:
                u,v=occupied
                assert len(set(V[u])&set(V[v]))==len(V[u])-1
                stats["two_occupied"]+=1
            stats["large_occupied"]+=len(occupied)
            stats["occupied"]+=count
            stats["disk_tests"]+=1
    assert stats["adjacent"] and stats["nonadjacent"]
    return dict(stats)


def measured_control(fixture):
    matching=sz.matching
    side=sz.side
    kind=sz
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
    stats["pairs"]=pairs(Replay)
    stats["disks"]=add(p,capacity)
    stats["summed"]=measure(p,d,F,capacity)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats


def exercises():
    stats=Counter()
    points=tuple(Q(i,40) for i in range(40))
    for a in points:
        assert value(0*O,a)==-2*a/(1+a)
        for r,t in lines(a):
            for b in points:
                assert r+t*b*b/(1-b*b)>=1+value(b,a)
                stats["tangents"]+=1
    for n in (4,5,6):
        for a in points:
            for b in points:
                u=(a+b)/(1+a*b)
                v=value(u,b)
                assert v==-value(Z,a)
                assert (n-1)*v+value(Z,a)==(n-2)*v
                if a:
                    assert v*(1+a)/(2*a)==1
                stats["paid"]+=1
    return dict(stats)
