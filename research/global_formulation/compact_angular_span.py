"""A distance comparison between a side and an opposite corner. No solver."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_disks as disk
from .compact_angular_disks import sz,am,gr,Row,Z,O,join,up,down,root
DESCRIPTION="research/global_formulation/compact_angular_span.md"


def parameters():
    # R, U, gamma, square-root of lambda. All choices are valid.
    for a,b,g in ((125,25,35),(145,45,40),(145,75,38),(160,100,38),
                  (175,150,35),(200,200,33),(225,300,32),(250,450,30),
                  (320,640,25),(400,900,23)):
        for w in (0,30,60):
            yield (Q(a,100),Q(b,100),Q(g,100),Q(w,100))


@lru_cache(None)
def support(l,R,U,g,w):
    assert 0<=l<1 and R>1 and U>0 and g>0 and w>=0
    a,b=root(R),root(U)
    u,v=root(U/(R+U)),root(R/(R+U))
    assert a>0 and b>0 and u>=0 and v>=0 and u*u+v*v<=1
    t2=(1-l)/(1+l)
    s=root((U+R-1)/t2)
    assert s>0
    # Right side minus left side, upper bounding every signed coefficient.
    c0=(s+g)*t2/2+(1-2/R)/(2*g)-3*u/(2*a)-3*v/(2*b)
    c0-=2*w*root(l/root(1-l*l,True))
    cy=(1/s+g*t2)/2
    cr=O/(2*g*R*R)+u/(2*a**3)
    cu=w*w+v/(2*b**3)
    # Av. R=1+b_corner/2z, U=(b_corner/2+c_corner)/z, Y=(b_corner+c_corner)/z
    return up(c0+cr),up(cy+(cr+cu)/2),up(cy+cu)


def add(p,capacity=None):
    if capacity is None:
        capacity=sz.capacities(p)
    i=len(p.B)
    by_r=defaultdict(list)
    p.registry="edge_opposite_corner"
    for key,(l,h,*_) in capacity.items():
        tag=join(5,*key)
        obs=tuple(p.V[join("size_"+s,tag)] for s in ("z","b","c"))
        by_r[key[0]].append((l,obs))
    for r,bin_r in sorted(by_r.items()):
        for m,params in enumerate(parameters()):
            row=gr.sumrow(c*v for l,obs in bin_r for c,v in zip(support(l,*params),obs,strict=True))
            p.ge(join("edge_opposite",r,m),row)
    return dict(added_blocks=len(p.B)-i,bins=len(by_r),classes=len(capacity))


def sign(x,y,K):
    """Sign of x+y*sqrt(K) in a real extension of the fixture field."""
    a,b=x.sign(),y.sign()
    assert K.sign()>=0
    if K.sign()==0 or b==0:
        return a
    if not a or a==b:
        return b
    return a*(x*x-y*y*K).sign()


def compare(r,p,q,K,c,T):
    B=c(p,q)
    M,N=c(p,r),c(q,r)
    assert (B-1).sign()>0 and (M*B-N).sign()>0 and (N*B-M).sign()>0
    S=T-1
    assert (S-1).sign()>0 and (M-T).sign()>0 and (N-T).sign()>0
    W=S*S*(M-T)*(N-T)/(M*N)
    # W = sinh^4 D tanh^2 t tanh^2(L-t).
    product=sign((W-1)*(1+K),-2*(W+1),K)
    assert product>=0
    # (S-1-(S+1)k) cosh L >= S+1-(S-1)k
    A,J=S-1,S+1
    assert sign(A,-J,K)>0 and sign(J,-A,K)>0
    midpoint=sign(B*(A*A+J*J*K)-(J*J+A*A*K),2*A*J*(1-B),K)
    assert midpoint>=0
    return product,midpoint


def geometry(fixture):
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    groups=defaultdict(dict)
    for p,I in enumerate(V):
        C=fixture.inverse([[G[i][j] for j in I] for i in I],F)
        for i,j in combinations(range(len(I)),2):
            J=tuple(sorted(set(I)-{I[i],I[j]}))
            groups[J][p]=C[i][j]*C[i][j]/(C[i][i]*C[j][j])
    @lru_cache(None)
    def b(p,q):
        return -dot(P[p],P[q])
    def c(p,q):
        return b(p,q)*b(p,q)/(d[p]*d[q])
    stats=Counter()
    for J,T in groups.items():
        m=len(T)
        if m<5:
            continue
        stats["long_polygons"]+=1
        adj={p:set() for p in T}
        for p,q in combinations(T,2):
            if len(set(V[p])&set(V[q]))==len(V[p])-1:
                adj[p].add(q)
                adj[q].add(p)
        assert all(len(v)==2 for v in adj.values())
        opposite=Counter()
        for p in T:
            for q in adj[p]:
                if p>=q:
                    continue
                R=T.keys()-adj[p]-adj[q]
                assert len(R)==m-4
                for r in R:
                    den=(d[p]*d[q]-b(p,q)*b(p,q))*d[r]
                    num=d[p]*b(q,r)*b(q,r)+d[q]*b(p,r)*b(p,r)-2*b(p,q)*b(p,r)*b(q,r)
                    assert den.sign()<0
                    j,k=compare(r,p,q,T[r],c,num/den)
                    stats["products"]+=1
                    stats["equal_product"]+=int(not j)
                    stats["equal_midpoint"]+=int(not k)
                    stats["nonright"]+=int(T[r].sign()>0)
                    opposite[r]+=1
                    if m>5:
                        assert j>0 and k>0
        assert set(opposite)==set(T) and set(opposite.values())=={m-4}
        for key,z,*_ in actual.values():
            def plane(I):
                K=sorted(I)
                M=fixture.inverse([[G[i][j] for j in K] for i in K],F)
                f=[dot(z,walls[i]) for i in K]
                return -dot(z,z)+sum((f[i]*f[j]*v for i,row in enumerate(M)
                                      for j,v in enumerate(row)),F(0))
            z0=plane(J)
            assert z0.sign()>0
            obs=[]
            for p,k in T.items():
                v=dot(z,P[p])
                h=v*v/d[p]
                s=sum((plane(set(V[p])&set(V[q])) for q in adj[p]),F(0))
                obs.append((disk.approximate(k),(z0,s-2*z0,h-s+z0)))
            for params in parameters():
                value=sum((a*x for l,o in obs for a,x in zip(support(l,*params),o,strict=True)),F(0))
                assert value.sign()>=0
                stats["individual_supports"]+=1
    assert stats["products"] and stats["individual_supports"]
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
    stats["geometry"]=geometry(Replay)
    stats["opposite"]=add(p,capacity)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats



def exercises():
    # Regular right pentagon in the same field as the eight-dimensional example.
    from check_arithmetic_dn_opposed_fork_models_20261019 import field
    F=field(5)
    a=F(Q(1,2),Q(1,2))
    def b(p,q):
        return a*a if 2 not in (p,q) else a*a*a*a
    S=F(1)+(1+a)/(a-1)
    assert compare(2,0,1,F(0),b,S)==(0,0)
    R=F(1,Q(1,5))
    U=F(0,Q(1,5))
    Y=R+U-1
    assert R*(a-1)==2*U and Y==2*U
    counts=Counter()
    for params in parameters():
        h,l,r=support(Z,*params)
        assert (h+l*(2*U)).sign()>=0
        counts["regular_pentagon_supports"]+=1
    return dict(counts)
