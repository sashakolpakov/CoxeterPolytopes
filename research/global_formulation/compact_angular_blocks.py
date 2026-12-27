"""Lift the same centre on each complete set of represented positions.

Both LP and SDP keep the signed relation with unit coefficients. All
matrix terms outside the rational subfield have directed enclosures.
"""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as Q
from functools import lru_cache
from . import compact_angular_disks as disks
from . import compact_angular_circuit as circ,compact_angular_positions as pos
from .compact_angular_positions import (
    net,crs,bal,paired,pay,leg,tr,mat,kind,im,dr,gr,rep,summ,Row,join,down,up,O,Z,HALF)
from .compact_angular_circuit import (
    ONE,ZERO,sign,prod,div,sub,add as plus,scale,without,take,reciprocal)
DESCRIPTION="research/global_formulation/compact_angular_blocks.md"


@lru_cache(90000)
def bounds(x):
    assert sign(x)>=0
    if not any(x[2:]):
        return (Q(x[1],x[0]),)*2
    a,b=leg.enclosure(x)
    # Avoid replacing a tiny but positive coefficient by zero.
    if x!=ZERO and a==0:
        _,v=leg.enclosure(div(ONE,x))
        a=O/v
    return down(a) or a,up(b)


def block(p,k,u,stats):
    E=u["signs"]
    m=len(E)
    M=[[None]*m for _ in E]
    for i,j in combinations_with_replacement(range(m),2):
        M[i][j]=M[j][i]=p.pos("circuit",k,i,j)
    for i,row in enumerate(M):
        p.zero(join("circuit_dependence",k,i),summ(a*q for a,q in zip(E,row,strict=True)))
    # Test the entire form on a complement of the known null direction.
    if p.level>=2:
        p.psd(join("circuit_block",k),[r[:-1] for r in M[:-1]])
        stats["semidefinite_blocks"]+=1
    # Test the difference of every two coordinates, also in the LP.
    for i,j in combinations(range(m),2):
        p.ge(join("circuit_pair",k,i,j),M[i][i]+M[j][j]-2*M[i][j])
    stats["entries"]+=m*(m+1)//2
    stats["dependent_rows"]+=m
    return M


class Forms:
    def __init__(self,u,M):
        self.u=u
        self.M=M
        self.cache={}

    def moment(self,I):
        if I not in self.cache:
            H=reciprocal(take(self.u["D"],I))
            self.cache[I]={(i,j):H[a][b] for a,i in enumerate(I)
                           for b,j in enumerate(I) if i<=j and H[a][b]!=ZERO}
        return self.cache[I]

    def square(self,u,g):
        return {(i,j):div(prod(u[i],u[j]),g) for i,j in combinations_with_replacement(range(len(u)),2)
                if u[i]!=ZERO and u[j]!=ZERO}

    def bracket(self,*terms):
        """Round only the final nonnegative coefficient after combining exact differences."""
        W={}
        for mult,D in terms:
            for ij,a in D.items():
                W[ij]=plus(W.get(ij,ZERO),scale(a,mult))
        r=[[],[]]
        for (i,j),x in W.items():
            if x==ZERO:
                continue
            h=1 if i==j else 2
            for z,a in enumerate(bounds(x)):
                r[z].append((h*a)*self.M[i][j])
        return tuple(summ(a) for a in r)

    def single(self,I):
        return self.bracket((1,self.moment(I)))

    def difference(self,I,J):
        assert set(J)<=set(I)
        return self.bracket((1,self.moment(I)),(-1,self.moment(J)))

    def paths(self,I,i,j):
        x,y,a,b=[self.moment(t) for t in (I,without(I,i,j),without(I,i),without(I,j))]
        return (self.bracket((1,y))[0],self.bracket((1,a),(1,b),(-2,y))[0],
                self.bracket((1,x),(1,y),(-1,a),(-1,b))[0])


def enclose(p,name,pair):
    a,b=pair
    if a==b:
        if a:
            p.zero(name,a)
    else:
        p.ge(name+"_lo",-a)
        p.ge(name+"_hi",b)


def match(p,tag,x,y):
    enclose(p,tag,(x[0]-y[1],x[1]-y[0]))


def common(p,k,cls,U,M,rows,stats):
    r,b=cls[0]
    d,z=(a/b for a in rows[r][:2])
    F=Forms(U,M)
    data=defaultdict(list)
    for t,((i,j),v) in enumerate(U["vertices"].items()):
        a,c=F.single(v["I"])
        m=(a+z,c+z)
        for label in ("u","v"):
            w=F.bracket((1,F.square(v[label],v["g"])))
            match(p,join("circuit_terminal",k,t,label),m,w)
            stats["terminal_products"]+=1
        data[v["record"]].append(m)
    for t,(r,count) in enumerate(cls):
        assert count==len(data[r])
        m=rows[r][2]
        match(p,join("circuit_record",k,t),(m,m),tuple(summ(a) for a in zip(*data[r],strict=True)))
        stats["record_positions"]+=count
    return F,d,z


def credit(n,F,d,z,groups,corners,stats):
    u=F.u
    L,A=u["visible"],u["labels"]
    N,_=rep.graph(u["vertices"])
    for (i,j),v in u["vertices"].items():
        I=v["I"]
        for h,(s,W) in enumerate(v["groups"]):
            if not W:
                continue
            a=s[0]
            assert len(W)==a
            other=v["groups"][1-h][0][0]
            whole=rep.turns(N,(j,i)[h])
            assert 0<=whole<=(a+1)*(n-a)
            S=without(I,*W)
            low=F.single(S)[0]+z-d
            loss=F.difference(I,S)[0]
            for q,f in enumerate((Q(other,n-a),Q(whole,(a+1)*(n-a)))):
                if f:
                    target=groups[q,s if a>1 else ()]
                    target[0].append(f*low)
                    target[1].append(f*loss)
            stats["group_sources"]+=1
        B=take(u["D"],I)
        C=reciprocal(B)
        for a,b in circ.product_pairs(v):
            length=4 if b in N[a] else 5
            m=min(5,A[L[a]][L[b]])
            connected=int(C[I.index(a)][I.index(b)]!=ZERO)
            group=length,m,connected
            x,y,w=F.paths(I,a,b)
            for j0,s in enumerate((x+z-d,y,w)):
                corners[group,j0].append(s)
            stats["corner_sources"]+=1


def group_limits(p,obs,groups):
    extra=p.n*(p.total-p.obj)-summ(s[0]*(v[3]-v[1]) for s,v in obs.items())
    # Every release in a measured group spends its own squared dual height.
    # The sum over all such releases is at least the simplex displacement.
    axis=summ(p.V[join("axis",c,T,i)] for c,T in p.pop for i in range(T[1]))
    free=axis-summ(m-d-b for _,d,b,m in obs.values())
    for k,((q,s),sums) in enumerate(groups.items()):
        if s:
            _,d,b,m=obs[s]
            source=b,m-d-b
        else:
            source=extra,free
        for j,cap in enumerate(source):
            p.ge(join("circuit_simplex",q,k,j),cap-summ(sums[j]))


def polygon_limits(p,corners):
    """Match each term by size, direct bond, and connectivity before charging."""
    available=defaultdict(list)
    cap=paired.reserves(p)
    for key,x in cap.items():
        if key[0] in (4,5) and key[-1]==1:
            h,a,b,t,_=key
            available[(h,a,int(b!=0)),0].append(x)
    for X in kind.capacities(p):
        r,a,b,t=X
        for h in (4,5):
            for j,w in enumerate(("size_b","size_c"),1):
                available[(h,a,int(b!=0)),j].append(p.V[join(w,h,*X)])
    for i,(k,L) in enumerate(corners.items()):
        p.ge(join("circuit_polygon",i),summ(available[k])-summ(L))


def add(p,masses,rows,ids):
    p.registry="common_position_matrices"
    classes=rep.family(p.n)[0]
    groups=defaultdict(lambda:[[],[]])
    corners=defaultdict(list)
    stats=Counter()
    for k,cls in enumerate(classes):
        if not any(r in ids for r,b in cls):
            continue
        assert all(ids[r][0]==k for r,b in cls)
        u=circ.form(cls)
        M=block(p,k,u,stats)
        F,d,z=common(p,k,cls,u,M,rows,stats)
        credit(p.n,F,d,z,groups,corners,stats)
        stats["classes"]+=1
    stats["group_totals"]=len(groups)
    stats["corner_totals"]=len(corners)
    group_limits(p,crs.observations(p,masses),groups)
    polygon_limits(p,corners)
    return dict(stats)


def measure(fixture,p,F,d):
    stats=Counter()
    for k,U,V,R,L,z,T,sample in circ.tests(fixture,stats):
        M=circ.measurements(U,V,R,L,z,T,sample,fixture,stats)
        for i,j in combinations_with_replacement(range(len(L)),2):
            tag=join("circuit",k,i,j)
            assert tag in p.V
            d[tag]+=M[i][j]
            stats["entries"]+=1
    return dict(stats)


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    bal.add(p,masses)
    crs.add(p,masses)
    tables,counts=paired.add(p,masses)
    pay.add(p,masses,tables)
    rows,ids,status=pos.add(p,masses,tables)
    add(p,masses,rows,ids)
    disks.add(p)
    return p


def finish(p):
    P,obj=pos.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+25)
    return P,obj

def measured_control(fixture):
    occ=net.occ
    path=occ.path
    quad=path.quad
    speed,census=quad.speed,quad.census
    transport=tr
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
    stats['separators']=path.add(p)
    stats['separators_measured']=path.measure(Replay,p,F,d)
    stats['symbols']=path.symbolic()
    registry=occ.add(p)
    stats['packing']=registry[0]
    stats['packing_measured']=occ.measure(Replay,p,F,d,registry)
    data,stats["network"],masses=net.add(p,registry)
    stats["net_measured"]=net.measure(Replay,p,F,d,data,masses)
    stats["net_symbolic"]=net.symbolic()
    stats["balance"],(base,areas)=bal.add(p,masses)
    stats["rectangles"]=bal.measure_rectangles(Replay,F,d,areas)
    stats["section_measured"]=bal.measure_speeds(Replay,p,F,d,base)
    stats["finite_symbolic"]=bal.symbolic(F)
    rates,stats["crossings"]=crs.add(p,masses)
    stats["crossings_measured"]=crs.measure(Replay,p,F,d,rates)
    tables,stats["profiles"]=paired.add(p,masses)
    stats["profiles_measured"]=paired.measure(Replay,p,F,d,tables)
    stats["price_checks"]=pay.add(p,masses,tables)
    stats["one_untouched"]=pay.extra_projection(Replay,p,F,d)
    rows,ids,stats["represented"]=pos.add(p,masses,tables)
    stats["positions_measured"]=pos.measure(Replay,p,F,d,rows,ids)
    stats["circuits"]=add(p,masses,rows,ids)
    stats["circuits_measured"]=measure(Replay,p,F,d)
    stats["disks"]=disks.add(p,capacity)
    stats["disks_measured"]=disks.measure(p,d,F,capacity)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
