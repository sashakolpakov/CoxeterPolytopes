"""Price the measured edge lengths by the component count and one reserved occurrence."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from . import compact_angular_blocks as old,compact_angular_order as order
from . import compact_angular_span as span,compact_angular_close as close
from . import compact_angular_projection as proj
from .compact_angular_blocks import (net,bal,crs,paired,pay,pos,disks,tr,mat,kind,im,dr,gr,
                                   summ,join,down,up,Z,O,HALF)
from .compact_angular_order import sep,am,HIGH,GRID,lower,sign
from .compact_distances import root
DESCRIPTION="research/global_formulation/compact_angular_bounds.md"
CUT=Q(2,3)
CAP=CUT**2
LEVELS=tuple(sorted({Q(1,3),HIGH,CAP,HALF,Q(11,20),Q(3,5),Q(13,20),
                     Q(7,10),Q(3,4),Q(4,5),Q(17,20),Q(9,10),Q(19,20)}))
FOOT=(HALF,O,Q(3,2),Q(2),Q(4),Q(8))
FUNCS=("turn","speed","half",*range(len(FOOT)))
FEES=tuple((f,x) for f in FUNCS for x in (O,CAP))


@lru_cache(None)
def eval_fee(f,x):
    if type(f) is int:
        s=FOOT[f]
        return (GRID*s*x/((1+s)*(1+s*(1-x))))//1
    y=lower(f,x)
    assert sign(f,x,y)<=0
    return y


@lru_cache(None)
def price_vector(E):
    return tuple(sum((eval_fee(f,min(x,u)) for u in E),0) for f,x in FEES)


@lru_cache(None)
def capacity(T,t):
    """Maximum number below t allowed by the forced identifications within T."""
    d=T[1]
    if d<=4:
        return d
    K=gr.cert.data_at(T)[2]
    pairs=[(1<<i,1<<j,k*k>=t) for i,j in combinations(range(d),2) if (k:=K[i][j])>=t]
    def possible(H):
        bins=[1<<i for i in range(d)]
        for i,j,one in pairs:
            if H&(i|j) and (one or (H&(i|j))==(i|j)):
                u,v=bins[i.bit_length()-1],bins[j.bit_length()-1]
                if u!=v:
                    if (u|v).bit_count()>4:
                        return False
                    bins=[u|v if k==u or k==v else k for k in bins]
        return True
    for a in range(d,-1,-1):
        if any(possible(sum(1<<j for j in subset)) for subset in combinations(range(d),a)):
            return a
    raise AssertionError("The empty subset is allowed")


def requirements(items,S):
    counts=Counter()
    for i in S:
        T=[a.label[0] for a in items[i].parts]
        counts|=Counter(am.BIG if t==sep.K7 else t for t in T)
    return counts


@lru_cache(None)
def restrictions(n,remaining,c,needed):
    """Unused rank can always be filled by paths, with at most four equal low marks."""
    if remaining<0 or c<0 or not (remaining>=c>0 or remaining==c==0):
        return None
    @lru_cache(None)
    def bound(m,h,x):
        if h==0:
            assert not m
            return 0
        return max(capacity(T,x)+bound(m-T[1],h-1,x)
                   for T in order.sh.ex.components(n)
                   if (h==1 and T[1]==m) or h>1 and T[1]<=m-h+1)
    row=[Z]*n
    for t in LEVELS:
        v=sum(capacity(T,t) for T in needed)+bound(remaining,c,t)
        assert 0<=v<=n
        for i in range(v,n):
            row[i]=t
    bound.cache_clear()
    return tuple(row)


@lru_cache(None)
def prices(n):
    classes=am.scope(n,False)
    items,_=sep.build(n,HIGH,4)
    can,bond,_=sep.graph(n,items,HIGH)
    values={}
    def tally(c,T,E):
        for (f,x),v in zip(FEES,price_vector(E),strict=True):
            key=c,T,f,x
            values[key]=min(values.get(key,v),v)
    @lru_cache(None)
    def test(c,needed,E):
        left=n-sum(D[1] for D in needed)
        h=c-len(needed)
        B=restrictions(n,left,h,needed)
        if B is None:
            return None
        return tuple(max(q,y) for q,y in zip(E,B,strict=True))
    for S in order.lists(n,items,can,bond):
        E=order.envelope(n,HIGH,items,bond,S)
        base=requirements(items,S)
        for c,V in classes.items():
            known=tuple(sorted(base.elements()))
            B=test(c,known,E)
            if not B:
                continue
            tally(c,None,B)
            for T in V:
                D=B if base[T] else test(c,tuple(sorted(known+(T,))),E)
                if D:
                    tally(c,T,D)
    test.cache_clear()
    for c,V in classes.items():
        for T in V:
            for f,x in FEES:
                assert n*GRID>=values[c,T,f,x]>=values[c,None,f,x]>=0
    return {k:Q(v,GRID) for k,v in values.items()}


def heavy(T):
    if T[0] in "IBFH":
        h,=[(i,j) for i,j in combinations(range(T[1]),2) if order.sh.graph(T,5)[i][j]>=4]
        return h
    return ()


def excess(p):
    p.registry="clipped_lengths"
    before=len(p.B)
    tab=prices(p.n)
    whole=defaultdict(list)
    need=defaultdict(list)
    for c,D in p.classes.items():
        K=defaultdict(list)
        for T in D:
            m,e=p.pop[c,T]
            for i in range(T[1]):
                R=p.V[join("turn",c,T,i)]
                S=p.V[join("speed",c,T,i)]
                X=p.V[join("axis",c,T,i)]
                J=join(c,T,i)
                u=p.pos("excess_turn",J)
                v=p.pos("excess_speed",J)
                for a,q in enumerate((u-R+CUT*m,u-S+CUT*R, v-S+CAP*m,v-2*CUT*u,
                                     (1+CUT)*u-v,(1-CUT)*S-u,(1-CAP)*S-v)):
                    p.ge(join("excess_bound",J,a),q)
                K["turn",O].append(R)
                K["turn",CAP].append(R-u)
                K["speed",O].append(S)
                K["speed",CAP].append(S-v)
                K["half",O].append(X)
                # Convex f(y)=(1-sqrt(1-y))/(1+sqrt(1-y)) has increasing derivative.
                w=root(1-CAP,True)
                slope=down(1/(w*(1+w)**2))
                K["half",CAP].append(X-slope*v)
                Y=p.V[join("reversed",c,T,i)]
                for j,s in enumerate(FOOT):
                    a=(s*X+Y)/(1+s)
                    K[j,O].append(a)
                    K[j,CAP].append(a-down(s/(1+s*(1-CAP))**2)*v)
        powered=summ(p.pop[c,T][1] for T in D)
        for f,x in FEES:
            cost=tab[c,None,f,x]
            for t,j in enumerate((cost*(p.cm[c]-powered)+summ(tab[c,T,f,x]*p.pop[c,T][1] for T in D),
                                   summ(tab[c,T,f,x]*p.pop[c,T][0] for T in D)/c)):
                if f=="half":
                    need[t,f,x].append(j)
                else:
                    p.ge(join("ordered",t,c,f,int(x==O)),summ(K[f,x])-j)
            if f=="half":
                whole[x].extend(K[f,x])
        # At each heavy pair apply the mean bound after deleting its two directions.
        b=min(c,p.n-c)
        if b and p.n>=9:
            M=summ(p.pop[c,T][0] for T in D if heavy(T))
            used=summ(p.V[join("turn",c,T,i)]-p.V[join("excess_turn",c,T,i)]
                      for T in D for i in heavy(T))
            p.ge(join("clipped_copies",c),b*(summ(K["turn",CAP])-Q(p.n,2)*p.cm[c])-used+M)
    for (t,f,x),requests in need.items():
        p.ge(join("ordered_all",t,f,int(x==O)),summ(whole[x])-summ(requests))
    return dict(ordered_blocks=len(p.B)-before,observations=len(tab),profile_count=len(p.classes))


def apply_rows(p,masses,capacity=None):
    return dict(section_orders=excess(p),projected=proj.add(p),span=span.add(p,capacity),
                short_wall=close.add(p,masses))


def measure_clips(p,F,d):
    """An exact assignment to the two epigraph variables on the measured brackets."""
    count=0
    def high(*t):
        y=F(0)
        for a in t:
            if (a-y).sign()>0:
                y=a
        return y
    for c,T in p.pop:
        m=d[join("copies",c,T)]
        for i in range(T[1]):
            R=d[join("turn",c,T,i)]
            S=d[join("speed",c,T,i)]
            u=high(R-CUT*m,S-CUT*R)
            v=high(S-CAP*m,2*CUT*u)
            d[join("excess_turn",c,T,i)]=u
            d[join("excess_speed",c,T,i)]=v
            count+=1
    return count


def scalar_checks(n):
    tab=prices(n)
    full={}
    by_c={}
    for f,x in FEES:
        key=str(f)+"_"+str(x)
        by_c[key]={c:tab[c,None,f,x] for c in range(1,n+1)}
        full[key]=min(by_c[key].values())
    print("Minimum payments",n,{k:float(v) for k,v in full.items()},flush=True)
    return dict(dimension=n,prices=full,by_count=by_c,entries=len(tab))


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    bal.add(p,masses)
    crs.add(p,masses)
    tables,counts=paired.add(p,masses)
    pay.add(p,masses,tables)
    rows,ids,status=pos.add(p,masses,tables)
    old.add(p,masses,rows,ids)
    disks.add(p)
    apply_rows(p,masses)
    return p


def finish(p):
    P,obj=old.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+26)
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
    stats["circuits"]=old.add(p,masses,rows,ids)
    stats["circuits_measured"]=old.measure(Replay,p,F,d)
    stats["disks"]=disks.add(p,capacity)
    stats["disks_measured"]=disks.measure(p,d,F,capacity)
    stats.update(apply_rows(p,masses,capacity))
    stats["clip_entries"]=measure_clips(p,F,d)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
