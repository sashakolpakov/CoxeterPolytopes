"""All released subsets within one component. Couple them to the same polygon table."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from collections import Counter,defaultdict
from itertools import combinations
from . import compact_angular_projection as proj,compact_angular_sizes as kind
from . import compact_angular_poles as poles,compact_angular_product as products
from .compact_angular_projection import (Row,Z,O,HALF,join,up,down,BIG,choose,sumrow)
from .compact_angular_sizes import am
from . import compact_angular_bounds as parent,compact_angular_exchange as flex
from . import compact_angular_links as links,compact_angular_retentions as ret
from . import compact_angular_weighted as weighted
from .compact_angular_bounds import (net,tr,mat,im,dr,bal,crs,paired,pay,pos,old,disks,apply_rows,measure_clips)
DESCRIPTION="research/global_formulation/compact_angular_subsets.md"
LEVELS=(Q(1,6),Q(1,4),Q(1,3),HALF,Q(2,3))


@lru_cache(None)
def structure(T,U):
    """Return visible pairs and a maximum forest with fixed rational prices."""
    paths=am.paths(T)
    marks={i:i for i in U}
    edges=[]
    count=0
    def lower(ij):
        i,j=ij
        return kind.category(1,T,i,j)[1]
    for i,j in sorted(combinations(U,2),key=lower,reverse=True):
        if not any(paths[i][k]+paths[k][j]==paths[i][j] for k in U if k!=i and k!=j):
            count+=1
        if marks[i]!=marks[j]:
            edges.append((i,j))
            m,n=marks[i],marks[j]
            marks={q:m if x==n else x for q,x in marks.items()}
    assert len(edges)==len(U)-1
    assert len(edges)<=count<=len(U)
    return count,tuple(edges)


def paid(m,z,l,triangle):
    """Guaranteed savings. Here z is the sum of the two squared speeds."""
    assert 0<=l<1
    k=l*l
    out=[down(k/(1+k))*z,down(1-O/(1+l)**2)*z-up(2*l/(1+l)**2)*m]
    if not triangle:
        out.extend([down(k)*m,down(k/(1-k))*(2*m-z)])
    return out


def pair_rows(p):
    data={}
    cells=defaultdict(list)
    p.registry="tree_savings"
    for (c,T),(m,_) in p.pop.items():
        for i,j in combinations(range(T[1]),2):
            key,l,h=kind.category(c,T,i,j)
            tag=join(c,T,i,j)
            t=p.pos("pair_triangle",tag)
            v=p.pos("pair_tri_speed",tag)
            y=p.V[join("speed",c,T,i)]+p.V[join("speed",c,T,j)]
            g=p.pos("tree_gain",tag)
            p.ge(join("tri_count",tag),m-t)
            p.ge(join("tri_limit",tag),2*t-v)
            p.ge(join("nontri_speed",tag),y-v)
            p.ge(join("nontri_limit",tag),2*(m-t)-(y-v))
            p.ge(join("nontri_product",tag),y-v-down(2*l)*(m-t))
            p.ge(join("gain_cap",tag),up(h/(1+h))*y-g)
            cells[key].append((t,v))
            low=paid(t,v,l,True)
            high=paid(m-t,y-v,l,False)
            for a,x in enumerate(low):
                for b,w in enumerate(high):
                    p.ge(join("save_pair",tag,a,b),g-x-w)
            data[c,T,i,j]=(g,low,high)
    for key,entries in sorted(cells.items()):
        assert key[2]>0
        lhs=sumrow(p.V[join("size",s,3,*key)] for s in ("z","b","c"))
        rhs=p.V[join("face_speed",3,*key)]
        p.identity(join("triangle_nodes",*key),lhs,sumrow(x for x,_ in entries))
        p.identity(join("triangle_squares",*key),rhs,sumrow(y for _,y in entries))
    return data


def loss(p,c,T,U):
    """Enclose e_T - e_{T-U}. A one-node subset has exactly its axis square."""
    m,e=p.pop[c,T]
    if len(U)==T[1]:
        return e,e
    if len(U)==1:
        v=p.V[join("axis",c,T,U[0])]
        return v,v
    assert T!=BIG
    K=tuple(i for i in range(T[1]) if i not in U)
    def remain(which):
        return sumrow(b[which]*(1 if i==j else 2)*p.V[join("wall",c,T,i,j)]
                      for (i,j),b in proj.submatrix(T,K).items())
    return e-remain(1),e-remain(0)


def inside(p,gains):
    """Sum all observations within an occurrence by subset size and visible count."""
    totals={}
    p.registry="tree_loss"
    cuts=0
    for c,T in p.pop:
        r=T[1]
        for s in range(1,r+1):
            data=defaultdict(list)
            for U in combinations(range(r),s):
                low,high=loss(p,c,T,U)
                pairs,E=structure(T,U)
                y=sumrow(p.V[join("speed",c,T,i)] for i in U)
                cost=y-sumrow(gains[c,T,i,j][0] for i,j in E)
                if s>=2:
                    p.ge(join("tree_project",c,T,*U),cost-low)
                    cuts+=1
                data[pairs].append((cost,low,high))
            for t,b in data.items():
                totals[c,T,s,t]=(len(b),*(sumrow(z) for z in zip(*b,strict=True)))
    return totals,cuts


def totals_rows(p,tables):
    n=p.n
    out={}
    p.registry="all_subsets"
    samples=defaultdict(list)
    for (c,T,s,t),(L,cost,low,high) in tables.items():
        m,e=p.pop[c,T]
        o=n-T[1]
        other=sumrow(p.mark[c,D,T] for D in p.classes[c] if (c,D,T) in p.mark)
        for k in range(max(s,2),s+o+1):
            b=comb(o,k-s)
            j=choose(o-1,k-s-1) if o else 0
            # loss outside T is at least (k-s)/o of its total energy on average
            bond=t*(b*(L*m-low)-j*L*other)
            samples[c,k].append((b*cost,b*low,b*high,bond))
    for (c,k),collection in sorted(samples.items()):
        m=comb(n,k)*p.cm[c]
        cost,low,high,bond=(sumrow(v) for v in zip(*collection,strict=True))
        tag=join(c,k)
        w=p.pos("tree_cost",tag)
        e=p.pos("tree_debit",tag)
        b=p.pos("tree_bonds",tag)
        demand=p.pos("tree_demand",tag)
        p.identity(join("tree_price",tag),w,cost)
        p.ge(join("tree_loss_floor",tag),e-low)
        p.ge(join("tree_loss_cap",tag),high-e)
        p.identity(join("tree_income",tag),b,bond)
        p.ge(join("tree_cover",tag),w-e)
        p.ge(join("tree_demand_low",tag),demand-(m-w))
        p.ge(join("tree_demand_cap",tag),m-e-demand)
        out[c,k]=((m,w,e,b,demand),(cost,low,high,bond))
    assert len(out)==len(p.classes)*(n-1)
    return out

def charge_rows(p,stats):
    n=p.n
    paid={}
    caps=kind.capacities(p)
    q=sumrow(p.V[join("size_z",j,*key)] for key in caps for j in (3,5))
    for k in range(2,n+1):
        p.registry=join("product_price",k)
        weights=[stats[c,k][0] for c in p.classes]
        L=products.floor(k)[0]
        supply=sumrow(x[3] for x in weights)
        demand=sumrow(x[4] for x in weights)
        p.ge(join("count_products",k),supply-L*demand)
        if k==2:
            continue
        use=sumrow(comb(n-t,k-t)*stats[c,t][0][2] for t in range(2,min(k,5)+1) for c in p.classes)
        for j,u in enumerate(LEVELS):
            r=u/(1+u)
            for variant in range(4 if k==3 else 2):
                mode=variant//2
                correction=Q(1,5 if mode else 10) if variant%2 else Z
                a=(1-u)/u+correction*u*(3*u*u-2)/(1+u)**2
                b=(1-u)**2/u*(1-2*correction*u*u)
                assert a>0 and b>0 and a-b<=1-r
                expense=[]
                for c in p.classes:
                    m,w,e,_,_=stats[c,k][0]
                    rhs=a*m-b*w-(1 if mode else 1-r)*e
                    tag=join("failed_fee",variant,k,j,c)
                    v=p.pos(tag)
                    p.ge(tag+"_pay",v-rhs)
                    p.ge(tag+"_cap",a*m-v)
                    paid[tag]=rhs
                    expense.append(v)
                available=a*(Q(4,3)*supply+(n-2)*q) if mode else (a/L)*supply+r*use
                p.ge(join("last_edge",variant,k,j),available-sumrow(expense))
    return paid


def add(p):
    b=len(p.B)
    a=len(p.V)
    gains=pair_rows(p)
    tables,n=inside(p,gains)
    values=totals_rows(p,tables)
    fees=charge_rows(p,values)
    info=dict(internal_pairs=len(gains),local_cuts=n,table_keys=len(tables),
              costs=len(values),fees=len(fees),new_blocks=len(p.B)-b,new_columns=len(p.V)-a)
    return (gains,values,fees),info


def measure(fixture,p,F,d,reg):
    _,_,dot,walls,G,V,P,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(P,norms,strict=True)]
    f=[-dot(z,w) for w in walls]
    delta=-dot(z,z)
    ts=sorted(set(t for u in p.classes.values() for t in u))
    seen=Counter()
    gains,values,fees=reg
    zero=F(0)
    @lru_cache(None)
    def height(S):
        if not S:
            return delta
        J=sorted(S)
        B=fixture.inverse([[G[i][j] for j in J] for i in J],F)
        v=[f[i] for i in J]
        return delta+sum((v[r]*x*v[s] for r,row in enumerate(B) for s,x in enumerate(row)),zero)
    for v,I in enumerate(V):
        components=am.match_components(I,G,ts)
        c=len(components)
        assert height(frozenset(I))==H[v]
        endpoint={}
        for i in I:
            q,=[w for w,A in enumerate(V) if v!=w and set(I)-{i}<=set(A)]
            a=dot(P[v],P[q])
            h,=set(V[q])-set(I)
            endpoint[i]=(h,1-norms[v]*norms[q]/(a*a))
        for T,L in components:
            for i,j in combinations(range(T[1]),2):
                h,x=endpoint[L[i]]
                b,y=endpoint[L[j]]
                if h==b:
                    d[join("pair_triangle",c,T,i,j)]+=H[v]
                    d[join("pair_tri_speed",c,T,i,j)]+=H[v]*(x+y)
                    seen["internal_triangles"]+=1
        for k in range(2,p.n+1):
            for U in combinations(I,k):
                d[join("tree_debit",c,k)]+=H[v]-height(frozenset(I).difference(U))
                seen["corners"]+=1
    def read(row):
        return am.element_value(row,d,F)
    def largest(b):
        high=zero
        for row in b:
            v=read(row)
            if (v-high).sign()>0:
                high=v
        return high
    for key,(_,low,high) in gains.items():
        d[join("tree_gain",*key)]=largest(low)+largest(high)
    for (c,k),((m,w,e,_,_),(cost,lo,hi,bond)) in values.items():
        d[join("tree_cost",c,k)]=read(cost)
        d[join("tree_bonds",c,k)]=read(bond)
        d[join("tree_demand",c,k)]=largest([m-w])
        assert (read(e)-read(lo)).sign()>=0 and (read(hi)-read(e)).sign()>=0
    for key,row in fees.items():
        d[key]=largest([row])
    return dict(counts=dict(seen),face_heights=height.cache_info().currsize,prices=len(fees))



def directional(p):
    """Compare nonadjacent polygon vertices with their own bisector projections."""
    rows=defaultdict(list)
    for key,(l,*_) in kind.capacities(p).items():
        assert 0<=l<1
        for size in (4,5):
            z,b,c=(p.V[join("size_"+s,size,*key)] for s in ("z","b","c"))
            E=b+c
            q=HALF*(E-c/l) if l else Row()
            rho=down(am.root((1+l)/(1-l)))
            # If q is negative, q_true>=0 still implies rho_true*q_true>=rho*q.
            rows["paired",key[0],size].append(2*E-(rho-1)*z-rho*q)
            v=O if size==4 else Q(3,2)
            coefficient=down(v*am.root(O/(1-l))-(1+v)*HALF)
            rows["bisector",key[0],size].append(E-q-coefficient*z)
    for key,V in rows.items():
        p.ge(join("nonadjacent",*key),sumrow(V))
    return len(rows)


def full_rows(p):
    data,info=add(p)
    info["arrival"]=poles.add(p)
    info["tilt"]=flex.add(p)
    info["directions"]=directional(p)
    info["links"]=links.add(p)
    info["areas"]=weighted.areas.add(p)
    info["weighted"]=weighted.add(p)
    info["retention"]=ret.add(p)
    return data,info


def make(n,mode):
    p=parent.make(n,mode)
    _,info=full_rows(p)
    print("Subset lift",info,flush=True)
    return p


def finish(p):
    P,obj=parent.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+27)
    return P,obj


# The original regression finalizes its matrices as soon as it fills the prices.
# Keep the same explicit order here, inserting the new rows before finalization.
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
    state,stats["subsets"]=full_rows(p)
    stats["subsets_measured"]=measure(Replay,p,F,d,state)
    stats["links_measured"]=links.measure(Replay,p,F,d)
    stats["weighted_measured"]=weighted.measure(Replay,p,F,d)
    stats["retained_actual"]=ret.measure(Replay,p,F,d)
    print("Measured subsets",stats["subsets_measured"],flush=True)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
