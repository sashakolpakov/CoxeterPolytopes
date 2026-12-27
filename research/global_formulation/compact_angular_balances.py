"""Linear measurements at one component, one section, and both ends of a leg.

Stages of this extension use only the measured observations in the
parent model. Conditional disagreements are charged before averaging.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from . import compact_angular_network as net,compact_angular_slots as slot
from . import compact_angular_affine as ab,compact_angular_legs as leg
from . import compact_angular_shared as sh,compact_angular_conjugates as alg
from . import compact_angular_section as sec,compact_angular_returns as ret
from . import compact_angular_alignment as align,compact_angular_reversal as rev
from . import compact_angular_completion as comp,compact_angular_groups as gr
from . import compact_angular_model as am,compact_angular_census as census
from . import compact_angular_directions as dr,compact_angular_images as im
from . import compact_angular_matching as mat,compact_angular_transport as tr
from . import compact_angular_sizes as kind,compact_angular_extension as ex
from . import compact_angular_moments as mixed,compact_angular_prisms as prism
from . import compact_angular_rectangles as rect
from .compact_distances import Row,O,Z,HALF,root
from .compact_angular_model import join,up,down

DESCRIPTION="research/global_formulation/compact_angular_balances.md"
summ=gr.sumrow


@lru_cache(10000)
def slot_marks(x):
    return ret.marked_values((x,))


def observations(p,masses):
    """Read the parent observations. No new variable or new support selection."""
    D=defaultdict(lambda:defaultdict(list))
    L=defaultdict(list)
    R=defaultdict(list)
    count=Counter()
    for k,(g,U,P) in enumerate(comp.completions(p.n)):
        a,A=gr.catalog()[g]
        if not alg.projected(U):
            continue
        S=range(a+1)
        speed=ret.secants(U)
        W=dr.images(p,k,U)
        for h,star in sh.projected_group(p.n,g,U,P):
            s=sh.signature(g,U,h,star)
            if not slot.eligible(s):
                continue
            for q in range(1,p.n+1):
                if join("ordinary",k,q) not in p.V:
                    continue
                c=census.face_count(U,A,S,q,{h})
                y=p.V[join("ordinary",k,q)]
                z=p.V[join("baseheight",k,q)]-y
                D[s][c].append((y,z))
            # A walk visiting sides of a single component belongs to a unique
            # occurrence. Ambiguous roles contribute only to upper bounds.
            for J,pool in P[h]:
                pattern=tuple(sorted((A[h][i],alg.div(s[1],alg.sub(alg.ONE,speed[h][i]))) for i in J))
                X={x for x in slot.slots(s) if slot_marks(x)==pattern}
                assert X
                count["cluster_roles"]+=1
                count["unique_roles"]+=int(len(X)==1)
                terms=[v for B,v in W.items() if B and set(B)<=set(J)]
                lo,hi=net.sums(terms)
                if len(X)==1:
                    x,=X
                    L[s,x].append(lo)
                for x in X:
                    R[s,x].append(hi)
    result={}
    for s,m in masses.items():
        if not slot.eligible(s):
            continue
        by={c:net.sums(rows) for c,rows in D[s].items()}
        d,b=net.sums(list(by.values()))
        counts=Counter(slot.slots(s))
        n=Counter(x[0] for x in slot.slots(s))
        lo={x:summ(L[s,x]) for x in counts}
        hi={x:summ(R[s,x]) for x in counts}
        result[s]=by,d,b,counts,n,lo,hi,m
    p.ge("balance_singular_records",-summ(m for s,m in masses.items() if s not in result))
    return result,dict(count)


def policies(n):
    """Use all local prices. Distinct sign patterns have disjoint populations."""
    signed=defaultdict(dict)
    groups=defaultdict(list)
    for T,f,index,quotes,_,_ in slot.books(n):
        if f:
            signed[T][f]=(index,quotes)
        else:
            groups[T].extend({q:v[i] for q,i in index.items() if v[i]} for v in quotes)
    for T,data in signed.items():
        for j in range(max(len(V) for index,V in data.values())):
            row={}
            for index,V in data.values():
                v=V[j%len(V)]
                row.update({q:v[i] for q,i in index.items() if v[i]})
            groups[T].append(row)
    for T,options in sorted(groups.items()):
        result=[]
        for v in options:
            if not v or any(all(u.get(k,Z)>=x for k,x in v.items()) for u in result):
                continue
            result=[u for u in result if not all(v.get(k,Z)>=x for k,x in u.items())]
            result.append(v)
        for j,v in enumerate(result):
            yield T,j,v


def ordinary(p):
    cells=defaultdict(lambda:[[],[],[]])
    for (c,T),(m,e) in p.pop.items():
        d=m-e-summ(p.mark[c,U,T] for U in p.classes[c] if (c,U,T) in p.mark)
        for dst,val in zip(cells[c,T],(d,m-d,e),strict=True):
            dst.append(val)
        for U in p.classes[c]:
            if (c,T,U) not in p.pair:
                continue
            t=next((join("ordinary_pair",c,X,Y) for X,Y in [(T,U),(U,T)]
                    if join("ordinary_pair",c,X,Y) in p.V))
            b=p.V[t]
            for dst,val in zip(cells[c,T,U],(b,p.pair[c,T,U]-b,p.mark[c,T,U]),strict=True):
                dst.append(val)
    table={key:tuple(summ(u) for u in rows) for key,rows in cells.items()}
    for k,(d,b,e) in table.items():
        for dst,val in zip(cells[k[1:]],(d,b,e),strict=True):
            dst.append(val)
    return {key:tuple(summ(u) for u in rows) for key,rows in cells.items()}


def contact_rows(p,obs):
    """Count the occurrences, both parts of their energy, and their forced partners."""
    capacity=ordinary(p)
    stats=Counter()
    for T,num,prices in policies(p.n):
        p.registry=join("slot_balance",T,num)
        stats["contact_policies"]+=1
        used=defaultdict(lambda:[[],[],[],[]])
        def debit(key,coef,d,b,e=None,w=None):
            for r,v in enumerate((d,b,e,w)):
                if v:
                    used[key][r].append(coef*v)
        for (s,x),v in prices.items():
            by,d,b,freq,n,lo,hi,m=obs[s]
            r=freq[x]
            e=lo[x]
            # At the chosen occurrence, other components carry at least
            # all the nonempty weights omitting h that were not seen here.
            outside=r*(m-d-b)-hi[x]
            debit((T,),v,r*d,r*(m-d),e,outside)
            for c,(u,y) in by.items():
                debit((c,T),v*r,u,y)
            for U,k in n.items():
                l=k-int(T==U)
                if not l:
                    continue
                # One incidence per ordered pair of actual occurrences.
                debit((T,U),v*l,r*d,r*(m-d),e,outside)
                for c,(u,y) in by.items():
                    debit((c,T,U),v*l*r,u,y)
        for k,rows in used.items():
            d,b,e=capacity.get(k,(Row(),)*3)
            for j,(cap,terms) in enumerate(zip((d,b,e,b-e),rows,strict=True)):
                if terms:
                    p.ge(join("slot_price",T,num,*k,j),cap-summ(terms))
                    stats["contact_costs"]+=1
    return dict(stats)

@lru_cache(200000)
def speed(d,e):
    """A rational interval for the squared tangent of the sum of two legs."""
    def value(high):
        x=root(leg.enclosure(d)[int(high)],high)
        y=root(leg.enclosure(e)[int(high)],high)
        assert 0<=x<=1 and 0<=y<=1
        u=((x+y)/(1+x*y))**2
        return min(O,(up if high else down)(u))
    return value(False),value(True)


def contacts(n,obs):
    """Group the possible directed observations by the retained contact base."""
    grouped=defaultdict(list)
    for s in sorted(obs):
        B,M,E=leg.observation(s)
        for k,j,f in sec.positions(n,s):
            if k<0:
                grouped[B].append((s,f,alg.ZERO,None))
            else:
                D,V=align.view(s,k,j)
                grouped[D].append((s,f,V[3],V))
    return dict(grouped)


def edges(n,B,events):
    D=[{} for e in events]
    for i,(s,f,d,X) in enumerate(events):
        for j in range(i,len(events)):
            t,g,e,Y=events[j]
            if not X and not Y:
                continue
            if not (X and Y) and not prism.zero(n,B,X or Y):
                continue
            if X and Y and not align.labels(n,B,X,Y):
                continue
            lo,hi=speed(d,e)
            D[i][j]=D[j][i]=lo,hi
    return D


def orders(entries):
    m=len(entries)
    f=tuple(sorted(range(m),key=lambda i:leg.enclosure(entries[i][2])[0]))
    g=tuple(sorted(range(m),key=lambda i:(-entries[i][0][0],leg.enclosure(entries[i][2])[0])))
    return sorted({f,f[::-1],g,g[::-1]})


def proposals(n,B,entries,D,ordinary=False):
    """Feasible linear prices for the two ends of every possible observation pair."""
    budget=leg.bound(n,B)[1]
    weight=[s[0] for s,_,_,_ in entries]
    limit=[a*speed(d,budget)[0] for a,(s,c,d,V) in zip(weight,entries,strict=True)]
    m=len(entries)
    low=tuple(min([limit[i]]+[weight[i]*u for u,v in D[i].values()]) for i in range(m))
    options={low}
    for order in orders(entries):
        price=[Z]*m
        for i in order:
            x=limit[i]
            for j,(u,v) in D[i].items():
                if i==j:
                    x=min(x,weight[i]*u)
                    continue
                diff=weight[j]*u-price[j]
                r=O if ordinary else O-v
                if not r:
                    assert diff>=0
                    x=min(x,weight[i]*u)
                else:
                    x=min(x,weight[i]*u+(r*diff if diff>=0 else diff/r))
            assert x>=0
            price[i]=down(x)
        options.add(tuple(price))
    for y in options:
        assert all(Z<=y[i]<=limit[i] for i in range(m))
        for i,row in enumerate(D):
            for j,(u,v) in row.items():
                r=O if ordinary else O-v
                assert weight[i]*u-y[i]+r*(weight[j]*u-y[j])>=0
    return low,[v for v in sorted(options) if not any(
            z!=v and all(x>=y for x,y in zip(z,v,strict=True)) for z in options)]


def exterior(p,obs):
    """One measured speed coordinate per base. All other coordinates already exist."""
    grouped=contacts(p.n,obs)
    stats=Counter()
    total=[]
    ids={}
    for a,B in enumerate(sorted(grouped)):
        E=grouped[B]
        D=edges(p.n,B,E)
        low,Y=proposals(p.n,B,E,D)
        _,O0=proposals(p.n,B,E,D,True)
        stats["base_types"]+=1
        stats["orientations"]+=len(E)
        stats["aligned_orientations"]+=sum(len(r) for r in D)
        prices=[]
        M=[f*obs[s][-1] for s,f,d,X in E]
        W=[f*obs[s][1] for s,f,d,X in E]
        for v in Y:
            prices.append(summ(y*m for y,m in zip(v,M,strict=True)))
        for v in O0:
            if v in Y:
                continue
            prices.append(summ(b*m+(u-b)*r for b,m,u,r in zip(low,M,v,W,strict=True)))
        if len(prices)==1:
            total.append(prices[0])
            continue
        ids[B]=a
        s=p.pos("section_speed",a)
        total.append(s)
        for k,row in enumerate(prices):
            p.ge(join("section_leg",a,k),s-row)
            stats["section_prices"]+=1
    avail=(p.n-1)*summ(p.V[join("speed",c,T,i)] for c,T in p.pop for i in range(T[1]))
    used=[]
    for s,row in obs.items():
        _,marks,_=leg.observation(s)
        own=sum((net.value("speed",u) for T,i,u in marks),Z)
        used.append((s[0]-1)*own*row[-1])
    p.ge("section_speed_budget",avail-summ(used)-summ(total))
    stats["new_speed_coordinates"]=len(ids)
    return dict(stats),ids


def sections(p,obs):
    """Proportionality by orbit uses both counts and the common height of each class."""
    p.registry="section_partitions"
    stats=Counter()
    for idx,(tag,rows) in enumerate(sorted(sec.tags(p.n).items())):
        table=defaultdict(lambda:[[],[]])
        for (orb,s),k in rows.items():
            if s not in obs:
                continue
            _,d,b,*_=obs[s]
            table[orb][0].append(k*d)
            table[orb][1].append(k*b)
        expected=sec.marginals(tag)
        ref=expected[0]
        for j,x in enumerate(expected[1:]):
            for k in (0,1):
                y=len(ref)*summ(table[x][k])-len(x)*summ(table[ref][k])
                if y:
                    p.identity(join("section_orbit",idx,j,k),y,Row())
                    stats["orbit_equalities"]+=1
    costs,index=exterior(p,obs)
    stats.update(costs)
    return dict(stats),index


def measure_speeds(fixture,p,F,d,index):
    """Directly measure each speed budget on the actual exterior directions."""
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    ts=ex.components(p.n)
    tables={(g,U):P for g,U,P in comp.completions(p.n)}
    def label(i,j):
        x=leg.to_field(-G[i][j]/2)
        m,=[m for m,y in alg.C.items() if y==x]
        return m
    stats=Counter()
    for g,U,S,R in comp.measured_sides(G,V):
        for h,star in sh.projected_group(p.n,g,U,tables[g,U]):
            s=sh.signature(g,U,h,star)
            assert slot.eligible(s)
            v,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{S[h]}]
            H=dot(z,rays[v])
            mass=H*H/norms[v]
            for j in R:
                J=set(V[v])-{j}
                q,=[t for t,I in enumerate(V) if t!=v and J<=set(I)]
                b=dot(rays[v],rays[q])
                speed0=1-norms[v]*norms[q]/(b*b)
                cells=[]
                for T,L in am.match_components(tuple(sorted(J)),G,ts):
                    ties=tuple((r,label(S[h],u)) for r,u in enumerate(L) if G[S[h]][u]!=0)
                    if ties:
                        cells.append(sh.code(T,5,(),ties))
                B=tuple(sorted(cells))
                stats["exterior_edges"]+=1
                if B in index:
                    d[join("section_speed",index[B])]+=s[0]*mass*speed0
                    stats["paid_edges"]+=1
    assert stats["exterior_edges"]==360
    return dict(stats)

def small_columns(p,i,E,left,right,close,angles,ledger,side):
    """One unoriented finite profile, with both directions using the same observations."""
    w,g,h=rev.H(E)
    z=p.pos("finite_z",i)
    x=p.pos("finite_x",i)
    identical=left[:2]==right[:2] and E==rev.reverse(E)
    y=x if identical else p.pos("finite_y",i)
    lo,hi=leg.enclosure(w)
    assert lo>1
    p.ge(join("finite_sum",i),(hi-1)*z-x-y)
    for j,(r,t) in enumerate(((O,O),(O,3*O),(3*O,O),(O,10*O),(10*O,O))):
        if identical and r>t:
            continue
        p.ge(join("finite_distance",i,j),r*x+t*y-tr.cost(lo,r,t)*z)
    for (k,t,s),a,b in [(left,x,y)]+([] if identical else [(right,y,x)]):
        assert s[1]==(g if a is x else h) or identical
        for table,value in zip(side[k,t],(z,a,b),strict=True):
            table.append(value)
        speed0=mixed.rate(1-1/lo,1-1/hi)
        mixed.aggregate(p,angles,t,*speed0,((z,z),(a,a),(b,b)),True)
        other=Counter(e[0] for row in s[2] for e in row if not e[2])
        mixed.put(ledger,t,other,z+a,a)
        if alg.rational(s[1],1)<=0:
            close[s].append(z+a)


def endpoint_rows(p,k,r,A,B,side,order,tables,ledger,seen):
    a,b=order[k],order[r]
    def actual(i,t):
        return tuple(v-summ(z) for v,z in zip(tr.read(p,i,t),side[i,t],strict=True))
    left={t:actual(a,t) for t in A}
    right={t:actual(b,t) for t in B}
    class Extra:
        @staticmethod
        def ge(name,q):
            if q and seen.get(name)!=q and seen.get("common_"+name)!=q:
                p.ge("balanced_"+name,q)
    tr.hall(Extra,a,b,A,left,right)
    tr.price_rows(Extra,k,a,b,A,left,right)
    for t,V in A.items():
        z,x,y=left[t]
        tag=mat.name(a,*t)
        if not V:
            Extra.ge(join("common_empty",tag),-z-x-y)
            if any(side[a,t]):
                for j,v in enumerate((z,x,y)):
                    Extra.ge(join("residual_sum",tag,j),v)
            continue
        if any(side[a,t]):
            for j,v in enumerate((z,x,y)):
                Extra.ge(join("remaining_end",tag,j),v)
        l=min(v[0] for v in V.values())
        h=max(v[1] for v in V.values()) if all(v[1] is not None for v in V.values()) else None
        lo,hi=mixed.rate(1-1/l,1-1/h if h else O)
        mixed.aggregate(p,tables,t,lo,hi,tuple((u,u) for u in left[t]),True)
        lower=None
        for val in V.values():
            terms=Counter(dict(val[2]))
            lower=terms if lower is None else lower&terms
        mixed.put(ledger,t,lower,z+x,x)
        for u,val in V.items():
            if len(B[u])==1:
                z0,y0,x0=right[u]
                mixed.put(ledger,t,Counter(dict(val[2]))-lower,z0+x0,x0)
        for j,(s,q) in enumerate(((O,O),(3*O,O),(O,3*O))):
            Extra.ge(join("paired_sides",tag,j),s*x+q*y-tr.cost(l,s,q)*z)
        if h is not None:
            Extra.ge(join("finite_partner",tag),(h-1)*z-x-y)


def revised_singles(p,angles,ledger):
    """Refine both orientations even when all profiles in the row stay above one."""
    p.registry="reversed_profiles"
    stats=Counter()
    seen={b["name"]:b["entries"][0][0] for b in p.B if len(b["entries"])==1}
    order={k:i for i,k in enumerate(ex.template_list())}
    side=defaultdict(lambda:[[],[],[]])
    close=defaultdict(list)
    for k,r,A,B,_ in ab.graphs(p.n):
        L={t:{} for t in A}
        R=L if k==r else {u:{} for u in B}
        for t,X in A.items():
            for u,entry in X.items():
                if k==r and u<t:
                    continue
                D=rev.oriented(p.n,k,t,u,entry)
                if D is None:
                    val=entry
                else:
                    values=[]
                    for E,(s,v) in sorted(D.items()):
                        if min(alg.rational(s[1],1),alg.rational(v[1],1))<=0:
                            if (k,t)==(r,u) and E>rev.reverse(E):
                                assert rev.reverse(E) in D
                                continue
                            small_columns(p,stats["tracked_pairs"],E,(order[k],t,s),(order[r],u,v),
                                          close,angles,ledger,side)
                            stats["tracked_pairs"]+=1
                        else:
                            values.append(leg.enclosure(rev.H(E)[0]))
                    if not values:
                        stats["split_or_absent"]+=1
                        continue
                    l,h,here,there=entry
                    assert h is not None
                    val=(max(l,min(a for a,b in values)),min(h,max(b for a,b in values)),here,there)
                lo,hi,here,there=val
                assert hi is None or lo<=hi
                L[t][u]=val
                R[u][t]=lo,hi,there,here
        endpoint_rows(p,k,r,L,R,side,order,angles,ledger,seen)
        if k!=r:
            endpoint_rows(p,r,k,R,L,side,order,angles,ledger,seen)
    for k,points in mat.indices(p.n).items():
        if k[0]!=1 or k[1][0][1]!=0:
            continue
        for t in points:
            l=mat.entry(p.n,k,t)[1]
            hi=tr.strip.root_data(t)[2]
            bounds=mixed.rate(max(l*l,1-1/hi),O)
            existing=tr.read(p,order[k],t)
            mixed.aggregate(p,angles,t,*bounds,tuple((v,v) for v in existing),True)
    return {s:summ(L) for s,L in close.items()},dict(stats)


def moments(p):
    """The original angle and tangent marginals, with the refined singleton split."""
    class Existing:
        level=1
        V=p.V
        pop=p.pop
        pair=p.pair
        mark=p.mark
        n=p.n
        classes=p.classes
        @staticmethod
        def pos(*x):
            return p.V[join(*x)]
        @staticmethod
        def ge(*args):
            pass
    angles=defaultdict(lambda:[[] for _ in range(8)])
    ledger=defaultdict(lambda:[[],[]])
    bounds=mixed.envelopes(Existing)
    mixed.groups(p,angles,ledger)
    close,stats=revised_singles(p,angles,ledger)
    class Price(Existing):
        @staticmethod
        def ge(name,q):
            p.ge("balanced_"+name,q)
    mixed.pay(Price,ledger)
    assert set(angles)<=set(bounds)
    for t,(a,b,U,V,x) in bounds.items():
        l,u,v,h,L,H,m,M=map(summ,angles[t])
        for j,z in enumerate((b-l,b-u,b-v,h-a,U-L,H-U,V-m,M-V)):
            p.ge(join("balanced_moment",*t,j),z)
    return close,stats


def together(p,obs,close):
    marks={s:row[-1] for s,row in obs.items() if alg.rational(s[1],1)<=0}
    marks.update(close)
    blocks=[]
    stats=Counter()
    for f,group in net.coverage(p.n,marks):
        if not f or not any(s[0]==1 for s in group):
            continue
        sizes,K,ids=net.use(p.n,group)
        quotes=net.prices(p.n,sizes,K)
        blocks.append((ids,quotes))
        stats["singleton_letters"]+=sum(s[0]==1 for s in group)
        stats["together_quotient"]+=len(sizes)
    # Include any other active sign patterns in the same inequality.
    remaining=[s for s in marks if not any(s in ids for ids,H in blocks)]
    for j in range(max((len(H) for ids,H in blocks),default=0)):
        paid=[Q(s[0],p.n)*marks[s] for s in remaining]
        for ids,H in blocks:
            v=H[j%len(H)]
            paid.extend(v[i]*marks[s] for s,i in ids.items())
        p.ge(join("balanced_together",j),p.total-summ(paid))
        stats["together_prices"]+=1
    return dict(stats)

def reciprocals(p,T,I,J,ranges,a):
    """The two moments are reciprocals at each occurrence, with common weight m."""
    D=p.pos("arc_count",a)
    m=p.pos("arc_square",a)
    s=p.pos("arc_forward",a)
    r=p.pos("arc_backward",a)
    p.ge(join("arc_ordinary",a),m-D)
    V=rect.union([v for l,w,K in ranges for v in K])
    W=[(Q(x,rect.M),Q(y,rect.M)) for x,y in V]
    lo,hi=W[0][0],W[-1][1]
    assert 0<lo<=hi<=1
    p.ge(join("arc_speed_min",a),s-lo*m)
    p.ge(join("arc_speed_max",a),hi*m-s)
    p.ge(join("arc_secant",a),(lo+hi)*m-s-lo*hi*r)
    for i,((_,x),(y,_)) in enumerate(zip(W,W[1:])):
        p.ge(join("arc_gap",a,i),s+x*y*r-(x+y)*m)
    for i,t in enumerate(sorted({lo,hi,(lo+hi)/2,root(lo*hi)})):
        p.ge(join("arc_tangent",a,i),s+t*t*r-2*t*m)
    if p.level==2:
        p.psd(join("arc_matrix",a),[[s,m],[m,r]])
    speed={}
    for x in I:
        k,K=rect.corr(T,I[0],x)
        speed[x]=Q(rect.M,K)*s,Q(rect.M,k)*s
    k,K=rect.corr(T,I[0],J[0])
    for y in J:
        j,H=rect.corr(T,J[0],y)
        speed[y]=Q(k,H)*r,Q(K,j)*r
    return D,m,speed


def rectangles(p):
    """Count ordinary and squared-height corners in each complete path."""
    p.registry="lambert_paths"
    index={}
    caps=ordinary(p)
    old=kind.capacities(p)
    used=defaultdict(lambda:[[],[],[],[]])
    axis=defaultdict(lambda:[[],[],[]])
    stats=Counter()
    for (c,T),(mT,eT) in p.pop.items():
        if T[1]<3:
            continue
        cap=caps[c,T][0]
        corner=defaultdict(lambda:[[],[]])
        for (I,J),ranges in rect.paths(p.n,T).items():
            if not ranges:
                continue
            a=index[c,T,I,J]=len(index)
            D,m,speed=reciprocals(p,T,I,J,ranges,a)
            for x in I:
                for y in J:
                    key=kind.category(c,T,x,y)[0]
                    r,label,d,bucket=key
                    assert (label>2)==(x==I[-1] and y==J[-1])
                    lo=speed[x][0]+speed[y][0]
                    hi=speed[x][1]+speed[y][1]
                    for row,val in zip(used[key],(D,m,lo,hi),strict=True):
                        row.append(val)
                    pair=tuple(sorted((x,y)))
                    corner[pair][0].append(D)
                    corner[pair][1].append(m)
                    for i in (x,y):
                        for row,val in zip(axis[c,T,i],(m,*speed[i]),strict=True):
                            row.append(val)
            stats["retained_paths"]+=1
        for pair,(D,m) in corner.items():
            tag=join(c,T,*pair)
            p.ge(join("arc_capacity",tag),cap-summ(D))
            p.ge(join("arc_excess",tag),mT-cap-summ(m)+summ(D))
            stats["corner_rooms"]+=1
    for (c,T,i),(L,S,R) in axis.items():
        weight=p.pop[c,T][0]
        speed=p.V[join("speed",c,T,i)]
        t=T[1]-1
        p.ge(join("arc_axis_min",c,T,i),t*speed-summ(S))
        p.ge(join("arc_axis_max",c,T,i),t*(weight-speed)-summ(L)+summ(R))
    right=defaultdict(list)
    costs=defaultdict(list)
    centre=defaultdict(lambda:[[],[]])
    allowance=defaultdict(lambda:[[],[]])
    for key,(k,K,*rest) in old.items():
        r,label,d,bucket=key
        if not d:
            right[r].append(summ(p.V[join("size",u,4,*key)] for u in ("b","c")))
            allowance[r][0].append(p.V[join("ordinary_quad",*key)]-p.V[join("right_count",*key)])
            allowance[r][1].append(p.V[join("face_bonded",4,*key)])
            continue
        tag=join(*key)
        ftag=join(4,tag)
        D,m,lo,hi=map(summ,used[key])
        quad_count=p.V[join("ordinary_quad",tag)]
        z,b,t=[p.V[join("size",s,ftag)] for s in ("z","b","c")]
        w=p.V[join("face_speed",ftag)]
        ZQ=z+b+t
        if d>=2:
            num=p.V.get(join("lambert_count",tag),Row())
            L=p.V.get(join("lambert_mass",tag),Row())
            p.identity(join("arc_count_marginal",tag),D,num)
            p.ge(join("arc_on_positive",tag),m-L)
            p.ge(join("arc_remaining",tag),b+t+L-m)
        elif m:
            L=p.pos("arc_bond_height",tag)
            p.ge(join("arc_bond_min",tag),L-D)
            p.ge(join("arc_bond_upper",tag),m-L)
            p.ge(join("arc_bond_count",tag),quad_count-D)
            p.ge(join("arc_bond_mass",tag),z-L-quad_count+D)
            p.ge(join("arc_bond_excess",tag),b+t+L-m)
            centre[r][0].append(D)
            centre[r][1].append(L)
        if m:
            p.ge(join("arc_distance",tag),(1-k*k)*L-(1+k*k)*m+hi)
            A=2*root(1+k)+k-2
            B=2*root(1/(1-k))+root((1+k)/(1-k))-3
            for a in (0,1,2,4,8):
                value=down(2*(A+a*B)/(3+a))
                costs[r,a].append(value*L-a*(m-L))
            p.ge(join("arc_cost",tag),w-lo-down(2*k)*(ZQ-m))
            p.ge(join("arc_credit",tag),2*(ZQ-m)+hi-w)
            stats["aggregate_prices"]+=1
    for r,pair in centre.items():
        D,L=map(summ,pair)
        X,Y=map(summ,allowance[r])
        p.ge(join("arc_bond_three",r),X-3*D)
        p.ge(join("arc_bond_three_excess",r),Y-X-3*(L-D))
    for (r,a),terms in costs.items():
        p.ge(join("arc_right_vertices",r,a),summ(right[r])-summ(terms))
    return dict(stats),index


def measure_rectangles(fixture,F,d,index):
    _,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    counts=Counter()
    for p,T,E,c,I,J,l,r,m in rect.sample(fixture):
        a=index[c,T,I,J]
        q,=[q for q,K in enumerate(V) if q!=p and set(V[p])-{E[I[0]]}<=set(K)]
        y=dot(rays[p],rays[q])
        s=1-norms[p]*norms[q]/(y*y)
        for k,v in zip(("count","square","forward","backward"),(delta,m,m*s,m/s),strict=True):
            d[join("arc",k,a)]+=v
        key=kind.category(c,T,I[-1],J[-1])[0]
        R=sorted(set(V[p])-{E[I[-1]],E[J[-1]]})
        C=fixture.inverse([[G[i][j] for j in R] for i in R],F)
        f=[-dot(z,walls[i]) for i in R]
        value=delta+sum((C[u][v]*x*y for u,x in enumerate(f) for v,y in enumerate(f)),F(0))
        d[join("arc_bond_height",*key)]+=value
        counts["rectangles"]+=1
        counts["unbonded"]+=len(I)*len(J)-1
    assert counts["unbonded"]==102
    return dict(counts)

def add(p,masses):
    p.registry="slot_balance"
    obs,stats=observations(p,masses)
    stats.update(contact_rows(p,obs))
    stats0,index=sections(p,obs)
    stats.update(stats0)
    close,counts=moments(p)
    stats.update(counts)
    stats.update(together(p,obs,close))
    extra,rectangles_seen=rectangles(p)
    stats.update(extra)
    return stats,(index,rectangles_seen)


def make(n,mode):
    p=net.occ.path.make(n,mode)
    registry=net.occ.add(p)
    data,stats,masses=net.add(p,registry)
    add(p,masses)
    return p


def finish(p):
    P,obj=net.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+16)
    return P,obj


def symbolic(F):
    """Positive isolated-to-chain profile, checked at the midpoint and endpoints."""
    p=am.Program(9,False,1)
    t,u=(('A',1),0),(('A',7),3)
    g=alg.sub(alg.C2[5],alg.vec(Q(1,4)))
    left,=ab.marks(9,t,u,5,g)
    right,=ab.marks(9,u,t,5,alg.scale(g,4))
    E=rev.edge(left)
    assert rev.reverse(E)==rev.edge(right)
    side=defaultdict(lambda:[[],[],[]])
    angles=defaultdict(lambda:[[] for _ in range(8)])
    ledger=defaultdict(lambda:[[],[]])
    close=defaultdict(list)
    start=len(p.B)
    small_columns(p,0,E,(1,t,left),(2,u,right),close,angles,ledger,side)
    cost=F(HALF,HALF)
    n=0
    for x,y in [((cost-1)/2,(cost-1)/2),(F(0),cost),(cost,F(0))]:
        z=dict(finite_z_0=F(1),finite_x_0=x,finite_y_0=y)
        def read(q):
            return am.element_value(q,z,F)
        for row in p.B[start:]:
            assert read(row["entries"][0][0]).sign()>=0
            n+=1
        assert [read(summ(q)) for q in side[1,t]]==[F(1),x,y]
        assert [read(summ(q)) for q in side[2,u]]==[F(1),y,x]
        assert set(close)=={left}
        assert read(summ(close[left]))==1+x
        for item,m in ((t,x),(u,y)):
            l,u0,v,h,L,H,c,C=map(lambda r:read(summ(r)),angles[item])
            assert all((h-a).sign()>=0 for a in (l,u0,v))
            assert (H-L).sign()>=0 and (C-c).sign()>=0
            speed0=cost/(1+cost)
            assert (speed0*(1+m)-c).sign()>=0 and (C-speed0*(1+m)).sign()>=0
    return dict(analytic_points=3,finite_profile_rows=n)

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
    stats["balance"],(base,areas)=add(p,masses)
    stats["rectangles"]=measure_rectangles(Replay,F,d,areas)
    stats["section_measured"]=measure_speeds(Replay,p,F,d,base)
    stats["finite_symbolic"]=symbolic(F)
    stats.update(measured8=side.default_check(p,F,d,total))
    return stats
