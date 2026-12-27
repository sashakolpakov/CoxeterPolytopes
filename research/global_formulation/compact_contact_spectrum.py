"""Translate forbidden joint length intervals into linear constraints on common moments."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from collections import defaultdict
from .compact_distances import Row,Model,data,inverse,O,Z,root
from .compact_wall_transport import retain
from .compact_wall_flow import components,out
from .compact_label_moments import endpoints

DESCRIPTION="research/global_formulation/compact_contact_spectrum.md"
UNIT=1<<44
WIDTHS=tuple(Q(1,1<<j) for j in (6,8,10,12,14,16))


def floor(a):
    return out(Q(a),False,UNIT)


def ceil(a):
    return out(Q(a),True,UNIT)


class Band:
    """An outward interval. The values used in the rows are rational endpoints."""
    __slots__=("l","h")
    def __init__(self,x,y=None):
        self.l=floor(x)
        self.h=ceil(x if y is None else y)
        assert self.l<=self.h

    def __add__(self,u):
        u=band(u)
        return Band(self.l+u.l,self.h+u.h)
    __radd__=__add__

    def __neg__(self):
        return Band(-self.h,-self.l)

    def __sub__(self,u):
        return self+(-u)

    def __rsub__(self,u):
        return u+(-self)

    def __mul__(self,u):
        u=band(u)
        if self.l>=0 and u.l>=0:
            return Band(self.l*u.l,self.h*u.h)
        a=[x*y for x in (self.l,self.h) for y in (u.l,u.h)]
        return Band(min(a),max(a))
    __rmul__=__mul__

    def __truediv__(self,u):
        u=band(u)
        assert u.l>0
        return self*Band(1/u.h,1/u.l)

    def __rtruediv__(self,u):
        return band(u)/self

    def sqrt(self):
        assert self.l>=0
        return Band(root(self.l),root(self.h,True))


def band(x):
    return x if isinstance(x,Band) else Band(x)


def time(x):
    return 2*x/(1+x*x)


def reverse(x):
    return (1-x*x)/(1+x*x)


def gauss(m,T,W,Y):
    """Suggest roots from the first four half-angle moments. No rank assumption."""
    a,b,c,d=m-Y,T/2,Y,W-T/2
    den=a*c-b*b
    if not den>0:
        return ()
    s=(a*d-b*c)/den
    p=(b*d-c*c)/den
    if not s*s>4*p:
        return ()
    gap=root(s*s-4*p)
    u,v=floor((s-gap)/2),floor((s+gap)/2)
    if 0<=u<v<=1 and (u+v)**2>(1-u*v)**2:
        return u,v
    return ()


def penalty(m,T,W,Y,A,u,v,delta):
    """Pointwise nonnegative. At least one outside |w-v| < delta."""
    assert 0<=u<v<=1 and delta>0
    s,p=u+v,u*v
    assert s*s>(1-p)**2
    a=2*(1-p)*s/(s*s-(1-p)**2)
    base=[p*p,-2*p*s,s*s+2*p,-2*s,O]
    coeff=[x+a*y for x,y in zip(base+[Z],[Z]+base,strict=True)]
    assert coeff[3]==coeff[1]+coeff[5] and a>=0
    # Odd coefficients cancel the unobserved third weighted moment.
    c0,c1,c2,_,c4,c5=coeff
    poly=c0*(m-Y-A/4)+c1*T/2+c2*A/4+c4*(Y-A/4)+c5*(W-T/2)
    b=time(v)
    return 2*(A-2*b*T+b*b*m+16*poly/(delta*delta))/(b-time(u))**2


@lru_cache(None)
def scope(D):
    kind,n=D
    assert kind in "ABDE"
    I=range(n)
    L,H=inverse(D),inverse(D,True)
    C=[[Band(L[i][j],H[i][j]) for j in I] for i in I]
    d=[C[i][i].sqrt() for i in I]
    G=data.graph(*D)
    weights=[{k:Band(Q(1,2)).sqrt() if kind=="B" and max(i,k)==n-1 else Band(Q(1,2))
              for k in sorted(G[i])} for i in I]
    ratios={}
    cost={}
    for i in I:
        for j in I:
            if i==j:
                continue
            a=C[i][j]/C[i][i]
            ratios[i,j]=a
            x=C[j][j]-C[i][j]*a
            cost[i,j]=Band(max(O,x.l),max(O,x.h))
    return C,d,weights,ratios,cost


@lru_cache(None)
def spectrum():
    return [endpoints(k,5) for k in range(1,17)]+[(endpoints(17,5)[0],None)]


def label(x,shared=False):
    return any((hi is None or x.l<=hi) and x.h>=lo for lo,hi in spectrum()[0 if shared else 1:])


@lru_cache(None)
def options(D,i,w,delta):
    """All pure and single simple contacts possible on the closed interval."""
    C,d,_,ratios,cost=scope(D)
    l,h=max(0,w-delta),min(1,w+delta)
    assert h<1
    t=Band(time(l),time(h))
    r=Band(reverse(h),reverse(l))
    outlist=[]
    if label(1/(r*d[i])):
        outlist.append((-1,r))
    for j in range(D[1]):
        if j==i or cost[i,j].l>=4:
            continue
        if cost[i,j].h>=4:
            # A possible vanishing denominator is never used to exclude a case.
            outlist.append((j,None))
            continue
        length=r/(1-cost[i,j]/2/2).sqrt()
        if label(1/(length*d[i])-ratios[i,j]/2):
            outlist.append((j,length))
    return t,r.l,outlist


@lru_cache(None)
def basis(D,i,a,k,b):
    """Inner products of U_i and H_ia with U_k and H_kb."""
    C,d,_,ratios,cost=scope(D)
    K=C[i][k]/(d[i]*d[k])
    x=(C[a][k]-ratios[i,a]*C[i][k])/d[k] if a!=-1 else Band(0)
    y=(C[i][b]-ratios[k,b]*C[i][k])/d[i] if b!=-1 else Band(0)
    w=Band(0)
    if a!=-1 and b!=-1:
        q,u=ratios[i,a],ratios[k,b]
        w=C[a][b]-q*C[i][b]-u*C[a][k]+q*u*C[i][k]
    return K,x,y,w


def possible(D,i,k,t,s,a,e,b,f):
    if e is None or f is None:
        return True
    K,x,y,w=basis(D,i,a,k,b)
    angle=(t*s-K-x*e/2-y*f/2-w*e*f/4)/(e*f)
    return label(angle,True)


def choices(D,i,k,u,v,delta):
    ta,ra,a=options(D,i,u,delta)
    tb,rb,b=options(D,k,v,delta)
    hits=[(j,l) for j,e in a for l,f in b if possible(D,i,k,ta,tb,j,e,l,f)]
    return hits,ra,rb


def cover(hits,left,right):
    """A finite cover of all the surviving simple pairs, verified by substitution."""
    take=set()
    for j,l in hits:
        if (0,j) in take or (1,l) in take:
            continue
        if j==l==-1:
            return None
        take.add((0,j) if l==-1 or j!=-1 and left[j]<=right[l] else (1,l))
    assert all((0,j) in take or (1,l) in take for j,l in hits)
    assert not any(j<0 for k,j in take)
    return sorted(take)

def contact_terms(D,i,r,B,length):
    """Residual paid whenever there are two contacts, a heavy bond or a foreign contact."""
    _,d,G,_,cost=scope(D)
    extra=length-r
    upper={}
    lower={}
    for j in range(D[1]):
        if i==j:
            continue
        lo=d[j].l*B[j]
        hi=d[j].h*B[j]
        for k,b in G[j].items():
            if k!=i:
                lo-=(d[k]*b).h*B[k]
                hi-=(d[k]*b).l*B[k]
        lower[j]=lo
        upper[j]=hi
        v=cost[i,j]
        if v.l<4:
            extra-=floor(2-root(4-v.l,True))*lo
    return extra,upper,lower


def marginals(p,D):
    _,r=D
    key=D[0]+str(r)
    m=p.V["N_"+key]
    rows={}
    for i in range(r):
        label=f"{key}_{i}"
        def get(s):
            return p.V[s+"_"+label]
        T,Y,W=[get(s) for s in ("T","Y","W")]
        A=p.V[f"time_product_{label}_{i}"]
        scale=get("wall_scale")
        B={j:p.V[f"transverse_{label}_{j}"] for j in range(r) if j!=i}
        ex,hi,lo=contact_terms(D,i,m-2*Y,B,scale)
        rows[i]=((m,T,W,Y,A),ex,hi,lo)
    return rows


def pair_cost(D,i,k,first,second,anchors,delta,prices,known):
    (a,u),(b,v)=anchors
    if max(u,v)+delta>=1:
        return None
    hits,r,s=choices(D,i,k,u,v,delta)
    picked=cover(hits,*prices)
    if picked is None:
        return None
    total=penalty(*first[0],a,u,delta)+penalty(*second[0],b,v,delta)-known
    total+=64*(first[1]/r+second[1]/s)
    for h,j in picked:
        total+=2*(first[2][j]/r if not h else second[2][j]/s)
    return total,dict(anchors=anchors,width=delta,surviving=len(hits),payment=picked)


def add(p,records,seed,verbose=False):
    from . import conic
    occ=defaultdict(Row)
    for name in sorted(records):
        for k,_ in components(name):
            occ[k]+=p.V["flow_"+name.replace(":","_")+"_mass"]
    stats={}
    for name,mass in sorted(occ.items()):
        D=(name[0],int(name[1:]))
        if D[0] not in "ABDE" or D[1]<=1:
            continue
        local=marginals(p,D)
        stats[name]=dict(axes=len(local),fits={},pairs={},examined=0)
        fitted={}
        values={}
        for i,(terms,exception,hi,lo) in local.items():
            p.ge(f"contact_budget_{name}_{i}",exception)
            for j,u in lo.items():
                if scope(D)[4][i,j].l>=4:
                    p.ge(f"contact_omitted_{name}_{i}_{j}",-u)
            m,T,W,Y,A=[conic.value(a,seed) for a in terms]
            if m<=0:
                continue
            fit=gauss(m,T,W,Y)
            if not fit:
                continue
            fitted[i]=fit
            values[i]={j:conic.value(u,seed) for j,u in hi.items()}
            stats[name]["fits"][str(i)]=dict(anchors=fit,
                    exception=conic.value(exception,seed),T=T,proposed=time(fit[1]))
        for i,k in combinations(fitted,2):
            best=None
            for width in WIDTHS:
                stats[name]["examined"]+=1
                test=pair_cost(D,i,k,local[i],local[k],(fitted[i],fitted[k]),width,
                               (values[i],values[k]),mass)
                if test is None:
                    continue
                row,meta=test
                x=conic.value(row,seed)
                if best is None or x<best[0]:
                    best=x,row,meta
                if x<0:
                    break
            if best is None:
                continue
            x,row,meta=best
            if verbose:
                print(name,i,k,"charge",len(meta["payment"]),"joint",meta["surviving"],
                      "width",str(meta["width"]),"value",round(float(x),8),flush=True)
            if x>=0:
                continue
            tag=f"contact_intervals_{name}_{i}_{k}"
            p.ge(tag,row)
            stats[name]["pairs"][tag]=dict(**meta,evaluation=x)
    return dict(frames=len(records),components=stats,axes=sum(t["axes"] for t in stats.values()),
           negative=sum(len(t["pairs"]) for t in stats.values()))


def build(parent,n,psd,records,seed):
    p=retain(parent,n)
    stats=add(p,records,seed)
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+1)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    assert P["variables"]==parent["variables"]
    return P,dict(**stats,new_rows=len(p.B)-len(parent["blocks"]))

def controls(fixture,conic,psd):
    """Evaluate the rows on the two measured E8 links, including shared exits."""
    F,_,dot,walls,gram,vertices,rays,norms,actual=fixture.radius(fixture.example())
    scale=1<<64
    def approx(x):
        assert x.sign()>=0
        a,b=0,scale
        while (x*scale**2-b*b).sign()>0:
            b*=2
        while b>a+1:
            t=(a+b)//2
            if (x*scale**2-t*t).sign()>=0:
                a=t
            else:
                b=t
        return Q(a,scale)

    results=[]
    D="E",8
    C=inverse(D)
    G=data.graph(*D)
    I=range(8)
    assert sorted(actual)==[32,33]
    for idx in actual:
        order=[2,3,4,5,6,1,0,7] if idx==32 else [4,3,2,1,0,5,6,7]
        V=[vertices[idx][j] for j in order]
        assert all(gram[V[i]][V[j]]==(2 if i==j else -int(j in G[i])) for i in I for j in I)
        p=Model(8)
        v={}
        def put(key,value):
            v[key]=value
            return p.var(key)
        mass=put("N_E8",O)
        W=[]
        active=[]
        for i in I:
            other,=[h for h,Z0 in enumerate(vertices) if h!=idx and set(V)-{V[i]}<set(Z0)]
            c,=set(vertices[other])-set(V)
            a=dot(rays[idx],rays[other])
            r2=norms[idx]*norms[other]/(a*a)
            w=approx(1-r2)/(1+approx(r2))
            W.append(w)
            beta=[-gram[j][c]/2 for j in V]
            vector=[sum(x*y for x,y in zip(row,beta,strict=True)) for row in C]
            assert vector[i].sign()>0
            ell=approx(F(C[i][i])/(vector[i]*vector[i]))
            for t,x in zip(("T","W","Y","wall_scale"),(time(w),w,w*time(w)/2,ell+Q(1,1<<38)),strict=True):
                put(f"{t}_E8_{i}",x)
            put(f"time_product_E8_{i}_{i}",time(w)**2)
            contacts=[j for j in I if i!=j and beta[j].sign()]
            mode=-1 if not contacts else contacts[0] if len(contacts)==1 and beta[contacts[0]]==Q(1,2) else None
            active.append(mode)
            for j in I:
                if i==j:
                    continue
                rho=vector[j]/vector[i]-C[i][j]/C[i][i]
                assert rho.sign()>=0
                put(f"transverse_E8_{i}_{j}",approx(rho*rho*C[i][i]/C[j][j]))
        rows=marginals(p,D)
        delta=Q(1,1<<22)
        tests=0
        fine=0
        for i in I:
            _,ex,hi,lo=rows[i]
            p.ge(f"control_budget_{i}",ex)
            for j in hi:
                if scope(D)[4][i,j].l>=4:
                    # The actual corresponding contact vanishes identically.
                    assert conic.value(lo[j],v)<=Q(1,1<<48)
            w=W[i]
            assert delta<w<1-delta
            _,r,support=options(D,i,w,delta)
            if active[i] is None:
                p.ge(f"expensive_{i}",64*ex-r*mass)
            else:
                assert active[i] in {j for j,_ in support}
                if active[i]>=0:
                    p.ge(f"simple_{i}",2*hi[active[i]]-r*mass)
            for a,b in ((Q(1,3),Q(2,3)),(Q(3,5),Q(7,8))):
                value=conic.value(penalty(*rows[i][0],a,b,delta),v)
                x=(a+b)**2-(1-a*b)**2
                lam=2*(1-a*b)*(a+b)/x
                q=(1+lam*w)*(w-a)**2*(w-b)**2/(1+w*w)**2
                assert value==2*((time(w)-time(b))**2+16*q/(delta*delta))/(time(a)-time(b))**2
                assert value>=int(abs(w-b)>=delta)
                fine+=1
        for i,k in combinations(I,2):
            a,b=W[i],W[k]
            hits,_,_=choices(D,i,k,a,b,delta)
            if active[i] is not None and active[k] is not None:
                assert (active[i],active[k]) in hits
            anchors=((a/2,a),(b/2,b))
            if any((x+y)**2<=(1-x*y)**2 for x,y in anchors):
                continue
            prices=tuple({j:O for j in I} for _ in range(2))
            record=pair_cost(D,i,k,rows[i],rows[k],anchors,delta,prices,mass)
            if record is not None:
                p.ge(f"pair_{i}_{k}",record[0])
                tests+=1
        P=p.export(1)
        checked=conic.check_point(P,v)
        results.append(dict(vertex=idx,comparisons=28,polynomial_checks=fine,
                    charged=tests,terms=len(P["blocks"]),point=checked["candidate_sha256"]))
    return results
