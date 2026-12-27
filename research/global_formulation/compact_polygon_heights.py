"""Uniform polygon inequalities on the original projected energy and edge moments."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache

from . import conic
from .compact_distances import Model, Row, O, Z, root
from .compact_wall_transport import retain
from .compact_wall_flow import components, out
from .compact_edge_squares import square
from . import compact_edge_intervals as joint
from . import compact_contact_budget as cap

DESCRIPTION="research/global_formulation/compact_polygon_heights.md"
GRID=1<<26
CENTRES=tuple(Q(i,8) for i in (2,4,5,6,7,8))


def lo(a):
    return out(Q(a),False,GRID)


def hi(a):
    return out(Q(a),True,GRID)


def cosine(C,i,j):
    ll,hh=C[i][j]
    return (max(Z,lo(ll/root(C[i][i][1]*C[j][j][1],True))),
            min(O,hi(hh/root(C[i][i][0]*C[j][j][0]))))


def phase(slopes,z2):
    """Imaginary part divided by z for prod(1+i*z*slope)."""
    x,y=O,Z
    for g in slopes:
        x,y=x-z2*y*g,y+x*g
    return y


@lru_cache(None)
def weights(k,K):
    assert 0<=k<=K<=1 and k<1
    r=lo(root((1+k)/(1-k)))
    assert r>=1
    sigma=(1+r)/(1+3*r)
    alpha=lo(2-4*sigma)
    sigma_min=O/3
    if K<1:
        R=root((1+K)/(1-K),True)
        sigma_min=(1+R)/(1+3*R)
    beta=lo(sigma_min*sigma_min)
    b0=(2*r+1+1/r)/(r*r+r+2)
    slopes=[r,r,1/r,O]
    assert phase(slopes,b0)==0 and 0<b0<=1
    a=lo(1/(2*(1+K)))
    slopes.append(a)
    assert phase(slopes,b0)<0
    l,h=Z,b0
    for _ in range(30):
        m=(l+h)/2
        if phase(slopes,m)>0:
            l=m
        else:
            h=m
    assert phase(slopes,h)<=0
    p0=lo(1-b0)
    p1=lo(1-h)
    assert beta>0 and 0<=p0<=p1
    return alpha,beta,p0,p1-p0


def projection(C,A,i,j,m):
    """Upper enclosure of the integral of the squared projected centre."""
    u,v=C[i][i],C[j][j]
    k=C[i][j]
    det=u[0]*v[0]-k[1]*k[1]
    if det<=0:
        return m
    use=[h for h in range(len(C)) if C[i][h][1] or C[j][h][1]]
    P=Row()
    for a in use:
        for b in use:
            if b>a:
                continue
            num=v[1]*C[i][a][1]*C[i][b][1]+u[1]*C[j][a][1]*C[j][b][1]
            num-=k[0]*(C[i][a][0]*C[j][b][0]+C[j][a][0]*C[i][b][0])
            assert num>=0
            P+=hi(num/det)*(1 if a==b else 2)*A[a][b]
    return P


def pair(p,label,k,K,P,m,tie,s):
    """No new coordinates. All averages refer to the very same pair."""
    alpha,beta,base,rise=weights(k,K)
    d=m-tie
    q=(s-K*d-tie)*(1/(1-K)) if K<1 else Row()
    p.ge(label+"_corners",P-alpha*d-beta*q)
    p.ge(label+"_sides",P-base*d-rise*q)
    return alpha,beta


def diameter(p,tag,K,P,m,s,psd):
    # (P+c) (2-(1+K)*s) >= 2*c for unit mass, c=(1-K)/(1+K).
    if K>=1:
        return
    c=(1-K)/(1+K)
    a=P+c*m
    b=2*c*(2*m-(1+K)*s)
    if psd:
        p.psd(tag+"_diameter",[[a,2*c*m],[2*c*m,b]])
    # Evaluate the Schur complement on the two rational slopes.
    for j,x in enumerate((Q(3,4),Q(9,10),Q(19,20))):
        u=lo(1/(2-(1+K)*x))
        p.ge(tag+f"_diameter_{j}",a-4*c*u*m+u*u*b)


def endpoints(p,tag,m,tie,N,P,alpha,beta,data,psd):
    # D_e >= x^2-(1-h)+2q(t-w)-q^2 h.
    body=P-alpha*(m-tie)+2*beta*tie
    reverse=[]
    for S,T,W,Y in data:
        body-=beta*(S-2*Y)
        reverse.append((T-W,N-2*Y))
    if psd:
        (x,X),(y,Y)=reverse
        p.psd(tag+"_vertices",[[body,beta*x,beta*y],
              [beta*x,beta*X,Row()],[beta*y,Row(),beta*Y]])
    for i,q in enumerate(CENTRES):
        p.ge(tag+f"_endpoints_{i}",body+beta*sum((q*q*r-2*q*u for u,r in reverse),Row()))



# Keep increasing angular thresholds. No distinctness or integrality
# relaxation is needed in the source inequality.
LEVELS=(Q(1,4),Q(1,2),Q(2,3),Q(3,4),Q(7,8),Q(15,16),Q(63,64),O)


@lru_cache(None)
def pressure(k):
    r=lo(root((1+k)/(1-k)))
    rt=1/r
    sl=[r,r,rt,O,O]
    # First zero of the angle budget for a pentagon. The sum at
    # z=1 is between pi and 2*pi, as checked by the exact sign.
    assert phase(sl,O)<0
    l,h=Z,O
    for _ in range(30):
        t=(l+h)/2
        if phase(sl,t)>0:
            l=t
        else:
            h=t
    assert phase(sl,h)<=0
    initial=lo(k/(1+root(1-k*k,True)))
    current=initial
    steps=[]
    for g in LEVELS:
        u=h
        if g<1:
            w=lo(root((1+g)/(1-g)))
            cost=(2*r+rt+w)/(r+(r*r+2)*w)
            assert phase([r,r,rt,w],cost)==0
            u=max(h,cost)
        price=lo(1-u)
        if price>current:
            steps.append((g,price-current))
            current=price
    return initial,steps


def contact(p,tag,k,K,m,tie,N,P,s,B,C,T,V2,seed):
    """Angular cost of staying over a contact threshold. V=(t_i+t_j)/2."""
    base,steps=pressure(k)
    row=P-base*(m-tie)
    p.ge(tag+"_separated",row)
    if conic.value(m,seed)<=0:
        return 0
    def val(r):
        return conic.value(r,seed)
    z=val(T)/val(m)
    options=[]
    # Coefficients are suggestions only. Each proposed inequality
    # holds on the entire length range and on all omitted labels.
    for rate in (Q(1,128),Q(1,64),Q(1,32),Q(1,16),Q(1,8),Q(1,4),Q(1,2)):
        for u in sorted({lo(z),lo((1-rate)*z)}):
            gap=(V2-2*u*T+u*u*N)*(1/rate)
            options.append((u*u/(1-rate),gap))
    count=0
    for g,rise in steps:
        h=(K+g)/(1+g)
        scale=(1+g/(2*(1+k)))/(1+g)
        bounds=[(h,s-h*m-scale*B)]
        if g<=Q(1,2):
            bounds.append((K,s-K*m-B-C))
        best=Z
        active=Row()
        for cost,signal in bounds:
            for peak,square in options:
                if peak<=cost:
                    continue
                test=(signal-square)*(1/(peak-cost))
                if val(test)>best:
                    active,best=test,val(test)
        if best>0:
            row-=rise*active
            count+=1
    if count:
        p.ge(tag+"_thresholds",row)
    return count

def add(p,records,psd,seed):
    n=p.n
    I=range(n)
    sums=defaultdict(Row)
    twice=defaultdict(Row)
    bounds={}
    total=0
    selected=0
    frames={}
    for name,rec in sorted(records.items()):
        tag="flow_"+name.replace(":","_")+"_"
        _,C,table,_,_,_=joint.cached(p,rec,n)
        A=[[p.V[tag+f"square_{min(i,j)}_{max(i,j)}"] for j in I] for i in I]
        m=p.V[tag+"mass"]
        T=[p.V[tag+f"time_{j}"] for j in I]
        slots={i:(label,j) for label,order in components(name) for i,j in order}
        assert set(slots)==set(I)
        for i in I:
            kind,ii=slots[i]
            twice[kind,ii]+=square(C,A,i,False)
        frames[name]=0
        for i,j in combinations(I,2):
            k,K=cosine(C,i,j)
            P=projection(C,A,i,j,m)
            mask=(1<<i)|(1<<j)
            tie=sum((p.V[tag+f"wall_{g}_{d}_mass"] for g,d in table if g&mask==mask),Row())
            code=f"polygon_{tag}{i}_{j}"
            pair(p,code,k,K,P,m,tie,T[i]+T[j]-m)
            total+=1
            frames[name]+=1
            d,a=slots[i]
            e,b=slots[j]
            if d!=e:
                continue
            h=(d,min(a,b),max(a,b))
            sums[h,"energy"]+=P
            sums[h,"tie"]+=tie
            sums[h,"mass"]+=m
            l,u=bounds.get(h,(O,Z))
            bounds[h]=min(k,l),max(K,u)
    for h,(k,K) in sorted(bounds.items()):
        d,i,j=h
        N=p.V["N_"+d]
        P=sums[h,"energy"]
        tie=sums[h,"tie"]
        m=sums[h,"mass"]
        s=p.V[f"time_product_{d}_{i}_{j}"]-N+m
        code=f"polygon_total_{d}_{i}_{j}"
        alpha,beta=pair(p,code,k,K,P,m,tie,s)
        diameter(p,code,K,P,m,s,psd)
        B=p.V[f"transverse_{d}_{i}_{j}"]+p.V[f"transverse_{d}_{j}_{i}"]
        C0=p.V[f"normal_product_{d}_{i}_{j}"]
        mean=(p.V[f"T_{d}_{i}"]+p.V[f"T_{d}_{j}"])*Q(1,2)
        V2=(p.V[f"time_product_{d}_{i}_{i}"]+p.V[f"time_product_{d}_{j}_{j}"]
              +2*p.V[f"time_product_{d}_{i}_{j}"])*Q(1,4)
        selected+=contact(p,code,k,K,m,tie,N,P,s,B,C0,mean,V2,seed)
        ends=[]
        for a in (i,j):
            T,W,Y=[p.V[f"{c}_{d}_{a}"] for c in ("T","W","Y")]
            ends.append((twice[d,a],T,W,Y))
        endpoints(p,code,m,tie,N,P,alpha,beta,ends,psd)
    return dict(frames=frames,all_pairs=total,selected=selected,common_component_pairs=len(bounds))


def build(parent,n,psd,records,seed):
    p=retain(parent,n)
    stats=add(p,records,psd,seed)
    stats['mixed']=joint.add(p,records,psd,seed)
    stats['budget']=cap.add(p,records,seed)
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+1)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    assert P["variables"]==parent["variables"]
    return P,dict(**stats,new_rows=len(p.B)-len(parent["blocks"]))

def controls(fixture,conic,psd):
    """All angular budgets and rows at both measured maxima in compact H8."""
    from collections import Counter
    F,_,dot,walls,gram,vertices,rays,norms,actual=fixture.radius(fixture.example())
    unit=1<<60
    def bounds(x,radical=False):
        assert x.sign()>=0
        if not x.sign():
            return Z,Z
        if radical:
            x=x*(unit**2)
            def trial(t):
                return (x-t*t).sign()
        else:
            x=x*unit
            def trial(t):
                return (x-t).sign()
        l,h=0,unit
        while trial(h)>0:
            h*=2
        while h>l+1:
            mid=(h+l)//2
            if trial(mid)>=0:
                l=mid
            else:
                h=mid
        if trial(h)==0:
            l=h
        return Q(l,unit),Q(h,unit)

    def old(V):
        return fixture.inverse([[gram[i][j]/2 for j in V] for i in V],F)

    # Group the corners by the six incident walls of the two-face.
    shape=defaultdict(list)
    inverses=[]
    locations={}
    tstep={}
    rbeta={}
    opposite={}
    I=range(8)
    for j,V in enumerate(vertices):
        C=old(V)
        inverses.append(C)
        for i in I:
            k,=[k for k,v in enumerate(vertices) if k!=j and set(V)-{V[i]}<set(v)]
            opposite[j,i]=k
            end,=set(vertices[k])-set(V)
            alpha=[-gram[v][end]/2 for v in V]
            w=[sum(s*t for s,t in zip(row,alpha,strict=True)) for row in C]
            assert w[i].sign()>0
            rbeta[j,i]=[w[h]/w[i]-C[i][h]/C[i][i] for h in I]
            mix=dot(rays[j],rays[k])
            tstep[j,i]=bounds(1-norms[j]*norms[k]/(mix*mix),True)[0]
        for a,b in combinations(I,2):
            S=tuple(sorted(set(V)-{V[a],V[b]}))
            k,K=bounds(C[a][b]*C[a][b]/(C[a][a]*C[b][b]),True)
            assert 0<=k<=K<1
            shape[S].append((j,root((1+K)/(1-K),True)))
            locations[S,j]=a,b,k,K,C[a][b]*C[a][b]/(C[a][a]*C[b][b])
    assert len(shape)==316
    # Test the indicator inequalities before the angular price is applied.
    # They need no farthest assumption. Use the actual fourth cosine,
    # or the value one for the disjoint alternative.
    active=total=0
    for S,corners in shape.items():
        for j,_ in corners:
            V=vertices[j]
            i,k,h,H,_=locations[S,j]
            C=inverses[j]
            v,w=rbeta[j,i],rbeta[j,k]
            assert v[k].sign()>=0 and w[i].sign()>=0
            L=bounds(v[k]*v[k]*C[i][i]/C[k][k],True)[1]
            R=bounds(w[i]*w[i]*C[k][k]/C[i][i],True)[1]
            dots=sum((v[a]*w[b]*gram[V[a]][V[b]]/2 for a in I for b in I if v[a].sign() and w[b].sign()),F(0))
            aux=bounds(dots*dots*C[i][i]*C[k][k],True)
            cross=aux[1] if dots.sign()>0 else -aux[0]
            gamma2=F(int(len(corners)>4))
            if len(corners)==4:
                fourth,=[l for l,_ in corners if l not in (j,opposite[j,i],opposite[j,k])]
                gamma2=locations[S,fourth][-1]
            s=tstep[j,i]*tstep[j,k]
            for g in LEVELS:
                present=int(len(corners)>3 and (gamma2-g*g).sign()>=0)
                a=(H+g)/(1+g)
                b=(1+g/(2*(1+h)))/(1+g)
                assert s-a-b*(L+R)<=present*(s-a)
                if 2*g<=1:
                    assert s-H-L-R-cross<=present*(s-H)
                active+=present
                total+=1
    assert active>0 and total==1148*len(LEVELS)
    retained={S:old(S) for S in shape}
    count=Counter(map(len,shape.values()))

    def h2(y,z,alpha):
        return dot(z,y)*dot(z,y)*alpha
    def radial(S,f,alpha,delta):
        B=retained[S]
        return delta+sum(B[a][b]*f[i]*f[j] for a,i in enumerate(S)
                         for b,j in enumerate(S))*alpha/2

    audits=[]
    for idx,(_,z,E,weight) in actual.items():
        V=vertices[idx]
        alpha=norms[idx]/(weight*weight)
        H=[h2(y,z,alpha)/norms[k] for k,y in enumerate(rays)]
        assert H[idx]==1 and all((h-1).sign()<=0 for h in H)
        f=[-dot(z,w) for w in walls]
        Z2={S:radial(S,f,alpha,1-E) for S in shape}
        checks=0
        margin=O
        heights=[bounds(h,True)[0] for h in H]
        for S,corners in shape.items():
            assert all((H[j]-Z2[S]).sign()>=0 for j,r in corners)
            # Equal slopes satisfy the angle budget. Keep at most five
            # vertices, and exercise two different powers of the height.
            chosen=corners[:5]
            u={3:Q(2),4:O,5:Q(3,4)}[len(chosen)]
            assert phase([u]*len(chosen),O)<=0
            _,s=bounds(Z2[S],True)
            for power in (1,2):
                rhs=sum((u*heights[j]/r)**power for j,r in chosen)
                residual=rhs/len(chosen)-s**power
                assert residual>0,(S,idx,power,residual)
                margin=min(margin,residual)
                checks+=1

        p=Model(8)
        pt={}
        def put(key,value):
            pt[key]=value
            return p.var(key)
        m=put("mass",O)
        B=inverses[idx]
        C=[[bounds(t) for t in row] for row in B]
        A=[[put(f"moment_{i}_{j}",bounds(alpha*f[V[i]]*f[V[j]]/2)[1]) for j in I] for i in I]
        T=[]
        W=[]
        Y=[]
        S0=[]
        neighbours=[]
        samples=[]
        for i in I:
            j,=[j for j,v in enumerate(vertices) if j!=idx and set(V)-{V[i]}<set(v)]
            neighbours.append(j)
            crossed=dot(rays[idx],rays[j])
            r2=norms[idx]*norms[j]/(crossed*crossed)
            w=bounds(1-r2,True)[0]/(1+bounds(r2,True)[0])
            t=2*w/(1+w*w)
            y=sum(B[i][k]*f[V[k]] for k in I)
            S0.append(put(f"X2_{i}",bounds(alpha*y*y/(2*B[i][i]))[0]))
            raw=bounds(alpha*y*y/(2*B[i][i]),True)[0]
            x=max(w,min(raw,t))
            assert abs(x-raw)<Q(1,1<<47)
            samples.append((x,t,w))
            T.append(put(f"t_{i}",t))
            W.append(put(f"w_{i}",w))
            Y.append(put(f"y_{i}",t*w/2))
        sizes=Counter()
        for i,j in combinations(I,2):
            S=tuple(sorted(set(V)-{V[i],V[j]}))
            size=len(shape[S])
            sizes[size]+=1
            same=bool((set(vertices[neighbours[i]])-set(V))&(set(vertices[neighbours[j]])-set(V)))
            assert same==(size==3)
            tie=int(same)*m
            k,K=cosine(C,i,j)
            P=projection(C,A,i,j,m)
            pmax=conic.value(P,pt)
            assert (pmax+Z2[S]-1).sign()>=0 and (pmax+Z2[S]-1-Q(1,1<<20)).sign()<0
            s=put(f"prod_{i}_{j}",pt[f"t_{i}"]*pt[f"t_{j}"])
            tag=f"pair_{i}_{j}"
            a,b=pair(p,tag,k,K,P,m,tie,s)
            pair(p,tag+"_first",k,K,P,m,tie,T[i]+T[j]-m)
            diameter(p,tag,K,P,m,s,psd)
            ends=[(S0[x],T[x],W[x],Y[x]) for x in (i,j)]
            endpoints(p,tag,m,tie,m,P,a,b,ends,psd)
        mixed=joint.controls(p,pt,"interval",samples,psd)
        P0=p.export(1)
        rec=conic.check_point(P0,pt)
        audits.append(dict(vertex=idx,polygons=dict(sorted(count.items())),angle_tests=checks,
                    positive_gap=lo(margin),marked_pairs=dict(sorted(sizes.items())),
                    indicator_checks=total,positive_indicators=active,mixed=mixed,rows=len(P0["blocks"]),candidate=rec["candidate_sha256"]))
    return audits
