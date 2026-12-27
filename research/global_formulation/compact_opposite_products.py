"""Joint pair products from the orthogonal remainder of two scaled opposites."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache

from .compact_distances import Model, Row, Z, O, root, data, correlations, inverse
from .compact_wall_transport import retain
from .compact_wall_flow import out, components

DESCRIPTION="research/global_formulation/compact_opposite_products.md"
ANCHORS=tuple(map(Q,(".5",".625",".75",".8",".84",".875",".90",".925",".95",".97",".98",".99")))
GRID=1<<22


def down(v):
    return out(v,False,GRID)


def up(v):
    return out(v,True,GRID)


@lru_cache(None)
def fixed(k,K,first,second):
    """Return outward constants for one rational contact enclosure."""
    assert 0<=k<=K<=1
    h=up(2/(1+1/root(1+K,True)))
    d0,d1=first[0],second[0]
    width=1-K*K
    rough=up(K*(1-k)/(1+K))
    coord=up(K/(1+K))
    if width==0 or not K:
        return rough,coord,()
    if max(d0,d1)*width>=4:
        return rough,coord,((Z,Z,Z),)
    gamma=down(root(min(d0,d1))*width/root(4-min(d0,d1)*width,True))
    alpha=K/width
    rows=[]
    for a in ANCHORS:
        if a*a<K:
            continue
        def admissible(b):
            return ((a+root(2,True)*(b-a))**3<=a and
                    2*gamma*root(1-b*b)>h*(b*b-k))
        if not admissible(a):
            continue
        low,high=0,4096
        while high>low+1:
            e=(high+low)//2
            if a+Q(e,4096)<1 and admissible(a+Q(e,4096)):
                low=e
            else:
                high=e
        if not low:
            continue
        b=a+Q(low,4096)
        assert a<b<1 and admissible(b)
        L=h*h*max((b*b-k)/(b-a),(1-k)/(1-a))**2/8
        rows.append((a,b,up(alpha*L)))
    return rough,coord,tuple(rows)


def remainders(i,j,B,sizes,weights,k,K):
    D0,D1=sizes[j][0]*(1-K*K),sizes[j][1]*(1-k*k)
    assert D1>=1 and D0>0
    u=B[i,j]
    d=root(sizes[j][1],True)
    residual=(up(1-max(O,D0))+Q(1,GRID))*u
    contact=(up(d)+Q(1,GRID))*u
    for l,(a,b) in sorted(weights[j].items()):
        if l==i:
            continue
        x,y=sizes[l]
        residual+=up(d*(1-k*k)*b*root(y,True))*B[i,l]
        contact-=down(a*root(x))*B[i,l]
    return residual,contact


def pair(p,tag,i,j,k,K,sizes,weights,B,C,m,tied,T,A):
    """The coordinate rows hold for every pair, including the unbounded dihedrals."""
    u,v=B[i,j],B[j,i]
    rough,coord,cuts=fixed(k,K,sizes[i],sizes[j])
    p.ge("common_plane_"+tag,C+rough*m)
    p.ge("common_contact_"+tag,C+coord*(u+v)/2)
    if not K or K==1:
        return []
    R,b=remainders(i,j,B,sizes,weights,k,K)
    S,c=remainders(j,i,B,sizes,weights,k,K)
    for h,y in enumerate((R,b,S,c)):
        if y:
            p.ge(f"common_sign_{tag}_{h}",y)
    for h,(a,_,price) in enumerate(cuts):
        count=C+coord*(R+S)+rough*tied
        squares=A[i]+A[j]-2*a*(T[i]+T[j])+2*a*a*m
        p.ge(f"common_variance_{tag}_{h}",count+price*squares)
    return cuts


def rowset(p,records):
    counts=defaultdict(Row)
    for frame in sorted(records):
        m=p.V["flow_"+frame.replace(":","_")+"_mass"]
        for label,_ in components(frame):
            counts[label]+=m
    nrows,axes,active=0,0,0
    for label,mass in sorted(counts.items()):
        r=int(label[1:])
        if r<2:
            continue
        d=(label[0],r)
        n=p.V["N_"+label]
        I=range(r)
        L,U=correlations(d)
        if label=="I2":
            # The rough estimates require no upper bound for the dual lengths.
            sizes=[(O,O)]*2
        else:
            P,H=inverse(d),inverse(d,True)
            sizes=[(P[i][i],H[i][i]) for i in I]
        weights=[{} for i in I]
        for i,edges in enumerate(data.graph(*d)):
            for j in edges:
                t=Q(1,2)
                weights[i][j]=(root(t),root(t,True)) if label[0]=="B" and max(i,j)==r-1 else (t,t)
        V=p.V
        T=[V[f"T_{label}_{i}"] for i in I]
        A=[V[f"time_product_{label}_{i}_{i}"] for i in I]
        B={(i,j):V[f"transverse_{label}_{i}_{j}"] for i in I for j in I if i!=j}
        for i,j in combinations(I,2):
            tag=f"{label}_{i}_{j}"
            C=V["normal_product_"+tag]
            tied=n-V["distinct_"+tag]+n-mass
            cuts=pair(p,tag,i,j,L[i][j],U[i][j],sizes,weights,B,C,n,tied,T,A)
            nrows+=len(cuts)
            axes+=1
            active+=bool(cuts)
    return dict(frames=len(records),pairs=axes,active=active,variance=nrows)


def build(parent,n,psd,records):
    p=retain(parent,n)
    stats=rowset(p,records)
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+1)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    assert P["variables"]==parent["variables"]
    return P,dict(**stats,new_rows=len(p.B)-len(parent["blocks"]))


def controls(fixture,conic,psd):
    """Exercise every pair at all 41 actual vertices. No farthest choice is needed."""
    field,_,dot0,walls,gram,vertices,rays,norms,actual=fixture.example()
    unit=1<<66
    def bounds(x,radical):
        if not x.sign():
            return Z,Z
        if x.sign()<0:
            l,h=bounds(-x,radical)
            return -h,-l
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
    records=[]
    I=range(8)
    for index,V in enumerate(vertices):
        G=[[gram[i][j]/2 for j in V] for i in V]
        C=fixture.inverse(G,field)
        sizes=[bounds(C[i][i],False) for i in I]
        weight=[{j:bounds(-G[i][j],False) for j in I if i!=j and G[i][j].sign()} for i in I]
        p=Model(8)
        point={}
        def put(k,val):
            point[k]=val
            return p.var(k)
        m=put("mass",O)
        opposite=[]
        R=[]
        T,A=[],[]
        B={}
        for i in I:
            j,=[j for j,v in enumerate(vertices) if j!=index and set(V)-{V[i]}<set(v)]
            w,=set(vertices[j])-set(V)
            opposite.append(w)
            beta=[-gram[v][w]/2 for v in V]
            v=[sum(x*y for x,y in zip(row,beta,strict=True)) for row in C]
            assert v[i].sign()>0
            t2=(sum(x*y for x,y in zip(v,beta,strict=True))-1)*C[i][i]/(v[i]*v[i])
            crossed=dot0(rays[index],rays[j])
            assert t2==1-norms[index]*norms[j]/(crossed*crossed)
            approx=bounds(t2,True)[0]
            T.append(put(f"t_{i}",approx))
            A.append(put(f"a_{i}",approx*approx))
            # Coordinates of R_i divided by d_i. All belong to the input field.
            r=[v[k]/v[i]-C[i][k]/C[i][i] for k in I]
            assert r[i]==0 and all(a.sign()>=0 for a in r)
            R.append(r)
            for k in I:
                if k==i:
                    continue
                assert sum(x*y for x,y in zip(G[k],r,strict=True))==beta[k]/v[i]
                measured=bounds(r[k]*r[k]*C[i][i]/C[k][k],True)
                B[i,k]=put(f"b_{i}_{k}",measured[0])
        shared=mutual=active=negative=0
        for i,j in combinations(I,2):
            K=bounds(C[i][j]*C[i][j]/(C[i][i]*C[j][j]),True)
            et=sum(R[i][u]*G[u][v]*R[j][v] for u in I for v in I)
            U=bounds(et*et*C[i][i]*C[j][j],True)
            # Round this signed product up to allow for the rational B and T inputs.
            s=(U[1] if et.sign()>0 else -U[0])+Q(1,1<<46)
            assert et==0 or abs(s)>0
            cross=put(f"cross_{i}_{j}",s)
            same=opposite[i]==opposite[j]
            shared+=same
            negative+=et.sign()<0
            mutual+=int(not same and gram[V[j]][opposite[i]].sign()<0 and gram[V[i]][opposite[j]].sign()<0)
            cuts=pair(p,f"q_{i}_{j}",i,j,*K,sizes,weight,B,cross,m,int(same)*m,T,A)
            active+=len(cuts)
        P=p.export(1)
        audit=conic.check_point(P,point)
        records.append(dict(vertex=index,pairs=28,shared=shared,mutual=mutual,negative=negative,
                            coupled=active,rows=len(P["blocks"]),candidate=audit["candidate_sha256"]))
    assert len(records)==41
    return records


def local_pair(conic):
    """Two A2 directions, both contacts simple and the cross product negative."""
    r,t=Q(7,25),Q(24,25)
    assert t*t+r*r==1
    ell2=4*r*r/3
    u=r/2
    product=-ell2/8
    half=Q(1,2)
    assert t*t-half-2*u-product>ell2 and 3/(4*r)-Q(1,4)>1
    p=Model(2)
    vals={}
    def var(key,value):
        vals[key]=value
        return p.var(key)
    m=var("mass",O)
    T=[var("t"+str(i),t) for i in range(2)]
    A=[var("square"+str(i),t*t) for i in range(2)]
    B={(i,1-i):var("b"+str(i),u) for i in range(2)}
    w=[{1-i:(half,half)} for i in range(2)]
    sizes=[(Q(4,3),Q(4,3))]*2
    tests=pair(p,"test",0,1,half,half,sizes,w,B,var("product",product),m,Row(),T,A)
    assert tests
    checked=conic.check_point(p.export(1),vals)
    return dict(candidate=checked["candidate_sha256"],coupled=len(tests),product=product,
                complete_chamber_asserted=False)
