"""Test product-weighted maxima from shared projected edge data.

The quantities checked here are scalar Cauchy lower bounds.
No chamber or vertex forest is selected by the calculation.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import isqrt
from . import compact_angular_shared as sh,compact_angular_affine as ab
from . import compact_angular_common as cm,compact_angular_strips as strip
from . import compact_angular_images as im,compact_angular_directions as dr
from . import compact_angular_extension as ex,compact_angular_dual as cert
from . import compact_angular_completion as comp,compact_angular_matching as mat
from . import compact_angular_model as am,compact_endpoint_reach as core
from .compact_distances import O,Z,HALF,root

DESCRIPTION="research/global_formulation/compact_angular_maximum.md"
SCALE=10**6
LEVELS=(0,1,-1,2,-2,4,-4,8,-8,16,-16)
DEN=32


@lru_cache(None)
def diag(t):
    T,i=t
    # The potential uses the determinant at label five on the entire pool.
    if T==am.BIG:
        return tuple(O/(1-core.weight(5,high)**2) for high in (False,True))
    return tuple(W[i][i] for W in cert.Cpair(T))


@lru_cache(120000)
def ratio(t,u,level):
    """Upper bound for the old weight divided by the new one."""
    if not level or t==u:
        return O
    if level<0:
        t,u=u,t
    x=diag(u)[1]/diag(t)[0]
    j=abs(level)
    while j<DEN:
        x=root(x,True)
        j*=2
    assert j==DEN
    return x


@lru_cache(200000)
def lower(w,q):
    """Given cosh^2 L >= w and H'/H <= q, bound X/H and X/(H tanh L)."""
    assert w>=1 and q>0
    if q==w==1:
        return 0,SCALE//2
    if q*q>=w:
        return 0,0
    c=root(w)
    if w*q*q<=1:
        x=root(1-q*q)
    else:
        x=max(Z,(c-q)/root(w-1,True))
    if q<=1:
        r=c/(c+1)
    else:
        r=max(Z,(w-q*root(w,True))/(w-1))
    assert 0<=x<1 and 0<=r<=1
    return int(SCALE*x),int(SCALE*r)


def singles(n):
    """The least square for each pair of rooted components, preserving every partner."""
    result=defaultdict(dict)
    def add(t,u,w):
        assert w>=1
        if u not in result[t] or w<result[t][u]:
            result[t][u]=w
    for k,r,A,B,stats in ab.graphs(n):
        for t,entries in A.items():
            for u,(w,h,_,_) in entries.items():
                add(t,u,w)
                add(u,t,w)
    for k,points in mat.indices(n).items():
        a,K=k
        if a==1 and K[0][1]==0:
            assert k==mat.reverse(k)
            for t in points:
                for u in points:
                    w=strip.interval(n,0,t,u)
                    if w:
                        add(t,u,max(O,w[0]))
    return result


def multiple(n):
    """One set of marks in each touched component plus the possible reverse types."""
    result=[]
    reps=ex.representatives(n)
    for g,U,P in comp.completions(n):
        for h,(W,*_) in enumerate(dr.effects(U,P)):
            weights={}
            for i,(lo,hi) in W.items():
                assert 0<=lo<1
                rev=tuple(sorted(im.roots(P,i,h,reps)))
                weights[i]=O/(1-lo),rev
            bundles=[]
            for J,pool in P[h]:
                offers=[]
                for T,L in pool:
                    rows=tuple(((T,reps[T][v]),*weights[i]) for i,v in zip(J,L,strict=True))
                    offers.append((T,L,rows))
                bundles.append(tuple(offers))
            result.append(tuple(bundles))
    return tuple(result)


@lru_cache(None)
def actions(T):
    return tuple(sorted(set(sh.sym(T))))


def add(menu,T,I,values):
    for perm in actions(T):
        row=[-1]*T[1]
        for i,d in zip(I,values,strict=True):
            row[perm[i]]=d
        mask=sum(1<<j for j,x in enumerate(row) if x>=0)
        menu[T][mask].add(tuple(max(0,x) for x in row))


def put(n,S,L,level):
    """All choices of marks. Impossible joint choices may remain."""
    menu=defaultdict(lambda:defaultdict(set))
    stats=Counter()
    for t,row in S.items():
        T,i=t
        if row:
            x=min(lower(w,ratio(t,u,level))[0] for u,w in row.items())
            add(menu,T,(i,),(x,))
    for state in L:
        data=[]
        for part in state:
            D=[]
            for T,I,rows in part:
                choices=[]
                for t,w,R in rows:
                    q=max(ratio(t,u,level) for u in R)
                    choices.append(lower(w,q))
                D.append((T,I,tuple(x for x,r in choices),max(r for x,r in choices)))
            data.append(D)
        if not all(data):
            continue
        z=[min(r for T,I,X,r in D) for D in data]
        if sum(z)>=SCALE:
            stats['blocked_groups']+=1
            continue
        stats['marked_cases']+=1
        for j,D in enumerate(data):
            for T,I,X,r in D:
                if sum(z)-z[j]+r<SCALE:
                    add(menu,T,I,X)
    return {T:{k:tuple(sorted(v)) for k,v in X.items()} for T,X in menu.items()},dict(stats)


def compress(row):
    """Keep all incomparable lower vectors in a fixed mask."""
    K=[]
    for v in sorted(row,key=lambda x:(sum(x),x)):
        if not any(all(a<=b for a,b in zip(y,v,strict=True)) for y in K):
            K.append(v)
    return tuple(K)


def gram(T):
    r=T[1]
    if T==am.BIG:
        return tuple((SCALE,)*2 for _ in range(2))
    U=cert.data_at(T)[3]
    return tuple(tuple(min(SCALE,-(-x*SCALE//1)) for x in row) for row in U)


def least(r,D,l):
    """Cheapest sum on disjoint masks covering exactly one old component."""
    table={mask:min((sum(a*b for a,b in zip(l,x,strict=True)),x) for x in rows)
           for mask,rows in D.items()}
    @lru_cache(None)
    def pick(left):
        if not left:
            return 0,(0,)*r
        choices=[]
        node=left&-left
        for mask,(price,v) in table.items():
            if mask&node and left&mask==mask:
                w=pick(left^mask)
                if w is not None:
                    q,y=w
                    choices.append((q+price,tuple(a+b for a,b in zip(v,y,strict=True))))
        return min(choices) if choices else None
    result=pick((1<<r)-1)
    pick.cache_clear()
    return result


def charge(T,D):
    """Every integer test vector gives an exact Cauchy bound on the whole menu."""
    r=T[1]
    K=gram(T)
    M={k:compress(v) for k,v in D.items()}
    if not M:
        return dict(no_cover=True,price=1,coefficients=[])
    best=Z
    record=(0,)*r
    lam=[SCALE//r]*r
    for step in range(48):
        u=least(r,M,lam)
        if u is None:
            return dict(no_cover=True,price=1,coefficients=[])
        val,x=u
        g=[sum(a*b for a,b in zip(row,lam,strict=True)) for row in K]
        norm=sum(a*b for a,b in zip(g,lam,strict=True))
        test=Q(val*val,SCALE*norm) if norm else Z
        if test>best:
            best,record=test,tuple(lam)
        # This only proposes the next support. No sign decision is
        # inferred from the size of the update or its convergence.
        d=max(1,(r+1)//2)*(1+step//16)
        lam=[max(0,l+(y*SCALE-b)//(SCALE*d)) for l,y,b in zip(lam,x,g,strict=True)]
    val,x=least(r,D,record)
    norm=sum(record[i]*record[j]*K[i][j] for i in range(r) for j in range(r))
    assert min(record)>=0 and (best==Q(val*val,SCALE*norm) if norm else best==0)
    return dict(price=best,coefficients=record,minimum=val,upper_squared_norm=norm,
                masks=len(M),rows=sum(len(x) for x in M.values()))


def ranks(n,tables,must=None):
    r=n if must is None else n-must[1]
    # Cumulative values suffice. No minimizing forest is retained.
    L=[Z]
    for j in range(1,r+1):
        L.append(min(L[j-T[1]]+row['price'] for T,row in tables.items() if T[1]<=j))
    return L[-1]+(0 if must is None else tables[must]['price'])


def run(n,S,L,levels=LEVELS):
    result=[]
    for level in levels:
        menu,stats=put(n,S,L,level)
        table={T:charge(T,menu.get(T,{})) for T in ex.components(n)}
        overall=ranks(n,table)
        one=min(d['price'] for T,d in table.items() if T[1]==n)
        floors={am.join(T):ranks(n,table,T) for T in table}
        high={k:float(v) for k,v in floors.items() if k in ('A'+str(n),'B'+str(n),'D'+str(n))}
        print("level",n,level,round(float(overall),6),round(float(one),6),high,flush=True)
        result.append(dict(level=level,lower=overall,connected=one,summary=stats,
                           conditional=floors,component_rows={am.join(T):d for T,d in table.items()}))
    return result


def domain(n):
    S=singles(n)
    L=multiple(n)
    reports=run(n,S,L)
    return dict(dimension=n,denominator=DEN,edge_pairs=sum(len(x) for x in S.values()),
                group_deletions=len(L),levels=reports)


def determinant(A,F):
    V=[list(x) for x in A]
    ans=F(1)
    for i,row in enumerate(V):
        pivot=row[i]
        assert pivot.sign()>0
        ans*=pivot
        for j in range(i+1,len(V)):
            x=V[j][i]/pivot
            V[j]=[a-x*b for a,b in zip(V[j],row,strict=True)]
    return ans


def power(x,a,F):
    y=F(1)
    for i in range(abs(a)):
        y*=x
    return y if a>=0 else F(1)/y


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    S,L=singles(8),multiple(8)
    types=ex.components(8)
    assignments=[am.match_components(J,G,types) for J in V]
    determinants=[determinant([[G[i][j]/2 for i in J] for j in J],F) for J in V]
    z=next(iter(actual.values()))[1]
    M=[dot(z,x)*dot(z,x)/v for x,v in zip(rays,norms,strict=True)]
    f=[-dot(z,x) for x in walls]
    prices={}
    controls=Counter()
    occurrences=set()
    for level in LEVELS:
        # Compare the 32nd power of H det(G)^level/32 in the field.
        values=[power(x,DEN//2,F)*power(d,level,F) for x,d in zip(M,determinants,strict=True)]
        maxima=[i for i,v in enumerate(values) if all((v-u).sign()>=0 for u in values)]
        prices[str(level)]=maxima
        assert maxima
        menu,stats=put(8,S,L,level)
        for p in maxima:
            controls['maxima']+=1
            occurrences.add(p)
            net=F(0)
            for T,J in assignments[p]:
                k=T[1]
                D=fixture.inverse([[G[i][j] for j in J] for i in J],F)
                X=[sum((v*f[j] for j,v in zip(J,row,strict=True)),F(0)) for row in D]
                e=sum((x*f[j] for x,j in zip(X,J,strict=True)),F(0))/M[p]
                net+=e
                gains=[x*x/(r[i]*M[p]) for i,(x,r) in enumerate(zip(X,D,strict=True))]
                groups=defaultdict(int)
                for i,h in enumerate(J):
                    R=set(V[p])-{h}
                    q,=[q for q,A in enumerate(V) if p!=q and R<=set(A)]
                    w,=set(V[q])-R
                    groups[w]|=1<<i
                    controls['edge_checks']+=1
                for mask in groups.values():
                    assert any(all((x-Q(a*a,SCALE*SCALE)).sign()>=0 for x,a in zip(gains,v,strict=True))
                               for v in menu[T][mask]),(level,p,T,mask)
                    controls['mark_checks']+=1
                info=charge(T,menu[T])
                assert not info.get('no_cover') and (e-info['price']).sign()>=0
                controls['components']+=1
            assert net==1+dot(z,z)/M[p]
    return dict(controls=controls,distinct_vertices=len(occurrences),maxima=prices)


def symbolic():
    assert lower(O,O)==(0,SCALE//2)
    assert lower(Q(25,9),O)[0]<=SCALE//2
    assert lower(O,Q(3,5))[0]==4*SCALE//5
    assert lower(Q(4),Q(3))==(0,0)
    return dict(critical_points=4)
