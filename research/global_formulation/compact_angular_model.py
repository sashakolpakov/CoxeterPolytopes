"""The compact angular relaxation. One measure on all vertex incidences."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import comb,sqrt
from . import compact_distances as base,compact_angular_dual as cert,conic,data
from .compact_distances import Model,Row,O,Z,HALF,root,code
DESCRIPTION="research/global_formulation/compact_angular_model.md"
GRID=10**7
BIG=("I",2)


def down(x):
    return cert.floor(x,GRID)


def up(x):
    return -down(-x)


def scope(n,light):
    if not (n==4 or 8<=n<=12) or (not light and n>10):
        raise ValueError("Validate a new scope first")
    types=[d for d in data.finite_types() if d[1]<=n and (not light or d[0] in "ADE")]
    return {c:tuple(d for d in types if d[1]<=n-c+1 and (c>1 or d[1]==n))
            for c in range(1,n+1)}


@lru_cache(None)
def degrees(T):
    return tuple(len(v) for v in data.graph(*T))


@lru_cache(None)
def freq(T):
    return Counter(degrees(T))


@lru_cache(None)
def paths(T):
    g=data.graph(*T)
    n=T[1]
    d=[[0 if i==j else 1 if j in g[i] else n for j in range(n)] for i in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    assert max(map(max,d))<n
    return d


def join(*items):
    return "_".join(code(x) if isinstance(x,tuple) else str(x) for x in items)


def linear_sum(u):
    return sum(u,Row())


def types_together(n,c,D,F):
    return c>=2 and (D[1]+F[1]==n if c==2 else D[1]+F[1]<=n-c+2)


class Program(Model):
    def __init__(self,n,light,mode):
        super().__init__(n)
        self.light=light
        self.level=mode
        self.classes=scope(n,light)
        self.registry="chamber"
        self.dot=Counter()
        self.total=self.pos("total")
        self.ge("normalize",1-self.total)
        self.obj=self.pos("slack")
        self.feature=[Row() for i in range(26)]
        self.feature[0]=comb(n,2)*self.total
        self.pop={}
        self.pair={}
        self.mark={}
        self.cm={}
        self.corner=defaultdict(Row)
        self.exposures=defaultdict(Row)
        self.exchange=defaultdict(Row)
        self.energy=Row()
        self.edges=Row()
        self.hidden=Row()
        self.hidden_cost=Row()

    def slot(self,*x):
        return self.var(join(*x),self.registry)

    def pos(self,*x):
        r=self.slot(*x)
        self.ge("positive_"+join(*x),r)
        return r

    def identity(self,label,A,B):
        if A-B:
            self.zero(label,A-B)

    def ge(self,label,q):
        if q:
            if not isinstance(q,dict):
                raise ValueError((label,q))
            super().ge(label,q)

    def link(self):
        # The configuration of the endpoints may be averaged over every labelling.
        n=self.n
        assert min(data.feature_minimum_ranks().values())>n
        for c,types in self.classes.items():
            self.registry=f"vertex_{c}"
            self.cm[c]=m=self.pos("population",c)
            for D in types:
                t=join(c,D)
                a=self.pos("copies",t)
                e=self.pos("energy",t)
                self.ge("component_cap_"+t,a-e)
                self.pop[c,D]=(a,e)
                same=sum((base.source().finite_same_weight(D,i,j)
                          for i,j in combinations(range(D[1]),2)),Z)
                assert same==comb(D[1],2)-int(D==("D",12))
                self.feature[1]+=same*a
            self.identity(f"rank_{c}",linear_sum(D[1]*self.pop[c,D][0] for D in types),n*m)
            self.identity(f"count_{c}",linear_sum(self.pop[c,D][0] for D in types),c*m)
            q=m-linear_sum(self.pop[c,D][1] for D in types)
            self.ge(f"residual_{c}",q)
            for D,F in combinations_with_replacement(types,2):
                if not types_together(n,c,D,F):
                    continue
                t=join(c,D,F)
                p=self.pos("pair",t)
                self.pair[c,D,F]=self.pair[c,F,D]=p
                self.feature[3]+=(O if D!=F else HALF)*base.cross(D,F)*p
                for T,U in (((D,F),(F,D)) if D!=F else ((D,F),)):
                    self.mark[c,T,U]=self.pos("charge",c,T,U)
                self.ge("pair_cap_"+t,p-self.mark[c,D,F]-self.mark[c,F,D])
            for D in types:
                a,e=self.pop[c,D]
                t=join(c,D)
                J=[F for F in types if (c,D,F) in self.pair]
                for label,src,right in (("copies",self.pair,a),("energy",self.mark,e)):
                    self.identity(f"{label}_partners_{t}",linear_sum(src[c,D,F] for F in J),(c-1)*right)
                    self.identity(f"{label}_rank_{t}",linear_sum(F[1]*src[c,D,F] for F in J),(n-D[1])*right)
                r=a-e-linear_sum(self.mark[c,F,D] for F in J)
                self.ge("deficit_"+t,r)
                self.ge("local_reserve_"+t,(n//D[1])*q-r)
        self.identity("all_populations",linear_sum(self.cm.values()),self.total)
        self.identity("remaining_energy",self.total-self.obj,linear_sum(e for m,e in self.pop.values()))
        self.registry="corner_feature_mass"
        atoms=data.atoms()
        x=[self.pos("corner",i) for i in range(26)]
        for j in range(26):
            self.identity(f"feature_marginal_phi{j}_potential0",self.feature[j],
                           linear_sum(atoms[i][j]*x[i] for i in range(26)))

    def finish(self):
        assert len(self.labels)==len(set(self.labels))
        assert len(self.B)==len(set(b["name"] for b in self.B))
        P=self.export(self.level+1)
        # Presolve pivots in this order. Eliminate auxiliary coordinates
        # locally before any shared marginal can couple unrelated classes.
        names=("corner_","projection_","direction_","slack","total","population_",
               "axis_","exposure_","pair_","charge_","copies_","energy_","wall_")
        def group(v):
            return next((i for i,s in enumerate(names) if v.startswith(s)),len(names))
        P["variables"]=sorted(P["variables"],key=group)
        P["metadata"].update(scope="All vertex incidences of compact chambers in one dimension",
             actual_polytope_lift=DESCRIPTION,simply_laced_meeting_pairs=self.light,
             rank_scope="Every spherical component of rank at most n, constrained by the total rank. No affine components. "+(
                   "Only meeting labels two and three." if self.light else "All finite labels, including the dihedral tail."),
             regime="angle",objective_coordinate="slack")
        return P,dict(slack=O)


@lru_cache(None)
def branches(T,i):
    """Ranks of all fragments when i leaves its own component."""
    left=set(range(T[1]))-{i}
    g=data.graph(*T)
    pieces=[]
    while left:
        part={min(left)}
        while True:
            a=len(part)
            part |= (set().union(*(g[u] for u in part))-{i})
            if a==len(part):
                break
        left-=part
        pieces.append(len(part))
    assert sum(pieces)==T[1]-1 and len(pieces)==degrees(T)[i]
    return tuple(sorted(pieces))


def overlap(n,c,T,i,key):
    """An endpoint lower price for the shared components at one edge."""
    r=c+degrees(T)[i]-1
    def weight(a):
        if key==0:
            return Z
        if key==1:
            return Q(1,2*(n-r+1))
        if key==2:
            return Q(1,2*(a+1))
        if key>=3:
            return min(Q(1,2*(a+1)),Q(1,2*key))
        raise ValueError(key)
    # For a decreasing convex function the largest sum at fixed total
    # puts all the excess into one part. Use a rank recurrence also for
    # the truncated weights where the convexity argument need not hold.
    @lru_cache(None)
    def penalty(m,d):
        if d==0:
            assert not m
            return Z
        if d==1:
            return weight(m)
        return max(weight(k)+penalty(m-k,d-1) for k in range(1,m-d+2))
    return sum((weight(a) for a in branches(T,i)),Z)-penalty(n-T[1],c-1)


def log_low(x):
    """ln(x) bounded from below for any positive rational."""
    assert x>0
    if x<1:
        w=(1-x)/(1+x)
        return down(-2*(sum((w**k/k for k in range(1,24,2)),Z)+w**25/(25*(1-w*w))))
    u=(x-1)/(x+1)
    return down(2*sum((u**k/k for k in range(1,24,2)),Z))


def edge_price(p,c,T,i,m,x,h):
    t=c+degrees(T)[i]-1
    assert 1<=t<p.n
    # At a vertex the local contribution from this axis is H^2-X_i^2.
    z=m-x
    low=1/(1-down((1+root(5))/4)**2) if T==BIG else cert.Cpair(T)[0][i][i]
    hit=near_heavy(T,i,i)
    loss=(2*z if hit else Row())+up(1-root(HALF))*h
    val=up(O/low)*(m+x)-z+loss
    for key in (0,1,2,3,5):
        d=overlap(p.n,c,T,i,key)
        p.exchange[t,"product",key]+=val-down(d)*z
        if p.light and key in (0,1,2):
            # The support of exp at a rational K. ln(1+q) >= 0.69 q
            # for overlap q between zero and one.
            logd=log_low(low)
            for K in (Q(5,4),Q(3,2),Q(2),Q(5,2),Q(3),Q(4),Q(6)):
                cost=down(K*(1+logd+log_low(1/K)+Q(69,100)*d))
                p.exchange[t,"length",key,K.numerator,K.denominator]+=m+x-cost*z


def excess(k,upper):
    """Rigorous bounds on the angular excess arcsin(k)/pi."""
    assert 0<=k<=1
    if k==1:
        return HALF
    if k==0:
        return Z
    y=k/root(1-k*k,not upper)
    f=up if upper else down
    a,b=cert.atan(f(y))
    return min(HALF,max(Z,f(b/cert.PI0 if upper else a/cert.PI1)))


THRESHOLDS=(Z,Q(1,24),Q(1,12),Q(1,8),Q(1,6),Q(1,5))


@lru_cache(None)
def triangle_angles():
    from . import compact_endpoint_reach as reach
    ans={v:3*HALF for v in THRESHOLDS}
    count=Counter()
    for A in reach.cores():
        m=len(A)
        if m==2:
            continue
        for tri in combinations(range(m),3):
            angles=[]
            count[m]+=1
            for h in tri:
                i,j=sorted(set(tri)-{h})
                K=reach.correlate(reach.omit(A,h))
                k=K[i-int(i>h)][j-int(j>h)]
                angles.append(excess(k,False))
            for t in THRESHOLDS:
                ans[t]=min(ans[t],sum((max(Z,a-t) for a in angles),Z))
    assert count=={3:44,4:36,5:50} and ans[Z]>HALF
    return ans


@lru_cache(None)
def tangent(u):
    a,b=cert.tangent(u,Z)
    return down(a/cert.PI1),up(b/cert.PI0)


def angle(p,t,m,z,d,depth,a,b,e,other=(),heavy=False,axes=None):
    """Absolute units are half angles divided by pi."""
    q=p.pos("half_angle",t)
    p.ge("half_cap_"+t,z-2*q)
    p.ge("height_cap_"+t,m-z)
    p.ge("direction_cap_"+t,m-d)
    queries={Q(1,2),Q(3,4),O,Q(3,2),Q(2),Q(3),*other}
    for u in sorted(queries):
        A,B=tangent(u)
        p.ge(join("angle",t,u.numerator,u.denominator),q-A*z+B*d)
    c=depth
    r=c+a+b-2-e
    assert 1<=r<=p.n-2,(p.n,c,a,b,e)
    lo,hi=sorted((a-e,b-e))
    assert 0<=lo<=hi<=3
    p.corner[r,"angle"]+=q
    p.corner[r,"height"]+=z
    p.corner[r,"direction"]+=d
    p.corner[r,"count"]+=m
    p.corner[r,"degree",lo,hi,e]+=z
    if e:
        p.corner[r,"bond"]+=z
    if c>1 or e:
        p.corner[r,"marked"]+=z
    if heavy:
        p.corner[r,"visible"]+=z
    if axes:
        D,i,j=axes
        x=paths(D)[i][j]
        for h in (2,3,7):
            if x<=h:
                p.corner[r,"near",h]+=z
        p.corner[r,"positive"]+=z
        if not p.light:
            cap=HALF if D==BIG else excess(cert.data_at(D)[3][i][j],True)
            for h in THRESHOLDS:
                p.corner[r,"excess",h]+=max(Z,cap-h)*z


def matrix_sum(M,B):
    n=len(M)
    return linear_sum((B[i][j]+(B[j][i] if i!=j else 0))*M[i][j]
                  for i in range(n) for j in range(i,n))


def moment(p,c,T,m,e):
    t=join(c,T)
    I=range(T[1])
    M=[[None]*len(I) for _ in I]
    for i in I:
        for j in range(i,len(I)):
            M[i][j]=M[j][i]=p.pos("wall",t,i,j)
    C,U=cert.Cpair(T)
    p.ge("energy_lower_"+t,e-matrix_sum(M,[[down(x) for x in row] for row in C]))
    p.ge("energy_upper_"+t,matrix_sum(M,[[up(x) for x in row] for row in U])-e)
    for i,j in combinations(I,2):
        p.ge(join("height_plane",t,i,j),M[i][i]+M[j][j]-2*M[i][j])
    if p.level>=2:
        p.psd("height_gram_"+t,M)
    return M


def component(p,c,T):
    """The full family of same-component pairs, followed by cross-component marginals."""
    m,e=p.pop[c,T]
    label=join(c,T)
    p.registry=join("component",c,T)
    n=T[1]
    I=range(n)
    V=[]
    if T!=BIG:
        M=moment(p,c,T,m,e)
        v,w,K,R,graph=cert.data_at(T)
        C,U=cert.Cpair(T)
        anchors=cert.proposal(T,"dual") if n>=3 else {}
    for i in I:
        t=join(label,i)
        x=p.pos("axis",t)
        V.append(x)
        p.ge("axis_energy_"+t,e-x)
        if T==BIG:
            k=down((O+root(5))/4)
            p.ge("dihedral_lower_"+t,x-down(k*k)*e)
            d=Q(1)
        else:
            for high in (False,True):
                u,g=(w[i],up) if high else (v[i],down)
                b=matrix_sum(M,[[g(y*z) for y in u] for z in u])
                p.ge("axis_hi_"+t if high else "axis_lo_"+t,b-x if high else x-b)
            d=root(C[i][i])
        p.exposures[c,degrees(T)[i]]+=(p.n-n)*x
        p.energy+=x
        p.edges+=m-x
        h=Row()
        if not p.light:
            h=p.pos("heavy_exchange",t)
            p.ge("exchange_cap_"+t,m-x-h)
            p.hidden+=h
            p.hidden_cost+=max(Z,down((root(HALF)*d-1)/2))*h
        edge_price(p,c,T,i,m,x,h)
    for i,j in combinations(I,2):
        t=join("in",label,i,j)
        z=p.pos("projection",t)
        D=p.pos("direction",t)
        if T==BIG:
            p.identity("dihedral_projection_"+t,z,m-e)
            p.ge("dihedral_width_"+t,up((O-k)/(O+k))*m-D)
            u=(Q(4),Q(8),Q(16))
        else:
            P,Q2=cert.deleted(T,i,j)
            p.ge("projection_lo_"+t,z-m+e-matrix_sum(M,[[down(v) for v in r] for r in P]))
            p.ge("projection_hi_"+t,m-e+matrix_sum(M,[[up(v) for v in r] for r in Q2])-z)
            g=[v[i][l]-w[j][l] for l in I]
            f=[w[i][l]-v[j][l] for l in I]
            k,l=K[i][j],R[i][j]
            u0,u1=O/(1+l),O/(1+k)
            for upper in (False,True):
                a=up((O-k)/(O+k)) if upper else down((O-l)/(O+l))
                B=[[Z]*n for _ in I]
                for h in I:
                    for b in range(h,n):
                        z0=cert.mul(g[h],f[h],g[b],f[b],not upper)
                        value=z0*(u0 if (z0>=0)==upper else u1)
                        B[h][b]=B[b][h]=down(value) if upper else up(value)
                val=a*m-matrix_sum(M,B)
                p.ge(("width_hi_" if upper else "width_lo_")+t,val-D if upper else D-val)
            # The support parameter only sets a tangent. No input height is fixed.
            natural=down(root((1+k)/(1-k)))
            u=(natural,anchors[i,j]) if n>=3 else (natural,)
        a,b=degrees(T)[i],degrees(T)[j]
        edge=int(paths(T)[i][j]==1)
        visible=T[0] in "BFHI" and near_heavy(T,i,j)
        angle(p,t,m,z,D,c,a,b,edge,u,visible,(T,i,j))
        p.ge("under_edge_i_"+t,m-V[i]-z)
        p.ge("under_edge_j_"+t,m-V[j]-z)


def near_heavy(T,i,j):
    if T[0] not in "BFHI":
        return False
    n=T[1]
    k={"B":n-2,"F":1,"H":0,"I":0}[T[0]]
    d=paths(T)
    return min(d[a][b] for a in (i,j) for b in (k,k+1))<=3


def cross_pairs(p,c,types):
    """Retain the ordered marginals conditional on degrees of the two ends."""
    if c<2:
        return
    p.registry=join("cross",c)
    M=defaultdict(Row)
    B=defaultdict(Row)
    evidence=defaultdict(Row)
    for T,U in product(types,repeat=2):
        if (c,T,U) not in p.pair:
            continue
        for a,k in freq(T).items():
            for b,l in freq(U).items():
                M[a,b]+=k*l*p.pair[c,T,U]
                B[a,b]+=k*l*p.mark[c,T,U]
                if not p.light:
                    i=sum(1 for j,g in enumerate(degrees(T)) if g==a and near_heavy(T,j,j))
                    j=sum(1 for j,g in enumerate(degrees(U)) if g==b and near_heavy(U,j,j))
                    evidence[a,b]+=(k*l-(k-i)*(l-j))*p.pair[c,T,U]
    assert all(M[a,b]==M[b,a] for a,b in M)
    exposed={}
    for a,b in sorted(M):
        t=join(c,a,b)
        x=p.pos("exposure",t)
        p.ge("exposure_cap_"+t,B[a,b]-x)
        exposed[a,b]=x
    for a in sorted({a for a,b in M}):
        p.identity(join("common_axes",c,a),
                linear_sum(x for (i,j),x in exposed.items() if i==a),p.exposures[c,a])
    for a,b in sorted(M):
        if a>b:
            continue
        t=join("out",c,a,b)
        m=M[a,b]
        x,y=exposed[a,b],exposed[b,a]
        w=O if a!=b else HALF
        z=p.pos("projection",t)
        p.identity("right_angle_"+t,z,w*(m-x-y))
        dot=p.pos("dot",t)
        for i in range(-3,4):
            h=Q(2)**i
            p.ge(join("cauchy",t,i+3),h*x+y/h-2*dot)
        if p.level>=2:
            p.psd("cross_gram_"+t,[[x,dot],[dot,y]])
        d=z+2*w*dot
        # A common value of the product moment for every support.
        angle(p,t,w*m,z,d,c,a,b,0,(Q(9,10),Q(3,5)))
        if not p.light and evidence[a,b]:
            v=p.pos("cross_visible",t)
            p.ge("visible_size_"+t,w*evidence[a,b]-v)
            p.ge("visible_mass_"+t,z-v)
            p.corner[c+a+b-2,"visible"]+=v


def polygons(p):
    p.registry="polygons"
    G=p.corner
    total3=Row()
    total4=Row()
    silent=Row()
    visible=Row()
    check=Row()
    for r in range(1,p.n-1):
        z=G[r,"height"]
        d=G[r,"direction"]
        purchase=G[r,"angle"]
        N=G[r,"count"]
        q=p.pos("quadrilaterals",r)
        total4+=q
        y=Row()
        w=Row()
        if not p.light:
            w=p.pos("triangles",r)
            y=p.pos("silent",r)
            p.ge(f"silent_upper_{r}",q-y)
            visible+=G[r,"visible"]
            total3+=w
            silent+=y
            p.ge(f"triangle_path2_{r}",G[r,"near",2]-w)
            p.ge(f"triangle_path3_{r}",G[r,"near",3]-2*w)
            for j,h in enumerate(THRESHOLDS):
                p.ge(f"angular_excess_{r}_{j}",G[r,"excess",h]-triangle_angles()[h]*w
                      -max(Z,Q(1,6)-h)*(q-y)-max(Z,Q(1,26)-h)*y)
        p.ge(f"short_path_{r}",G[r,"near",7]-2*w-q)
        p.ge(f"ambient_bond_{r}",G[r,"bond"]+y-q)
        p.ge(f"alternation_{r}",G[r,"marked"]+2*y-2*q)
        p.ge(f"incidence_mass_{r}",z-3*w-4*q)
        p.ge(f"angular_cost_{r}",z+2*w+q-5*purchase)
        # The linear sum of squared cotangents contributes the same common heights.
        C=down(1+2/root(5,True))
        p.ge(f"cotangent_{r}",d-C*(z-3*w-4*q)-w-4*q)
        p.ge(f"projected_counts_{r}",N-z)
        check+=N
    assert check  # The equality below checks all cross and internal multiplicities.
    p.identity("all_corners",check,comb(p.n,2)*p.total)
    if not p.light:
        p.ge("heavy_sides",visible+(p.n-1)*p.hidden-2*(total3+silent))
        p.ge("hidden_length",p.energy-p.hidden_cost)
        p.ge("triangle_exchange",3*p.edges-6*total3)
        a,b=divmod(p.n,4)
        p.ge("triangle_groups",(6*a+comb(b,2))*p.total-3*total3)
    for tag,value in sorted(p.exchange.items()):
        p.ge(join("reverse",*tag),value)
    return total3,total4


def compile_model(n,light,mode):
    assert type(light)==bool and mode in (0,1,2)
    p=Program(n,light,mode)
    p.link()
    if mode:
        for c,types in p.classes.items():
            for T in types:
                component(p,c,T)
            cross_pairs(p,c,types)
        polygons(p)
    return p


def build(n,light,mode):
    return compile_model(n,light,mode).finish()


def match_components(I,gram,allowed):
    """Identify each actual component with a full schema, including its labels."""
    old=set(I)
    def label(a,b):
        x=-gram[a][b]
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        assert x*x==1+x and (x-1).sign()>0
        return 5
    answer=[]
    def template(T,i,j):
        if j not in data.graph(*T)[i]:
            return 2
        if T[0]=="I" or T[0]=="H" and max(i,j)==1:
            return 5
        if T[0]=="B" and max(i,j)==T[1]-1 or T[0]=="F" and max(i,j)==2:
            return 4
        return 3
    while old:
        component={min(old)}
        start=len(component)
        while True:
            component|={v for v in old-component if any(label(s,v)>2 for s in component)}
            if len(component)==start:
                break
            start=len(component)
        old-=component
        def fit(T,prefix):
            if len(prefix)==len(component):
                return prefix
            i=len(prefix)
            for v in sorted(component-set(prefix)):
                if sum(label(v,w)>2 for w in component-{v})!=degrees(T)[i]:
                    continue
                if all(label(v,w)==template(T,i,j) for j,w in enumerate(prefix)):
                    trial=fit(T,(*prefix,v))
                    if trial:
                        return trial
        for T in allowed:
            if len(component)!=T[1]:
                continue
            mapping=fit(T,())
            if mapping:
                answer.append((T,mapping))
                break
        else:
            raise ValueError((I,component))
    return answer


def element_value(q,f,F):
    return sum((f[s]*a for s,a in q.items() if s and f[s].sign()),F(q.get("",Z)))


def realize(p,F,basic,total):
    """Fill the angular epigraphs directly, then check every original row and cone."""
    P,obj=p.finish()
    assert set(basic)<=set(p.V),set(basic)-set(p.V)
    point={k:basic.get(k,F(0))/total for k in p.V}
    def read(q):
        return element_value(q,point,F)
    point["corner_1"]=read(p.feature[1])
    point["corner_3"]=read(p.feature[3])
    point["corner_0"]=read(p.feature[0])-point["corner_1"]-point["corner_3"]
    # The upper endpoint weakens the tangent bound and is at least the actual D.
    for block in P["blocks"]:
        name=block["name"]
        if name.startswith(("width_hi_","dihedral_width_","direction_cap_in_")):
            q=block["entries"][0][0]
            k,=[s for s in q if s.startswith("direction_")]
            assert q[k]==-1
            x=read(q)+point[k]
            if not name.startswith("direction_cap_") or (x-point[k]).sign()<0:
                point[k]=x
    # Use the largest of the prescribed lower bounds (including zero).
    for block in P["blocks"]:
        name=block["name"]
        if name.startswith("angle_"):
            q=block["entries"][0][0]
            k,=[s for s in q if s.startswith("half_angle_")]
            assert q[k]==1
            r=read(q)
            if r.sign()<0:
                point[k]-=r
    for tag,q in zip(p.labels,p.eq,strict=True):
        e=read(q)
        assert not e.sign(),(tag,e.encoded())
    checked=Counter()
    for block in P["blocks"]:
        A=[[read(q) for q in row] for row in block["entries"]]
        assert all(x==[y[i] for y in A] for i,x in enumerate(A))
        name=block["name"]
        checked[len(A)]+=1
        # Exact LDL with a required zero row on a singular pivot.
        for i in range(len(A)):
            a=A[i][i]
            assert a.sign()>=0,(name,i,a.encoded())
            if not a.sign():
                assert all(not b.sign() for b in A[i][i+1:]),(name,i)
                continue
            for j in range(i+1,len(A)):
                for k in range(j,len(A)):
                    A[j][k]=A[k][j]=A[j][k]-A[i][j]*A[i][k]/a
    assert point["total"]==1 and read(obj).sign()>0
    return dict(blocks=len(P["blocks"]),matrix_orders=dict(checked),equations=len(p.eq),
          variables=len(p.V),slack=read(obj).encoded(),saturated=point["total"]==1,
          positive_coordinates=sum(x.sign()>0 for x in point.values()))


def regular_control(F):
    """Uniform local data of a regular compact right-angled four-cell with pentagons."""
    n=4
    p=compile_model(n,True,2)
    A=("A",1)
    x=F(-2,1)  # common squared edge height when H=1
    assert (1-n*x).sign()>0 and 1-2*x==F(5,-2)
    d=dict(total=F(1),slack=1-n*x)
    d[join("population",n)]=F(1)
    d[join("copies",n,A)]=F(n)
    d[join("energy",n,A)]=n*x
    d[join("wall",n,A,0,0)]=n*x
    d[join("axis",n,A,0)]=n*x
    d[join("pair",n,A,A)]=F(n*(n-1))
    d[join("charge",n,A,A)]=n*(n-1)*x
    d[join("exposure",n,0,0)]=n*(n-1)*x
    d[join("dot","out",n,0,0)]=n*(n-1)*x
    d[join("projection","out",n,0,0)]=comb(n,2)*(1-2*x)
    return realize(p,F,d,F(1))


def measured_control(fixture):
    from .compact_all_vertices import bracket
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    f=[-dot(z,y) for y in walls]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    n=8
    program=compile_model(n,False,2)
    all_types=sorted(set(t for v in program.classes.values() for t in v))
    total=sum(H,F(0))
    d=defaultdict(lambda:F(0))
    d["total"]=total
    d["slack"]=len(V)*delta
    polygons=defaultdict(list)
    hist=Counter()
    def heavy(i,j):
        return (G[i][j]+1).sign()<0 and (G[i][j]+2).sign()>0
    for p,I in enumerate(V):
        J=set(I)
        chosen=match_components(I,G,all_types)
        c=len(chosen)
        m=H[p]
        d[join("population",c)]+=m
        energy=[]
        axes={}
        for a,(T,L) in enumerate(chosen):
            hist[code(T)]+=1
            assert T in program.classes[c]
            C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
            q=[sum((C[i][j]*f[b] for j,b in enumerate(L)),F(0)) for i in range(len(L))]
            e=sum((u*f[y] for u,y in zip(q,L,strict=True)),F(0))/2
            energy.append(e)
            d[join("copies",c,T)]+=m
            d[join("energy",c,T)]+=e
            for i,s in enumerate(L):
                if T!=BIG:
                    for j in range(i,len(L)):
                        d[join("wall",c,T,i,j)]+=f[s]*f[L[j]]/2
                x=q[i]*q[i]/(2*C[i][i])
                d[join("axis",c,T,i)]+=x
                B,=[set(B) for B in V if B!=I and J-{s}<=set(B)]
                h,=B-J
                if heavy(h,s):
                    d[join("heavy_exchange",c,T,i)]+=m-x
                axes[s]=(a,T,i,x,degrees(T)[i])
        assert sum(energy,F(0))+delta==m
        for i,(T,L) in enumerate(chosen):
            for j,(U,M) in enumerate(chosen):
                if i==j:
                    continue
                D,E=sorted((T,U))
                if T<=U:
                    d[join("pair",c,D,E)]+=m
                d[join("charge",c,T,U)]+=energy[i]
        for s,t in combinations(sorted(J),2):
            a,T,i,x,h=axes[s]
            b,U,j,y,k=axes[t]
            if a==b:
                A=fixture.inverse([[G[u][v]/2 for v in I] for u in I],F)
                u,v=I.index(s),I.index(t)
                ux=sum((A[u][l]*f[o] for l,o in enumerate(I)),F(0))
                vy=sum((A[v][l]*f[o] for l,o in enumerate(I)),F(0))
                P=(x+y-ux*vy*A[u][v]/(A[u][u]*A[v][v]))/(1-A[u][v]*A[u][v]/(A[u][u]*A[v][v]))
                key=join("in",c,T,min(i,j),max(i,j))
                e=G[s][t].sign()<0
            else:
                e=False
                P=x+y
                d[join("exposure",c,h,k)]+=x
                d[join("exposure",c,k,h)]+=y
                key=join("out",c,min(h,k),max(h,k))
                # A lower square-root bracket retains the 2x2 Gram test.
                d[join("dot",key)]+=F((2 if h==k else 1)*bracket(x*y,True,1<<65)[0])
            S=tuple(sorted(J-{s,t}))
            r=len(S)-sum(G[i][j].sign()<0 for i,j in combinations(S,2))
            assert r==c+h+k-2-int(e)
            W=m-P
            assert W.sign()>0
            if a!=b and (near_heavy(T,i,i) or near_heavy(U,j,j)):
                d[join("cross_visible",key)]+=W
            d[join("projection",key)]+=W
            polygons[S].append((r,W,e))
    seen=Counter()
    for S,corner in polygons.items():
        r,W,_=corner[0]
        assert all(r==k and W==v for k,v,e in corner)
        m=len(corner)
        seen[m]+=1
        if m==3:
            d[join("triangles",r)]+=W
        if m==4:
            d[join("quadrilaterals",r)]+=W
            if not any(e for k,v,e in corner):
                d[join("silent",r)]+=W
    assert seen=={3:132,4:168,5:16}
    return dict(regular4=regular_control(F),measured8=realize(program,F,d,total),
                components=dict(hist),incidences=sum(m*w for m,w in seen.items()))
