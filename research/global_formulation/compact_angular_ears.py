"""Ear volume inequalities in ordinary units using the shared group size census."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, isqrt, prod

from . import compact_angular_flag_groups as fg
from .compact_angular_flag_groups import am, combine, curv, join, links, series
from . import compact_angular_transport_moments as tm

DESCRIPTION = "research/global_formulation/compact_angular_ears.md"
SUPPLEMENTS = (fg.DESCRIPTION, tm.DESCRIPTION, *tm.SUPPLEMENTS,
               "research/global_formulation/compact_inradius_moments.md",
               "research/global_formulation/compact_endpoint_reach.md",
               "research/global_formulation/compact_endpoint_reach.py",
               "research/global_formulation/compact_angular_unique.md",
               "research/global_formulation/compact_angular_groups.md",
               "research/global_formulation/compact_angular_flag_groups.py")
SCALE = 1000
GRID = 10**8
PI = Q(22,7)


def speed(cost):
    assert cost >= 1
    return isqrt((1-1/cost)*SCALE**2//1)


@lru_cache(None)
def order_floor():
    """All directions below 1/2 have a common new wall, hence one common core."""
    bounds = [500]*4
    for A in tm.groups.core.cores():
        for h in range(len(A)):
            row = []
            for i in range(len(A)):
                if i != h:
                    a,u = tm.groups.contact(A,h,i)
                    b,v = tm.groups.contact(A,i,h)
                    assert a == b
                    row.append(speed(a*a*u*v))
            assert 1 <= len(row) <= 4
            for j,x in enumerate(sorted(row)):
                bounds[j] = min(bounds[j],max(200,x))
    assert bounds == sorted(bounds)
    return tuple(bounds)


@lru_cache(None)
def individual(T,i):
    U = links.pool(T)
    if U == am.BIG:
        low = 1/(1-((1+am.root(5))/4)**2)
        high = None
    else:
        L,H = am.cert.Cpair(T)
        low,high = L[i][i],H[i][i]
    allowed = tm.marks.allowed(U,(i,))
    return speed(min(ell*ell*max(1,low/a) for need,a,ell in tm.templates()
                     if need <= allowed and (high is None or a <= high)))


@lru_cache(None)
def determinant(T,I):
    """Outward bounds by a leaf expansion of the induced forest."""
    if not I:
        return Q(1),Q(1)
    G = curv.weights(T)
    i = next(x for x in I if sum(y in I for y in G[x]) <= 1)
    rest = tuple(x for x in I if x!=i)
    lo,hi = determinant(T,rest)
    for j in rest:
        if j in G[i]:
            a,b = determinant(T,tuple(x for x in rest if x!=j))
            m = G[i][j]
            assert m in (3,4,5)
            lo -= b*tm.groups.core.weight(m,True)**2
            hi -= a*tm.groups.core.weight(m,False)**2
    assert 0<lo<=hi
    return lo,hi


@lru_cache(None)
def factor(T,J):
    if len(J) <= 1:
        return GRID
    if T == curv.IINF:
        return 0
    if T == curv.I6:
        return GRID//2
    I = tuple(range(T[1]))
    num = determinant(T,tuple(i for i in I if i not in J))[0]*determinant(T,I)[0]**(len(J)-1)
    den = prod(determinant(T,tuple(k for k in I if k!=i))[1] for i in J)
    return isqrt(num*GRID**2/den//1)


def term(a,d):
    return prod(a)*((d+2)*SCALE**2+sum(x*x for x in a))


@lru_cache(None)
def sorted_terms(a,d):
    return sorted(term(v,d) for v in combinations(a,d))


def coefficient(n,R,d):
    """Both weight rules and all thresholds for size of the largest group."""
    components = R+(curv.A1,)*(n-series.weight(R))
    dirs = [(k,i) for k,T in enumerate(components) for i in range(T[1])]
    speeds = [individual(components[k],i) for k,i in dirs]
    singleton = next((i for i,(k,_) in enumerate(dirs) if components[k]==curv.A1),None)
    factors = [[],[]]
    direct = [0,0]
    fallback = [0,0]
    for J in combinations(range(n),d):
        touched = defaultdict(list)
        for i in J:
            k,u = dirs[i]
            touched[k].append(u)
        mult = GRID
        for k,L in touched.items():
            if len(L)>1:
                mult = mult*factor(components[k],tuple(L))//GRID
        lam = (2*d,d*(d+1) if len(touched)==d else d+1)
        x = term([max(200,speeds[i]) for i in J],d)
        y = term([max(900,speeds[i]) for i in J],d) if singleton not in J else 0
        for j in range(2):
            v = mult*lam[j]
            factors[j].append(v)
            direct[j] += v*x
            fallback[j] += v*y
    scale = (1/(2*PI) if d==2 else 3/(4*PI**2))/(factorial(d)*GRID*2*d*(d+1)*SCALE**(d+2)*(d+2))
    factors = [sorted(arr,reverse=True) for arr in factors]
    result = {}
    for s in range(1,5):
        lower = order_floor()[:s]+(500,)*(n-s)
        u = tuple(max(x,y) for x,y in zip(lower,sorted(speeds),strict=True))
        costs = sorted_terms(u,d)
        for j in range(2):
            value = max(direct[j],sum(a*b for a,b in zip(factors[j],costs,strict=True)))
            if singleton is not None:
                value = min(value,fallback[j])
            assert value>0
            result[j,s] = scale*value
            if s>1:
                assert result[j,s]<=result[j,s-1]
    return result


def name(n,R,s):
    return join("ear_cdf",n,*R,s)


@lru_cache(None)
def table(n,d):
    return {R:coefficient(n,R,d) for R in series.indices(n)}


def extension(n):
    assert n in (8,9,10)
    counts = series.transfers(n,False)
    groups = defaultdict(list)
    variables, rows = [], []
    levels = [s for s in range(1,4) if order_floor()[s] < 500]
    for R in series.indices(n):
        c = fg.parts(n,R)
        groups[c].append(R)
        previous = {}
        for s in levels:
            x = name(n,R,s)
            variables.append(x)
            if previous:
                rows.append(("ge",join(x,"increasing"),combine((1,{x:1}),(-1,previous))))
            previous = {x:1}
        if previous:
            rows.append(("ge",join("ear_limit",*R),combine((1,counts[n,R,0]),(-1,previous))))
    for c,V in groups.items():
        for s in levels:
            total = {join("vertex_groups",c,links.token(A)):1 for A in links.partitions(n) if max(A)<=s}
            rows.append(("eq",join("ear_marginal",c,s),
                         combine((1,total),(-1,{name(n,R,s):1 for R in V}))))
    for d in (2,4):
        volume = {join("div_volume",d,*U):1 for U in series.indices(n-d)}
        for j in (0,1):
            terms = [(1,volume)]
            for R,cost in table(n,d).items():
                terms.append((-cost[j,4],counts[n,R,0]))
                for s in range(1,4):
                    diff = cost[j,s+1]-cost[j,s]
                    assert not diff or s in levels
                    if diff:
                        terms.append((diff,{name(n,R,s):1}))
            rows.append(("ge",join("ear_lower",d,j),combine(*terms)))
    return variables,rows


def control(fixture):
    """Check the edge floors and group marginals on actual H8 Klein coordinates."""
    n = 8
    F,_,dot,_,G,vertices,rays,norms,_ = fixture.example()
    types = sorted({T for group in am.scope(n,False).values() for T in group})
    faces = defaultdict(list)
    for p,I in enumerate(vertices):
        for J in series.subset_counts(I):
            faces[frozenset(J)].append(p)
    data,volumes = Counter(),Counter()
    for I in faces:
        A = tuple(sorted(T for T,_ in am.match_components(I,G,types)))
        for (s,U),a in series.direct_angles(A).items():
            d = n-s
            if d in (2,4):
                volumes[d,U] += (-1)**(n-len(I)+d//2)*a
    for (d,U),v in volumes.items():
        data[join("div_volume",d,*U)] += v
    cdfs,checked = Counter(),0
    for v,I in enumerate(vertices):
        parts = am.match_components(I,G,types)
        R = series.monomial([T for T,_ in parts])
        for mu in series.subset_counts(R):
            data[series.column(n,mu)] += 1/series.scale(mu)
        fast = {}
        entering = Counter()
        for T,L in parts:
            for i,a in enumerate(L):
                w, = set(faces[frozenset(I)-{a}])-{v}
                new, = set(vertices[w])-set(I)
                entering[new] += 1
                h = dot(rays[v],rays[w])
                t2 = 1-norms[v]*norms[w]/(h*h)
                assert (t2-Q(individual(T,i)**2,SCALE**2)).sign()>=0
                fast[a] = t2
                checked += 1
        A = tuple(sorted(entering.values(),reverse=True))
        assert A in links.partitions(n)
        data[join("vertex_groups",len(parts),links.token(A))] += 1
        for s in range(1,4):
            if max(A)<=s:
                data[name(n,R,s)] += 1
                cdfs[s] += 1
        short = [a for a in I if (fast[a]-Q(1,25)).sign()<0]
        if short:
            a, = short
            assert all(G[a][b]==0 and (fast[b]-Q(81,100)).sign()>0 for b in I if b!=a)
        else:
            s = max(A)
            for j,b in enumerate(order_floor()[:s]+(500,)*(n-s)):
                assert sum((fast[a]-Q(b*b,SCALE**2)).sign()<0 for a in I)<=j
    columns,rows = extension(n)
    assert all(data[x]>=0 for x in columns)
    surplus = {}
    for kind,label,q in rows:
        u = series.value(q,data)
        assert (u==0 if kind=="eq" else u>=0),label
        if label.startswith("ear_lower"):
            surplus[label] = str(u)
    return dict(variables=len(columns),rows=len(rows),speed_order_thousandths=list(order_floor()),
                directed_edges=checked,group_cdf=dict(cdfs),surplus=surplus,faces=len(faces))
