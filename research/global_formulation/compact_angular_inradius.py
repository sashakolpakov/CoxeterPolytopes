"""Incenter floors and common second moments for unordered pairs of types."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb

from . import compact_angular_transport_pairs as pairs
from . import compact_angular_flag_volume as flags
from . import compact_incenter_example
from .compact_angular_flag_volume import am, combine, div, join, series, tm

DESCRIPTION = "research/global_formulation/compact_inradius_moments.md"
SUPPLEMENTS = ("research/global_formulation/compact_incenter_example.py",
               "research/global_formulation/compact_angular_transport_pairs.py",
               "research/global_formulation/compact_angular_flag_volume.py",
               "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
               flags.DESCRIPTION, pairs.DESCRIPTION,
               "research/global_formulation/compact_endpoint_reach.md",
               "research/global_formulation/compact_angular_omitted.md",
               "research/global_formulation/compact_angular_areas.md")
RHO = Q(1,232)


@lru_cache(None)
def price(T):
    # Inverse Gram lower bounds use positive entries, with both off-diagonal orders.
    return max(T[1]**2, 10 if T == am.BIG else sum(tm.energy(T).values()))


def balanced(n,c):
    if not c:
        assert not n
        return 0
    assert n >= c
    r,k = divmod(n,c)
    return (c-k)*r*r + k*(r+1)**2


def ball(m,w):
    assert m%2 == 0 and m >= 2
    return Q(comb(m,m//2), 2**m * (w+1)*w**(m//2-1))


def column(*name):
    return {join(*name):1}


def second(T,D):
    return join("inball_second",*sorted((T,D)))


def extension(n):
    assert n in (8,9,10)
    variables, rows = [], []
    types, mass = tm.census(n)
    classes = am.scope(n,False)

    def add(label,*terms,kind="ge"):
        q = combine(*terms)
        assert q
        rows.append((kind,"inball_"+label,q))

    def square(tag,M,P,Z):
        for j,t in enumerate(tm.TANGENTS):
            add(join("square",tag,j),(1,Z),(-2*t,P),(t*t,M))

    def sandwich(tag,A,R,P,Z,rate,factor):
        add(join("lower",tag),(1,R),(-rate,Z))
        add(join("upper",tag),(1,A),(-rate,P),(-factor,R),(factor*rate,Z))

    add("ordinary",(1,column("slack")),(-1-n*RHO,column(tm.THETA)))
    add("total",(1,column("total")),(-1-n*RHO,column("slack")))
    for c,F in classes.items():
        total = column("population",c)
        ordinary = combine((1,total),*((-1,column("energy",c,T)) for T in F))
        add(join("class",c),(1,total),(-1-RHO*balanced(n,c),ordinary))
        for T in F:
            rest = [D for D in F if am.types_together(n,c,T,D)]
            copies, energy = column("copies",c,T), column("energy",c,T)
            ordinary = combine((1,copies),(-1,energy),*((-1,column("charge",c,D,T)) for D in rest))
            tag = join(c,T)
            add(join("class_count",tag),(1,copies),
                (-1-RHO*(price(T)+balanced(n-T[1],c-1)),ordinary))
            add(join("class_energy",tag),(1,energy),(-RHO*price(T),ordinary))
            if T != am.BIG:
                for i,j in tm.entries(T):
                    add(join("class_wall",tag,i,j),(1,column("wall",c,T,i,j)),(-RHO,ordinary))
            for D in rest:
                ordinary_pair = column("ordinary_pair",c,*sorted((T,D)))
                add(join("charge",c,T,D),(1,column("charge",c,T,D)),(-RHO*price(T),ordinary_pair))
                if T <= D:
                    b = price(T)+price(D)+balanced(n-T[1]-D[1],c-2)
                    add(join("class_pair",c,T,D),(1,column("pair",c,T,D)),(-1-RHO*b,ordinary_pair))

    for T in types:
        r = T[1]
        F = [c for c,U in classes.items() if T in U]
        P, Z = mass[T], column(pairs.empty(T))
        M = combine(*((1,column("copies",c,T)) for c in F))
        b = 1+RHO*(price(T)+n-r)
        square(join(T),M,P,Z)
        add(join("cap",T),(1,P),(-b,Z))
        A = combine(*((1,column("energy",c,T)) for c in F))
        sandwich(join("energy",T),A,column(pairs.active(T)),P,Z,RHO*price(T),b)
        if T != am.BIG:
            for i,j in tm.entries(T):
                wall = combine(*((1,column("wall",c,T,i,j)) for c in F))
                sandwich(join("wall",T,i,j),wall,column(tm.moment(T,i,j)),P,Z,RHO,b)
                for a in range(2,r//2+1):
                    f = column(flags.power(T,i,j,a))
                    for k,t in enumerate((Q(1,8),Q(1,2),Q(1))):
                        add(join("power",T,i,j,a,k),(1,f),(-RHO**a*a*t**(a-1),Z),
                            (RHO**a*(a-1)*t**a,P))
        if r == n:
            continue
        others = pairs.partners(n,T)
        add(join("rank",T),(r-n,Z),*((D[1],column(second(T,D))) for D in others),kind="eq")
        add(join("unmarked",T),(-RHO*(n-r),Z),*((1,column(pairs.pair(D,T))) for D in others))
        for D in others:
            if T > D:
                continue
            variables.append(second(T,D))
            occupied = r+D[1]
            levels = [c for c,U in classes.items() if T in U and D in U and am.types_together(n,c,T,D)]
            M2 = combine(*((1,column("pair",c,T,D)) for c in levels))
            P2, Z2 = pairs.ordinary(n,T,D), column(second(T,D))
            factor = 1+RHO*(price(T)+price(D)+n-occupied)
            square(join(T,D),M2,P2,Z2)
            add(join("pair_cap",T,D),(1,P2),(-1,column(pairs.pair(T,D))),
                (-1,column(pairs.pair(D,T))),(-1-RHO*(n-occupied),Z2))
            for X,Y in (((T,D),(D,T)) if T != D else ((T,D),)):
                A = combine(*((1,column("charge",c,X,Y)) for c in levels))
                sandwich(join("pair",X,Y),A,column(pairs.pair(X,Y)),P2,Z2,RHO*price(X),factor)

    counts = series.transfers(n,False)
    for m in range(2,n+1,2):
        r = n-m
        w = 232+r
        copies = (n+r)//r if r else 1
        for S in series.indices(r):
            add(join("face",m,*S),(1,column("div_volume",m,*S)),
                (-ball(m,max(400,(2*r+5)**2)),counts[r,S,m]))
        for kind,scale in (("volume",1),("energy",Q(w,w+1))):
            add(join("sum",kind,m),(-scale*copies*ball(m,w),column("face_units",0)),
                *((1,column("div_"+kind,m,*S)) for S in series.indices(r)))
    return variables, rows


def control(fixture):
    sample = fixture.example()
    F,_,dot,walls,G,vertices,rays,norms,_ = sample
    z, stats = compact_incenter_example.center(sample)
    delta = -dot(z,z)
    f = [-dot(z,w) for w in walls]
    assert all((x*x/2-RHO*delta).sign() >= 0 for x in f)
    n = 8
    types = tm.census(n)[0]
    data = defaultdict(lambda:F(0))
    for I,p,norm in zip(vertices,rays,norms,strict=True):
        parts = am.match_components(I,G,types)
        c = len(parts)
        h = -dot(z,p)
        assert h.sign() > 0
        H2 = h*h/norm
        u = delta/H2
        data["total"] += H2
        data["slack"] += delta
        data[tm.THETA] += u*delta
        data[join("population",c)] += H2
        total = delta
        for a,(T,L) in enumerate(parts):
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
            e = sum((f[i]*f[j]*C[x][y] for x,i in enumerate(L) for y,j in enumerate(L)),F(0))/2
            total += e
            data[join("energy",c,T)] += e
            data[join("copies",c,T)] += H2
            data[pairs.active(T)] += u*e
            data[pairs.empty(T)] += u*delta
            data[join("face_single",n,T)] += delta
            if T != am.BIG:
                for i,j in tm.entries(T):
                    product = f[L[i]]*f[L[j]]/2
                    data[join("wall",c,T,i,j)] += product
                    v = delta
                    for k in range(1,max(1,T[1]//2)+1):
                        v *= product/H2
                        data[flags.power(T,i,j,k)] += v
            for b,(D,_) in enumerate(parts):
                if a==b:
                    continue
                data[join("charge",c,T,D)] += e
                data[pairs.pair(T,D)] += u*e
                if T <= D:
                    data[join("pair",c,T,D)] += H2
                    data[join("ordinary_pair",c,T,D)] += delta
                    data[join("face_twice",n,T,D)] += delta
                    data[second(T,D)] += u*delta
        assert total == H2
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    volume, census = Counter(), Counter()
    for I in faces:
        A = tuple(sorted(T for T,_ in am.match_components(I,G,types)))
        r,S = len(I),series.monomial(A)
        census[n-r,S] += 1
        if r < n:
            for mu in series.subset_counts(S):
                data[series.column(r,mu)] += delta/series.scale(mu)
        for (s,U),x in series.direct_angles(A).items():
            if (n-s)%2 == 0:
                volume[n-s,U] += (-1)**(n-r+(n-s)//2)*x
    for m,r,S,tag,signed in div.volume_table(n):
        V = volume[m,S]
        E = min(V/u**2+div.excess(m,u)*census[m,S] for u in div.RADII)
        data[join("div_volume",tag)] = delta*V
        data[join("div_energy",tag)] = delta*E
    cols,rows = extension(n)
    assert all(data[x].sign() >= 0 for x in cols)
    for kind,label,q in rows:
        v = am.element_value(q,data,F)
        assert (v.sign() == 0 if kind=="eq" else v.sign()>=0),label
    return dict(rows=len(rows),variables=len(cols),vertices=len(vertices),faces=len(faces),
                center=stats,energy="divergence auxiliary upper assignment")
