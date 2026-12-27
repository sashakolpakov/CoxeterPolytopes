"""Lower prices for even face volumes from complete flags in one component."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, isqrt, prod

from . import compact_angular_planar as plane
from .compact_angular_planar import am, combine, curv, div, folded, join, series, tm


DESCRIPTION = "research/global_formulation/compact_angular_flag_volume.md"
SUPPLEMENTS = (plane.DESCRIPTION, *plane.SUPPLEMENTS,
               "research/global_formulation/compact_angular_planar.py",
               "research/global_formulation/compact_endpoint_reach.py")
GRID = 10**10


def vectors(T):
    """Lower bounds, in units 1/GRID, on every projected conormal coefficient."""
    r = T[1]
    G = curv.weights(T)
    assert 4 <= r <= 10 and all(3 <= w <= 5 for row in G.values() for w in row.values())
    W = {i: {j: (GRID*tm.groups.core.weight(m))//1 for j,m in row.items()}
         for i,row in G.items()}
    C, g, bits = {0:{}}, {}, {}
    for J in range(1,1<<r):
        bits[J] = tuple(i for i in G if J & (1<<i))
        C[J] = {}
        for i in bits[J]:
            old = C[J ^ (1<<i)]
            z = [sum(w*old[j][k] for j,w in W[i].items() if j in old)//GRID for k in range(r)]
            assert not z[i]
            z[i] = GRID
            h = GRID**2 - sum(z[j]*w for j,w in W[i].items())
            assert h > 0
            C[J][i] = tuple(a*GRID**2//h for a in z)
            g[J,i] = tuple(isqrt((a*GRID)**2//h) for a in z)
    # One independent comparison at the original full component.
    full = (1<<r)-1
    upper = am.cert.data_at(T)[1]
    assert all(g[full,i][j] <= upper[i][j]*GRID for i in G for j in G)
    return g, bits


def monomials(r, a, b, g, bits):
    """Coefficients on one or two wall variables, before averaging over orders."""
    full = (1<<r)-1
    layer = {full:[1]}
    for d in range(1,r+1):
        out = {}
        for J, P in layer.items():
            for i in bits[J]:
                row = g[J,i]
                u, v = row[a], row[b] if a!=b else 0
                if not u and not v:
                    continue
                dest = out.setdefault(J^(1<<i), [0]*(d+1))
                for j,x in enumerate(P):
                    if x:
                        dest[j] += u*x
                        dest[j+1] += v*x
        layer = out
        if d>=4 and not d%2:
            for J, P in layer.items():
                value = P[0 if a==b else d//2]
                if value:
                    yield d, J, value


@lru_cache(None)
def channels(T):
    r, G = T[1], curv.weights(T)
    g,bits = vectors(T)
    destination = {J:folded(curv.split(G,bits.get(J,()))) for J in range(1<<r)
                   if r-J.bit_count()>=4 and (r-J.bit_count())%2==0}
    costs = defaultdict(Counter)
    for a,b in tm.entries(T):
        diagonal = Counter()
        for d,J,x in monomials(r,a,b,g,bits):
            costs[d,destination[J]][a,b] += x
            diagonal[d] += x
        if a==b:
            assert all(diagonal[d]>0 for d in range(4,r+1,2))
    result = []
    for (d,S), values in sorted(costs.items()):
        normal = prod(range(1,d,2))/(2*am.cert.PI1)**(d//2)
        factor = normal/(factorial(d)*GRID**d)
        result.append((d, S, {power(T,a,b,d//2): x*factor for (a,b),x in values.items()}))
    return tuple(result)


def power(T,i,j,k):
    if k==1:
        return tm.moment(T,i,j)
    return join("flag_power",T,i,j,k)


def extension(n):
    assert n in (8,9,10)
    variables, rows = [], []
    budget, charge = defaultdict(Counter), defaultdict(Counter)
    for d in range(4,n+1,2):
        for S in series.indices(n-d):
            for kind,U in plane.targets(folded(S)):
                budget[d,kind,U][join("div_volume",d,*S)] += 1
    types,mass = tm.census(n)
    for T in types:
        r = T[1]
        if r < 4:
            continue
        C = am.cert.Cpair(T)[0]
        for i,j in tm.entries(T):
            denom = C[i][i] if i==j else 2*(am.cert.root(C[i][i]*C[j][j])+C[i][j])
            limit = am.cert.ceil(1/denom)
            assert 0 < limit <= 1
            for k in range(2,r//2+1):
                name = power(T,i,j,k)
                variables.append(name)
                f = {name:1}
                h = {power(T,i,j,k-1):1}
                m = mass[T] if k==2 else {power(T,i,j,k-2):1}
                rows.append(("ge",join(name,"cap"),combine((limit,h),(-1,f))))
                for a in (1,2,4,8,32,128,1024):
                    t = limit/a
                    rows.append(("ge",join(name,"lower",a),
                                 combine((1,f),(-2*t,h),(t*t,m))))
                if i!=j:
                    rows.append(("ge",join(name,"pair"),
                                 {power(T,i,i,k):1,power(T,j,j,k):1,name:-2}))
        for d,D,prices in channels(T):
            for kind,U in plane.targets(D):
                if kind=="marks" or n-r<=1:
                    charge[d,kind,U].update(prices)
    assert charge.keys() <= budget.keys()
    for key, costs in sorted(charge.items()):
        d,kind,U = key
        rows.append(("ge",join("flag_volume",d,kind,*U),combine((1,budget[key]),(-1,costs))))
    return variables,rows


def check_rank_four(T):
    """Compare the subset table with direct inversion and all ordered flags."""
    assert T[1] == 4
    graph = curv.weights(T)
    g, bits = vectors(T)
    for J, ids in bits.items():
        # Independently invert the Gram with lower rational bond weights.
        m = len(ids)
        A = [[Q(1) if i==j else -tm.groups.core.weight(graph[i].get(j,2))
              for j in ids]+[Q(i==j) for j in ids] for i in ids]
        for i in range(m):
            pivot = A[i][i]
            assert pivot>0
            A[i] = [a/pivot for a in A[i]]
            for j in range(m):
                if i!=j:
                    c = A[j][i]
                    A[j] = [a-c*b for a,b in zip(A[j],A[i],strict=True)]
        for a,i in enumerate(ids):
            for b,j in enumerate(ids):
                assert A[a][m+b]>=0 and g[J,i][j]**2*A[a][m+a]<=GRID**2*A[a][m+b]**2
    polynomial = Counter()
    for order in permutations(range(4)):
        J = 15
        terms = {():1}
        for i in order:
            nxt = Counter()
            for ex, c in terms.items():
                for j,v in enumerate(g[J,i]):
                    if v:
                        nxt[tuple(sorted(ex+(j,)))] += c*v
            terms = nxt
            J ^= 1<<i
        polynomial.update(terms)
    (d,S,prices), = channels(T)
    assert d==4 and not S
    unit = 3/((2*am.cert.PI1)**2 * 24 * GRID**4)
    for i,j in tm.entries(T):
        assert prices.get(power(T,i,j,2),0) == polynomial[i,i,j,j]*unit


def control(fixture):
    """Actual heights at two centres and actual even face volumes in H8."""
    n = 8
    checked = [T for T in tm.census(n)[0] if T[1]==4]
    for T in checked:
        check_rank_four(T)
    F,_,dot,walls,G,vertices,rays,norms,actual = fixture.example()
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    parts = {I:am.match_components(I,G,tm.census(n)[0]) for I in faces}
    base,volumes = Counter(),Counter()
    for I,L in parts.items():
        A = tuple(sorted(T for T,_ in L))
        for (s,U), a in series.direct_angles(A).items():
            d = n-s
            if d>=4 and not d%2:
                volumes[join("div_volume",d,*U)] += (-1)**(n-len(I)+d//2)*a
        if len(I)==n:
            for T in A:
                base[join("face_single",n,T)] += 1
    assert min(volumes.values()) >= 0
    columns,rows = extension(n)
    centre = next(z for k,z,*_ in actual.values() if k==0)
    other = [x+y for x,y in zip(centre,rays[0],strict=True)]
    assert any(x*other[0]!=y*centre[0] for x,y in zip(centre,other,strict=True))
    observed = Counter()
    for z in (centre,other):
        f = [-dot(z,w) for w in walls]
        assert dot(z,z).sign()<0 and all(x.sign()>0 for x in f)
        data = defaultdict(lambda:F(0))
        data.update({s:F(x) for s,x in (base+volumes).items()})
        for I,p,norm in zip(vertices,rays,norms,strict=True):
            h = -dot(z,p)
            assert h.sign()>0
            for T,L in parts[tuple(sorted(I))]:
                if T[1]<4:
                    continue
                observed[join(T)] += 1
                for i,j in tm.entries(T):
                    a = norm*f[L[i]]*f[L[j]]/(2*h*h)
                    v = F(1)
                    for k in range(1,T[1]//2+1):
                        v *= a
                        data[power(T,i,j,k)] += v
        assert all(data[key].sign()>=0 for key in columns)
        for kind,label,row in rows:
            assert kind=="ge" and am.element_value(row,data,F).sign()>=0,label
    return dict(variables=len(columns),rows=len(rows),centres=2,actual_volumes=True,
                observed_across_centres=dict(observed),rank_four=[join(T) for T in checked],
                volume_rows=sum(label.startswith("flag_volume_") for _,label,_ in rows))
