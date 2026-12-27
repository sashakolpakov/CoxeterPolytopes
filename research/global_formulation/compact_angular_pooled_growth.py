"""Uniform comparisons for the unbounded surplus bins, with no new columns."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, ceil
from pathlib import Path
import json

from . import compact_angular_gale_stars as stars
from . import compact_angular_near_walls as near
from .compact_angular_near_walls import count, combine, join, class_key

ROOT = Path(__file__).resolve().parents[2]
DESCRIPTION = "research/global_formulation/compact_angular_pooled_growth.md"
PROBES = {
    9: ("tube1lp/edgecount1", ("positive", "ray")),
    10: ("ball1lp/diamprice1", ("face_units_0", "face_single_9_D9")),
}
SAVED = {n: f"results/compact_distance_20261223/n{n}/{name}/points.json"
         for n,(name,_) in PROBES.items()}
SUPPLEMENTS = tuple(sorted({
    stars.DESCRIPTION, *stars.SUPPLEMENTS, near.DESCRIPTION, *near.SUPPLEMENTS,
    "research/global_formulation/compact_angular_gale_stars.py",
    "research/global_formulation/compact_angular_near_walls.py",
    "research/global_formulation/compact_angular_retained_polar.md",
    "research/global_formulation/compact_angular_graded_growth.md",
    *SAVED.values(),
}))
C = {8:78, 9:118, 10:176}


def integral(k):
    a = Q(22, 7) if k % 2 == 0 else Q(2)
    for i in range(2+k%2, k+1, 2):
        a *= Q(i-1,i)
    return a


def cap_degree(d):
    q = d-1
    # The cap-area bound is strict, even when the upper estimate is integral.
    return ceil(q*(q-1)*2**(q-1)*integral(q-2))-1


@lru_cache(None)
def harmonic(q, s=Q(3,4), target=None):
    """Return (upper count, polynomial degree parameter, positive weight)."""
    assert q >= 3
    p, h, a, b = [Q(1)], [], [], []
    proved = []
    for k in range(18):
        h.append(comb(q+k-1,k) - (comb(q+k-3,k-2) if k >= 2 else 0))
        if target is None and proved and sum(h) >= min(proved)[0]:
            break
        a.append(Q(q+k-2,q+2*k-2))
        b.append(1-a[k])
        kernel = sum(x*y for x,y in zip(p,h,strict=True))
        p.append((s*p[k]-b[k]*p[max(0,k-1)])/a[k])
        if p[k+1] >= 0 or kernel <= 0 or target is not None and target != k:
            continue
        c = -p[k+1]/kernel
        coeff = [Q(0)]*(k+2)
        coeff[k] = 1/a[k]
        for r in range(k,0,-1):
            down = b[r+1]*coeff[r+1] if r < k else Q(0)
            coeff[r-1] = (c*h[r]+s*coeff[r]-down)/a[r-1]
        if min(coeff[:k+1]) < 0:
            continue
        assert b[1]*coeff[1]-s*coeff[0] == c and coeff[k] > 0
        assert (1-s)*sum(coeff) == 1+c*sum(h)
        proved.append((sum(h)+int(1/c), k, c, p[k]/(-p[k+1])))
    assert proved, (q,s)
    return min(proved)


def degree(d):
    assert 4 <= d <= 10
    return min(cap_degree(d),harmonic(d-1)[0])


def growth(d,j):
    return min(Q(degree(d)+j,j), Q(degree(d-j+1)+j))


DOT = {1:Q(3,4),2:Q(11,16),3:Q(8,13),4:Q(3,5)}


def chamber_limit(n,j):
    return j+harmonic(n-j,DOT[j])[0]


def check_graded(fixture):
    """Check the finite root calculations by inversion and all site identifications."""
    table = {(9,1):(3301,Q(33,184)), (10,1):(9706,Q(1449360,965415)),
             (9,2):(649,Q(-1278576,10911681)), (10,2):(1460,Q(7597440,15091560)),
             (9,3):(171,Q(728,21161)), (10,3):(347,Q(19136,30959)),
             (10,4):(153,Q(-63,489))}
    cert = {}
    for (n,j),(bound,ratio) in table.items():
        k = {1:5,2:4,3:3,4:3}[j]
        result = harmonic(n-j,DOT[j],k)
        assert result[0] == bound and result[3] == ratio, (n,j,result)
        assert chamber_limit(n,j) <= bound+j
        cert[f"{n}_{j}"] = dict(table=result,coefficient=chamber_limit(n,j))

    field = fixture.field(5)
    # On a tree this matrix is diagonally similar to the symmetric Gram.
    # Inverse diagonals and products of opposite entries are invariant.
    square = {3:field(Q(1,4)), 4:field(Q(1,2)), 5:field(Q(3,8),Q(1,8))}

    def invert(labels):
        G = [[field(int(i==k)) for k in range(len(labels))] for i in range(len(labels))]
        for i,row in enumerate(labels):
            for k in range(i+1,len(labels)):
                if row[k]:
                    G[i][k],G[k][i] = -square[row[k]],field(-1)
        return fixture.inverse(G,field)

    def correlation(C,i,k):
        return C[i][k]*C[k][i]/(C[i][i]*C[k][k])

    groups = defaultdict(list)
    stats = Counter()
    for path,height in (("33",142),("43",194),("53",296),("333",130),
                        ("D4",174),("433",174),("343",242),("533",510),
                        ("3333",123),("4333",162),("D5",162)):
        if path.startswith("D"):
            r = int(path[1])
            edges = [(i,i+1,3) for i in range(r-2)]+[(r-3,r-1,3)]
        else:
            r = len(path)+1
            edges = [(i,i+1,int(x)) for i,x in enumerate(path)]
        labels = [[0]*r for _ in range(r)]
        for a,b,m in edges:
            labels[a][b] = labels[b][a] = m
        S = invert(labels)
        U, j = Q(height,100), r-1
        leaves = [i for i,row in enumerate(labels) if row.count(0)==r-1]
        lam = Q(9,10) if j==4 else Q(4,5)
        assert 1 <= DOT[j]*(1+lam**2)
        assert (lam*U)**2 <= DOT[j]**2*(1+lam**2)*(1+U**2)
        for i in leaves:
            assert any((correlation(S,i,k)-((U**2-1)/(U**2+1))**2).sign() <= 0
                       for k in leaves if k!=i), (path,i)
            stats["leaves"] += 1
            for order in permutations(t for t in range(r) if t!=i):
                B = tuple(tuple(labels[a][b] for b in order) for a in order)
                site, = (k for k,a in enumerate(order) if labels[i][a])
                groups[B].append((site,U,S[i][i]-1))
    for B,choices in groups.items():
        C = invert(B)
        for a,U,x in choices:
            for b,V,y in choices:
                # UV <= sqrt(A) + sqrt(W), tested without rounding.
                A = x*y*correlation(C,a,b)
                W = DOT[len(B)]**2*(1+U**2)*(1+V**2)
                rest = (U*V)**2-A-W
                assert A.sign() >= 0 and W>0
                assert rest.sign() <= 0 or (rest*rest-4*W*A).sign()<=0, (B,a,b,U,V)
                stats["compatible_pairs"] += 1
    return dict(codes=cert,tests=dict(stats))


def differences(d, vector):
    h = [sum((-1)**(k-j)*comb(k,j)*vector[k] for k in range(j,d+1))
         for j in range(d+1)]
    assert h == h[::-1] and h[0] == 1 and sum(h) == vector[0]
    return [h[j]-(h[j-1] if j else 0) for j in range(d//2+1)]


def terms(n, m, d):
    """Sum over the pooled d-faces of a fixed m-face with its single weight."""
    def key(i):
        return class_key(n,m,d,d,i)

    def flag(j):
        # F_j=f_{d-j}=sum_k C(k,d-j) h_k.
        return {key(r):sum(comb(k,d-j) for k in range(r,d-r+1))
                for r in range(d//2+1) if r <= j}

    D = degree(d)
    for j in range(1,d//2):
        limit = growth(d,j)
        if m == d == n and n in (9,10):
            limit = min(limit,Q(chamber_limit(n,j)))
        yield join("pooled_growth",m,d,j), {key(j): limit.numerator, key(j+1): -limit.denominator}
    for j in range(1,d):
        row = combine((D-j+1,flag(j)), (-j,flag(j+1)))
        if any(c < 0 for c in row.values()):
            yield join("pooled_flags",m,d,j), row


def rows(n):
    assert n in (8,9,10)
    for d in range(4,n+1):
        for m in range(d,n+1):
            for label,row in terms(n,m,d):
                yield "ge", label, row
        if d not in C:
            continue
        # Reserve the whole height excess for the union of pooled
        # classes. The weights of all supports for each face sum to W_X.
        units, facets = count(n,d,d), count(n,d,d-1)
        heights = {k:(n-d+1)*a for k,a in count(n,d-1,d-1).items()}
        extra = combine((1,heights),(-1,facets))
        pool = {class_key(n,m,d,d,0):1 for m in range(d,n+1)}
        sizes = dict.fromkeys(pool,d+1)
        sizes.update({class_key(n,m,d,d,1):1 for m in range(d,n+1)})
        for i,rho in enumerate((Q(1),Q(7,8),Q(3,4),Q(1,2),Q(1,4))):
            a,b = (d+1)*rho**(d-1), (d-1)*rho**(d+1)
            yield "ge", join("facet_cap_all",d,i), combine(
                (2*C[d],units),(-a,facets),(b,heights))
            yield "ge", join("facet_cap_pooled",d,i), combine(
                (2*C[d],pool),(b-a,sizes),(b,extra))


def subsets(S):
    for size in range(len(S)+1):
        for subset in combinations(S,size):
            yield frozenset(subset)


def example(vertices, n):
    faces = {J for v in vertices for J in subsets(v)}
    f = defaultdict(Counter)
    for R in faces:
        for J in subsets(R):
            f[J][n-len(R)] += 1
    stats = Counter()
    for J,v in f.items():
        d = n-len(J)
        if d < 4:
            continue
        g = differences(d,v)
        b = v[d-1]-d
        assert g[1] == b-1
        assert all(g[j+1] <= growth(d,j)*g[j] for j in range(1,d//2))
        assert all(j*v[d-j-1] <= (degree(d)-j+1)*v[d-j] for j in range(1,d))
        stats["faces"] += 1
        stats["pooled"] += int(b >= d)
        for K in subsets(J):
            m = n-len(K)
            point = {class_key(n,m,d,d,j):x for j,x in enumerate(g)}
            for _,row in terms(n,m,d):
                assert sum(a*point[name] for name,a in row.items()) >= 0
                stats["support_tests"] += 1
    return dict(stats)


def control(fixture):
    D = [degree(d) for d in range(4,11)]
    assert [cap_degree(d) for d in range(4,11)] == [47,150,426,1131,2867,7039,16852]
    bounds = {str(d):harmonic(d-1) for d in range(4,11)}
    assert all(C[d]**2 >= (d-1)**2*2**(d-1)*integral(d-2)**2 for d in C)
    sample = fixture.example()
    field,_,dot,walls,gram,vertices,*_ = sample
    eight = example(vertices,8)
    six = example(stars.p6_vertices(fixture.field),6)
    # The 8-chamber has only 11 facets, thus none of its d-faces has
    # surplus d or more when d >= 4. Compute all heights on its 11 facets.
    z,_ = near.compact_incenter_example.center(sample)
    delta = -dot(z,z)
    f = [-dot(z,w) for w in walls]
    assert len(walls) == 11 and all(gram[i][i] == field(2) for i in range(11))
    assert not eight.get("pooled",0)
    point = defaultdict(lambda:field(0))
    point["face_units_0"] = delta
    point["face_units_1"] = len(walls)*delta
    point["walks_7_face_7"] = sum((x*x/gram[i][i] for i,x in enumerate(f)),field(0))
    assert sum((x*point[k] for k,x in count(8,7,7).items()),field(0)) == 11*delta+point["walks_7_face_7"]
    tests = list(rows(8))
    for _,_,row in tests:
        assert sum((point[k]*x for k,x in row.items()),field(0)).sign() >= 0
    diagnostics = {}
    for n,(_,keys) in PROBES.items():
        old = json.loads((ROOT/SAVED[n]).read_bytes())
        for name in keys:
            p = old[name]
            # Ordinary pooled g coordinates only. Zeros use the sparse
            # original count projection, never missing height information.
            values = {tag:sum(Q(p.get(k,0))*x for k,x in row.items())
                      for d in range(4,n+1) for tag,row in terms(n,n,d)}
            diagnostics[f"{n}_{name}"] = {tag:x for tag,x in values.items() if x<0}
    assert diagnostics["9_ray"]["pooled_growth_9_9_3"] < 0
    assert diagnostics["10_face_single_9_D9"]["pooled_growth_10_10_3"] < 0
    return dict(rows=len(tests),variables=0,degree=D,harmonic=bounds,graded=check_graded(fixture),
                h8=eight,p6=six,
                pooled_count_violations=diagnostics,facet_heights=len(f))
