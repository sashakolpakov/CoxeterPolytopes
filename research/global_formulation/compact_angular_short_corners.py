"""Charge short polygons to direction pairs or to a vertex outside a marked set."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys

from . import compact_angular_curvature as curv
from .compact_angular_model import join

ROOT = Path(__file__).resolve().parents[2]
DESCRIPTION = "research/global_formulation/compact_angular_short_corners.md"
SUPPLEMENTS = ("research/global_formulation/compact_angular_curvature.py",
    "research/global_formulation/compact_angular_model.py","research/global_formulation/data.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/compact_angular_diameter_edges.md",
    "research/global_formulation/compact_angular_squares.md",
    "research/global_formulation/compact_angular_gale.md",
    "research/global_formulation/compact_angular_sperner.md")


def targets(n):
    letters = {8:"BDE",9:"BDE",10:"D"}[n]
    return {t for t in curv.schema(n) if t[0] in letters and t[1]==n-1}


def marked(n):
    """A single component contains a full distinguished rank-(n-1) edge."""
    wanted = targets(n)
    for T in curv.schema(n):
        if T[1]<n-1:
            continue
        m = T[1]
        graph = curv.weights(T)
        pieces = Counter()
        for I in combinations(range(m),n-1):
            pieces.update(c for c in curv.split(graph,I) if c in wanted)
        if pieces:
            assert all(x in (3,4) for row in graph.values() for x in row.values())
            yield T,sum(pieces.values())


def vertex(n,T):
    G = curv.weights(T)
    assert n-T[1] in (0,1)
    if T[1]<n:
        G[n-1] = {}
    return G


def replace(G,i,a):
    """Apply every prescribed new bond in the retained labeling."""
    H = {j:{k:v for k,v in row.items() if k!=i} for j,row in G.items() if j!=i}
    H[i] = {}
    for j,label in enumerate(a):
        if i!=j and label!=2:
            H[i][j] = H[j][i] = label
    return H


def qualifies(G,allowed):
    # A finite forest component of rank >= n-1 exhausts the mark.
    left = set(G)
    while left:
        path = [left.pop()]
        for i in path:
            for j in G[i]:
                if j in left:
                    left.remove(j)
                    path.append(j)
        if sum(len(G[j]) for j in path)!=2*(len(path)-1):
            return False
        if len(path)>=len(G)-1:
            return curv.lookup(len(G)).get(curv.tree(G,set(path))) in allowed
    return False


def attachments(G,i,allowed):
    """A spherical attaching node has degree at most three."""
    rest = sorted(set(G)-{i})
    for k in range(4):
        for J in combinations(rest,k):
            for labels in product((3,4),repeat=k):
                if labels.count(4)>1:
                    continue
                a = [2]*len(G)
                for j,m in zip(J,labels):
                    a[j]=m
                if qualifies(replace(G,i,a),allowed):
                    yield tuple(a)


def masked(G,i,j,a,b,m,allowed):
    # Both new labels occur in the vertex diagonally across the polygon.
    h = list(b)
    h[i] = m
    return qualifies(replace(replace(G,i,a),j,h),allowed)


def computation(n,T,allowed,fixture):
    F = fixture.field(2)
    s = F(0,Q(1,2))
    cosine = {2:F(0),3:F(Q(1,2)),4:s}
    G = vertex(n,T)
    N = range(n)
    gram = [[F(int(i==j))-cosine[G[i].get(j,2)] for j in N] for i in N]
    C = fixture.inverse(gram,F)
    assert all(z.sign()>=0 for row in C for z in row)
    choices = [tuple(attachments(G,i,allowed)) for i in N]
    assert all(tuple(G[i].get(j,2) for j in N) in choices[i] for i in N)
    stats = Counter()
    stats["attachments"] = sum(map(len,choices))
    def dot(x,y):
        return sum((a*b for a,b in zip(x,y) if a.sign() and b.sign()),F(0))

    @lru_cache(None)
    def fixed(a):
        u = tuple(cosine[x] for x in a)
        w = tuple(dot(row,u) for row in C)
        return u,w,dot(u,w)-1

    @lru_cache(None)
    def simple(a):
        return 4 not in a and all(4 not in row.values() for row in G.values())

    @lru_cache(None)
    def passes(a):
        if simple(a):
            return False
        u,w,p = fixed(a)
        if p.sign()<=0:
            return False
        # Schur complement after one or two more original walls are removed.
        # An equality anywhere already contradicts compactness.
        for j in N:
            d = p*C[j][j]-w[j]*w[j]
            if not d.sign():
                return False
            if d.sign()<0:
                continue
            for k in range(j):
                if d*C[k][k]-p*C[j][k]*C[j][k]==w[k]*(C[j][j]*w[k]-2*C[j][k]*w[j]):
                    return False
        return True

    @lru_cache(None)
    def options(i,j,a):
        """Exact small contacts, enclosures of 5 and 6, then an unbounded range."""
        out = []
        for m in (2,3,4):
            labels = list(a)
            labels[i] = m
            labels = tuple(labels)
            if not passes(labels):
                continue
            u,w,p = fixed(labels)
            if (p*C[j][j]-w[j]*w[j]).sign()>0:
                out.append((u,w,p,True,True))
        u,w,p = fixed(a)
        def lower(x):
            b = F(x)
            v = tuple(b if h==i else u[h] for h in N)
            z = tuple(w[h]+b*C[h][i] for h in N)
            cost = dot(v,z)-1
            return v,z,cost,(cost*C[j][j]-z[j]*z[j]).sign()
        for lo,hi in ((Q(809,1000),Q(81,100)),(Q(866,1000),Q(867,1000)),(Q(7,8),Q(1))):
            v,z,cost,sign = lower(lo)
            if sign>=0 and cost.sign()>0:
                break
            if lower(hi)[-1]>0:
                break
        else:
            v,z,cost,sign = lower(Q(1))
        out.append((v,z,cost,sign>=0 and cost.sign()>0,False))
        return out

    def triangle(i,j,a,b):
        if any(a[k]!=b[k] for k in N if k not in (i,j)):
            return False
        c = tuple(b[k] if k==i else a[k] for k in N)
        return passes(c)

    def square(i,j,a,b):
        bonds = [m for m in (4,3,2) if masked(G,i,j,a,b,m,allowed)]
        if not bonds:
            return False
        for u,w,p,ok,left_fixed in options(i,j,a):
            for v,z,r,good,right_fixed in options(j,i,b):
                stats["comparisons"]+=1
                if not (ok and good):
                    stats["unpriced_interval"]+=1
                    return True
                c = dot(u,z)
                assert c==dot(v,w) and c.sign()>=0
                if left_fixed and right_fixed:
                    if any(p*r==(c+cosine[m])*(c+cosine[m]) for m in bonds):
                        return True
                    continue
                upper = c+cosine[max(bonds)]
                if (p*r-upper*upper).sign()<=0:
                    return True
        return False

    pair_prices = {}
    surviving = {3:[],4:[]}
    for i,j in combinations(N,2):
        partners = list(product(choices[i],choices[j]))
        stats["pairs"] += len(partners)
        tri = any(triangle(i,j,a,b) for a,b in partners)
        quad = any(square(i,j,a,b) for a,b in partners)
        stats["triangle"] += int(tri)
        stats["quadrilateral"] += int(quad)
        if tri:
            surviving[3].append((i,j))
        if quad:
            surviving[4].append((i,j))
        price = 8 if tri else 3 if quad else 0
        if price:
            pair_prices[join(i,j)] = price
    return dict(price=sum(pair_prices.values()),pairs=pair_prices,statistics=dict(stats),
                surviving=surviving)


@lru_cache(None)
def prices(n):
    sys.path.insert(0,str(ROOT/"scripts"))
    import check_compact_wall_example as fixture
    allowed = dict(marked(n))
    assert allowed
    return {T:computation(n,T,allowed,fixture) for T in allowed}


def outside(n):
    return 12*(comb(n,2)+(1 if n==10 else 12))


def rows(n):
    assert n in (8,9,10)
    N = comb(n,2)
    a = prices(n)
    vals = {join("face_single",n,T):outside(n)-data["price"] for T,data in a.items()}
    yield "ge", join("short_marked",n), {
        **{k:-x for k,x in vals.items()},join("face_units",n):12*N+outside(n),join("face_units",n-2):-60}


def control(fixture):
    from .compact_angular_model import match_components,scope
    _,_,_,_,G,vertices,*_ = fixture.example()
    types = sorted(set(t for group in scope(8,False).values() for t in group))
    data = Counter()
    by_vertex = {}
    for v in vertices:
        here = [T for T,_ in match_components(v,G,types)]
        data.update(join("face_single",8,T) for T in here)
        by_vertex[v] = any(T in dict(marked(8)) for T in here)
    polygons = Counter(S for v in vertices for S in combinations(sorted(v),6))
    data["face_units_8"] = len(vertices)
    data["face_units_6"] = len(polygons)
    assert sum(polygons.values())==28*len(vertices)
    tests = list(rows(8))
    assert all(sum(data[k]*v for k,v in row.items())>=0 for _,_,row in tests)
    checks = {}
    for n in (8,9,10):
        checks[str(n)] = {join(T):dict(a,edges=dict(marked(n))[T]) for T,a in prices(n).items()}
        if n>8:
            assert all(m==1 for T,m in marked(n))
    return dict(rows=len(tests),variables=0,h8_polygons=len(polygons),
                h8_marked=sum(by_vertex.values()),calculations=checks)
