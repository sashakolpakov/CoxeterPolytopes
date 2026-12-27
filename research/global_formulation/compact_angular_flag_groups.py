"""Propagate partitions of the incident edges under restriction to facets."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_angular_polygon_types as poly
from .compact_angular_polygon_types import am, areas, combine, curv, div, join, series
from .compact_angular_face_series import links

DESCRIPTION = "research/global_formulation/compact_angular_flag_groups.md"
SUPPLEMENTS = (poly.DESCRIPTION, *poly.SUPPLEMENTS,
               "research/global_formulation/compact_angular_polygon_types.py",
               "research/global_formulation/compact_angular_surplus.md",
               "research/global_formulation/compact_angular_omitted.md",
               "research/global_formulation/compact_angular_groups.md",
               "research/global_formulation/compact_angular_census.md",
               "research/global_formulation/compact_angular_sizes.py",
               "research/global_formulation/compact_angular_census.py")


def parts(r, U):
    return len(U)+r-series.weight(U)


def heavy(T):
    return T[0] in ("B", "F", "H", "I", "L", "Z")


def near(G):
    ends = {i for i in G if any(a >= 4 for a in G[i].values())}
    return ends | {i for k in ends for i in G[k]}


@lru_cache(None)
def deletion(T):
    G = curv.weights(T)
    assert sum(a >= 4 for x in G.values() for a in x.values()) == 2*heavy(T)
    seen = near(G)
    return tuple((series.monomial(curv.split(G, set(G)-{i})), int(i in seen)) for i in G)


@lru_cache(None)
def incoming(r):
    """All one-node deletions, including repeated factors and implicit singletons."""
    result = defaultdict(list)
    for R in series.indices(r+1):
        count, close = Counter(), Counter()
        if r+1 > series.weight(R):
            count[R] += r+1-series.weight(R)
        for T, m in Counter(R).items():
            rest = list(R)
            rest.remove(T)
            for J, a in deletion(T):
                S = tuple(sorted((*rest, *J)))
                count[S] += m
                close[S] += m*a
        assert sum(count.values()) == r+1
        for S, m in count.items():
            diff = sum(map(heavy, R))-sum(map(heavy, S))
            assert 0 <= m*diff <= close[S] <= m
            result[S].append((R, m, close[S], m*diff))
    assert set(result) == set(series.indices(r))
    return result


@lru_cache(None)
def heavy_pairs(T):
    """Two releases directly bonded or in a connected heavy subset of size <=4."""
    if not heavy(T):
        return ()
    G = curv.weights(T)
    (bond,) = (frozenset((i, j)) for i in G for j, m in G[i].items() if j>i and m>=4)
    layers = {bond}
    for _ in range(2):
        layers |= {J | {w} for J in layers for v in J for w in G[v] if w not in J}
    return tuple((series.monomial(curv.split(G, set(G)-{i,j})), int({i,j} == bond))
                 for i, j in combinations(G, 2) if any({i,j} <= J for J in layers))


def corner_caps(n, counts):
    terms = defaultdict(list)
    for V in series.indices(n):
        for T, m in Counter(V).items():
            rest = list(V)
            rest.remove(T)
            for J, direct in heavy_pairs(T):
                S = tuple(sorted((*rest, *J)))
                terms[S].append((m, m*direct, counts[n,V,0]))
    return terms


def cells(n):
    """Old polygon cells by number of components in the retaining wall set."""
    kinds = defaultdict(set)
    for c, types in am.scope(n, False).items():
        for T in types:
            for i, j in combinations(range(T[1]), 2):
                key = links.kind.category(c, T, i, j)[0]
                kinds[key[0]].add(key)
        for T, W in combinations_with_replacement(types, 2):
            if am.types_together(n, c, T, W):
                for a in am.freq(T):
                    for b in am.freq(W):
                        key = links.kind.outside(c, a, b)
                        kinds[key[0]].add(key)
    assert set(kinds) == set(range(1,n-1))
    return kinds


def vertex(r, S, A):
    return join("fg_part", r, *S, links.token(A))


def tag(kind, r, S):
    return join("fg_"+kind, r, *S)


def block(kind, r, S):
    return {tag(kind,r,S): 1}


def extension(n):
    assert n in (8,9,10)
    counts = series.transfers(n, False)
    caps = corner_caps(n, counts)
    eps, square = areas.area_floor(), Q(1,52)
    variables, rows = [], []
    triangle, quad = defaultdict(list), defaultdict(list)
    local = {label: row for _,label,row in poly.rows(n)}
    for d in range(1,n+1):
        r = n-d
        for S in series.indices(r):
            C = counts[r,S,0]
            inc = incoming(r)[S]

            def add(rel, label, *terms):
                v = combine(*terms)
                assert v
                rows.append((rel, tag(label,r,S), v))

            B = block("near",r,S)
            variables.extend(B)
            if d == 1:
                add("eq", "near_seed", (-1,B), *((a, counts[n,R,0]) for R,_,a,_ in inc))
                continue
            add("eq", "near_sum", (1-d,B), *((m, block("near",r+1,R)) for R,m,_,_ in inc))
            D, W = block("direct",r,S), block("quad",r,S)
            variables.extend(D)
            variables.extend(W)
            P = {A: vertex(r,S,A) for A in links.partitions(d)}
            variables.extend(P.values())
            add("eq", "vertices", (-1,C), (1,dict.fromkeys(P.values(),1)))
            if d >= 3:
                for A in links.partitions(d-1):
                    coeff = {name: links.subsets(L,d-1)[A] for L,name in P.items()}
                    add("eq", "restrict_"+links.token(A), (-1,coeff),
                        *((m,{vertex(r+1,R,A):1}) for R,m,_,_ in inc))
                for kind, f in (("direct",D),("quad",W)):
                    add("eq", kind+"_sum", (2-d,f),
                        *((m, block(kind,r+1,R)) for R,m,_,_ in inc))
            if not r:
                for A, name in P.items():
                    add("eq", "ambient_"+links.token(A), (-1,{name:1}),
                        (1,{join("vertex_groups",c,links.token(A)):1 for c in range(1,n+1)}))

            G = {j:{name:A.count(j) for A,name in P.items()} for j in (2,3,4)}
            tri3 = {name:sum(comb(t,2) for t in A) for A,name in P.items()}
            add("ge", "near_need", (1,B), (-Q(2,3),G[2]), (-Q(3,4),G[3]), (-Q(6,5),G[4]))
            if d >= 3:
                add("ge", "heavy_need", (1,D), (-Q(1,2),G[3]), (-Q(3,5),G[4]),
                    *((Q(2,3)*a, counts[r+1,R,0]) for R,_,_,a in inc))
                if d >= 4:
                    add("ge", "heavy_four", (1,D), (-Q(3,5),G[4]))
                if d >= 8:
                    cross = {name:4*comb(A.count(4),2) for A,name in P.items()}
                    add("ge", "long", (comb(d,2),C), (-1,tri3), (-4,W), (-1,cross))
                continue

            N = counts[r,S,2]
            T = {P[(2,)]:Q(1,3)}
            c = parts(r,S)
            triangle[c].append(P[(2,)])
            quad[c].extend(W)
            add("eq", "direct_seed", (-1,D), *((a,v) for _,a,v in caps[S]))
            add("ge", "heavy_corner", (-1,T), *((b,v) for b,_,v in caps[S]))
            add("ge", "heavy_side", (-1,T), (1,D), *((a,counts[r+1,R,1]) for R,_,a,_ in inc))
            add("ge", "rest", (1,N), (-1,T), (-1,W))
            add("ge", "sizes", (1,C), (-5,N), (2,T), (1,W))
            V = {join("div_volume",2,*S):1}
            add("ge", "area", (1,V), (-Q(1,4),C), (1,N), (-eps-Q(1,4),T), (-square,W))
            for kind, mult in (("path",1), ("price",2)):
                label = join("polytype_"+kind,r,*S)
                if label in local:
                    add("ge", kind, (1,local[label]), (5*mult,N), (-mult,C),
                        (-2*mult,T), (-mult,W))
    for c, items in sorted(cells(n).items()):
        for kind, mass, factor in (("tri",triangle,1), ("quad",quad,4)):
            marginal = {join("ordinary_"+kind,*key):1 for key in sorted(items)}
            row = combine((1,marginal),(-factor,dict.fromkeys(mass[c],1)))
            rows.append(("eq", join("fg_census",kind,c), row))
    return variables, rows


def control(fixture):
    """Evaluate flags using actual entering walls in the compact H8 example."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n,False).values() for T in group})
    faces, when = defaultdict(list), {}
    for v, I in enumerate(vertices):
        for J in series.subset_counts(tuple(sorted(I))):
            faces[frozenset(J)].append(v)
    diagrams = {I:am.match_components(I,G,types) for I in faces}
    close, bonds, info = {}, {}, {}
    for v, I in enumerate(vertices):
        H = frozenset(I)
        for i in H:
            w, = set(faces[H-{i}])-{v}
            h, = set(vertices[w])-H
            when[v,i] = h
        bonds[v] = {frozenset((i,j)) for i,j in combinations(H,2) if (G[i][j]*G[i][j]-2).sign() >= 0}
        ends = {i for pair in bonds[v] for i in pair}
        close[v] = ends | {i for i in H if any(G[i][j] != 0 for j in ends)}
        info[v] = {x:(a,T,k,am.degrees(T)[k]) for a,(T,L) in enumerate(diagrams[H])
                   for k,x in enumerate(L)}
    data, volume, census = Counter(), Counter(), Counter()
    total_flags = 0
    for I, points in faces.items():
        r, d = len(I), n-len(I)
        A = tuple(sorted(T for T,_ in diagrams[I]))
        S = series.monomial(A)
        for mu in series.subset_counts(S):
            data[series.column(r,mu)] += 1/series.scale(mu)
        for (s,U), a in series.direct_angles(A).items():
            if s == n-2:
                volume[U] += (-1)**(d+1)*a
        if not d:
            continue
        if d == 2:
            census[len(points)] += 1
        if d >= 2:
            data[tag("quad",r,S)] += sum(len(faces[J])==4 for J in faces if len(J)==n-2 and I<=J)
        for v in points:
            release = set(vertices[v])-I
            total_flags += 1
            data[tag("near",r,S)] += len(release & close[v])
            if d == 1:
                continue
            B = tuple(sorted(Counter(when[v,i] for i in release).values(),reverse=True))
            data[vertex(r,S,B)] += 1
            data[tag("direct",r,S)] += sum(J<=release for J in bonds[v])
            c = len(diagrams[frozenset(vertices[v])])
            if d == n:
                data[join("vertex_groups",c,links.token(B))] += 1
            if d == 2 and len(points) in (3,4):
                i,j = sorted(release)
                h,T,u,b = info[v][i]
                k,_,w,t = info[v][j]
                key = links.kind.category(c,T,u,w)[0] if h==k else links.kind.outside(c,b,t)
                assert key[0] == len(A)
                data[join("ordinary_tri" if len(points)==3 else "ordinary_quad",*key)] += 1
    for S, amount in volume.items():
        data[join("div_volume",2,*S)] = amount
    columns, rows = extension(n)
    assert len(set(columns)) == len(columns) and all(data[k] >= 0 for k in columns)
    assert {k for k in data if k.startswith("fg_")} <= set(columns)
    for kind, label, row in rows:
        x = series.value(row,data)
        assert (x==0 if kind=="eq" else x>=0), (kind,label,x)
    return dict(variables=len(columns),rows=len(rows),faces=len(faces),vertex_flags=total_flags,
                polygon_sizes=dict(census),area_units=str(sum(volume.values())),
                ordinary_vertex_patterns=len(vertices))
