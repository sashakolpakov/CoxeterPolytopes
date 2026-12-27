"""Count pairs of side walls joined by short paths in each three-face."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations

from . import compact_angular_flag_groups as fg
from .compact_angular_flag_groups import am, combine, curv, join, series

DESCRIPTION = "research/global_formulation/compact_angular_three_face_edges.md"
SUPPLEMENTS = (fg.DESCRIPTION, *fg.SUPPLEMENTS,
               "research/global_formulation/compact_angular_flag_groups.py",
               "research/global_formulation/compact_angular_ridges.md",
               "research/global_formulation/compact_endpoint_reach.md")
# cutoff, multiplier on paths, prices on groups 2+1, groups 3, quadrilaterals
RULES = ((1, 4, 0, 1, 0), (2, 12, 2, 9, 0),
         (3, 12, 4, 9, 0), (6, 4, 1, 3, 2))


@lru_cache(None)
def marks(T):
    G = curv.weights(T)
    out = Counter()
    for i, j in combinations(range(T[1]), 2):
        left = series.monomial(curv.split(G, set(G)-{i, j}))
        length = 1 if T[1] == 2 else am.paths(T)[i][j]
        out[left, length] += 1
    return out


def rows(n):
    assert n in (8, 9, 10)
    r = n-3
    counts, by_type = series.transfers(n, False), defaultdict(list)
    for V in series.indices(n-1):
        for T, mult in Counter(V).items():
            rest = list(V)
            rest.remove(T)
            for (left, length), copies in marks(T).items():
                U = tuple(sorted((*rest, *left)))
                by_type[U].append((length, mult*copies, counts[n-1, V, 1]))
    for U in series.indices(r):
        g2 = {fg.vertex(r, U, (2, 1)): 1}
        g3 = {fg.vertex(r, U, (3,)): 1}
        quad = fg.block("quad", r, U)
        for k, m, u, v, w in RULES:
            row = combine((-u, g2), (-v, g3), (-w, quad),
                          *((m*c, q) for length, c, q in by_type[U] if length <= k))
            yield "ge", join("three_short", k, *U), row


def control(fixture):
    """Reconstruct all edge flags in H8 by shortest paths on actual walls."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    faces = defaultdict(list)
    for I in map(frozenset, vertices):
        for r in (n-3, n-2, n-1, n):
            for J in combinations(I, r):
                faces[frozenset(J)].append(I)
    data, expected, counts, census = Counter(), Counter(), Counter(), Counter()
    edge_flags = defaultdict(list)
    for I, points in faces.items():
        if len(I) != n-1:
            continue
        assert len(points) == 2
        V = series.monomial(tuple(sorted(T for T,_ in am.match_components(I, G, types))))
        for mu in series.subset_counts(V):
            data[series.column(n-1, mu)] += 1/series.scale(mu)
        for i, j in combinations(I, 2):
            # Breadth first search on the measured Gram entries.
            distances = {i: 0}
            queue = [i]
            for u in queue:
                for t in I:
                    if t not in distances and G[u][t] != 0:
                        distances[t] = distances[u]+1
                        queue.append(t)
            edge_flags[I-{i,j}].append(distances.get(j, n))
    for R, points in faces.items():
        if len(R) != n-3:
            continue
        U = series.monomial(tuple(sorted(T for T,_ in am.match_components(R, G, types))))
        polygons = [R | {i} for i in frozenset().union(*points)-R]
        sides = Counter(len(faces[J]) for J in polygons)
        T, Q = sides[3], sides[4]
        data[fg.tag("quad", n-3, U)] += Q
        classes = Counter()
        for I in points:
            into = Counter()
            for i in I-R:
                other, = (K for K in faces[I-{i}] if K != I)
                a, = other-I
                into[a] += 1
            A = tuple(sorted(into.values(), reverse=True))
            data[fg.vertex(n-3, U, A)] += 1
            classes[A] += 1
        assert 3*T == classes[2,1]+3*classes[3,]
        tet = int(len(points) == 4)
        assert classes[3,] == 4*tet and 2*len(edge_flags[R]) == 3*len(points)
        B = {k: sum(x <= k for x in edge_flags[R]) for k, *_ in RULES}
        direct = {1: 4*(B[1]-tet), 2: 6*(2*B[2]-T-2*tet),
                  3: 6*(2*B[3]-2*T+2*tet), 6: 4*B[6]-3*T-2*Q}
        assert min(direct.values()) >= 0
        for k, value in direct.items():
            expected[join("three_short", k, *U)] += value
            counts[k] += B[k]
        census.update(dict(three_faces=1, edge_flags=len(edge_flags[R]), tetrahedra=tet,
                           triangular_prisms=int(len(points) == 6), triangles=T, squares=Q))
    array = list(rows(n))
    for kind, label, row in array:
        assert kind == "ge" and series.value(row, data) == expected[label] >= 0, label
    assert len(array) == len(series.indices(n-3))*4
    assert census["three_faces"] == 374 and census["edge_flags"] == 164*21
    return dict(rows=len(array), variables=0, path_counts=dict(counts), **census)
