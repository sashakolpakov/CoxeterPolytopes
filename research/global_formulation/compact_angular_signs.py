"""Sign variance from the same projected directions in every incident face."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_model as am
from . import compact_angular_walks as walks
from .compact_angular_links import curv, join, pool

DESCRIPTION = "research/global_formulation/compact_angular_signs.md"
GRID = (Q(1, 32), Q(1, 16), Q(1, 8), Q(1, 4), Q(1, 2), Q(3, 4), Q(1))
LOW, HIGH = Q(7, 11), Q(100, 157)   # Bounds for 2/pi


def combine(*terms):
    out = Counter()
    for scale, row in terms:
        if scale:
            for key, value in row.items():
                out[key] += scale*value
    return {key: value for key, value in out.items() if value}


def vertex(n, m):
    return "slack" if m == n else join("walk_vertex", m)


def polygon(n, m):
    return join("face_units", n-2) if m == n else join("walks", m, "face", 2)


def multiplicity(n, m):
    """Connected supports of size n-m avoiding one direction."""
    k = n-m
    if k == 0 or m == 1:
        return 1
    if k == 1:
        return n-1
    return m-1+min(k-1, 3)


@lru_cache(None)
def cosines(T):
    """Row sums of symmetric lower bounds on the off-diagonal dual cosines."""
    if T == am.BIG:
        return (Q(4, 5),)*2
    K = am.cert.data_at(T)[2]
    sums = [Q(0)]*T[1]
    for i, j in combinations(range(T[1]), 2):
        a = am.cert.floor(min(K[i][j], K[j][i]), 1000)
        sums[i] += a
        sums[j] += a
    return tuple(sums)


def component_terms(n):
    """Sums with the same cosine coefficient on delta, h_i and X_i squared."""
    delta, h, x = Counter(), Counter(), Counter()
    for T in curv.schema(n):
        delta[join("face_single", n, T)] = sum(cosines(pool(T)))
    for c, types in am.scope(n, False).items():
        for T in types:
            for i, a in enumerate(cosines(T)):
                h[join("copies", c, T)] += a
                h[join("axis", c, T, i)] -= a
                x[join("axis", c, T, i)] += a
    return delta, h, x


@lru_cache(None)
def denominators(n):
    """Upper bounds for the Cauchy denominators, counting connected supports."""
    cost = defaultdict(Counter)
    for c, types in am.scope(n, False).items():
        for D in types:
            for J in walks.connected(am.data.graph(*D)):
                m = n-len(J)
                if not 2 <= m <= n-2:
                    continue
                cost[m][join("copies", c, D)] += m
                for i in range(D[1]):
                    if i not in J:
                        cost[m][join("axis", c, D, i)] -= 1
                for T in types:
                    if am.types_together(n, c, T, D):
                        factor = Q(41, 25) if T == am.BIG else (Q(5, 4) if T[1] > 1 else 1)
                        cost[m][join("charge", c, T, D)] -= factor
    return cost


def rows(n):
    assert n in (8, 9, 10)
    assert LOW*am.cert.PI1 < 2 < HIGH*am.cert.PI0
    sigma = {"slack": 1}
    edge = {vertex(n, m): m for m in range(1, n+1)}
    counts = {}
    for m in range(1, n+1):
        counts[m] = {vertex(n, m): m*(2-m)}
        if m >= 2:
            counts[m][polygon(n, m)] = 8
    full = combine(*((1, v) for v in counts.values()))
    delta, h, x = component_terms(n)
    cost = denominators(n)
    penalty = combine((n*(n-1), {"total": 1}), (1-n, edge), (-1, x))

    def tangent(m, t):
        return combine((2*t*m, {vertex(n, m): 1}), (-multiplicity(n, m)*t*t, edge))

    # Keep the empty support separate. On every other support the Cauchy
    # denominator is bounded by counting connected induced subtrees.
    for m in range(2, n):
        for j, s in enumerate(GRID):
            t = s/multiplicity(n, m)
            yield "ge", join("sign_slice", m, j), combine((1, counts[m]), (-1, tangent(m, t)))
            if m in cost:
                yield "ge", join("sign_component", m, j), combine(
                    (1, counts[m]), (-2*s*m, {vertex(n, m): 1}), (s*s, cost[m]))

    for j, t in enumerate((Q(0), *GRID)):
        bonus = combine((2*t*LOW, delta), (-t*t*LOW, h))
        if t:
            yield "ge", join("sign_ordinary", j), combine(
                (1, counts[n]), (-1, tangent(n, t)), (-1, bonus))
        power = combine((1, full), (-n, sigma), (-1, bonus))
        yield "ge", join("sign_power", j), power
        remainder = combine(
            (1, full), (-n*LOW, sigma), (-1, bonus), (HIGH-1, edge), (HIGH/22, penalty))
        yield "ge", join("sign_remainder", j), remainder
        for mode in ("single", "decay"):
            terms = []
            for m in range(1, n):
                if mode == "single" and m != n-1:
                    continue
                s = (1-t)/(multiplicity(n, m)*2**(n-1-m))
                if s:
                    terms.append((-1, tangent(m, s)))
            if terms:
                yield "ge", join("sign_walk", mode, j), combine((1, power), *terms)
                yield "ge", join("sign_tail", mode, j), combine(
                    (1, remainder), (LOW, combine(*terms)))


def control(fixture):
    """Measure all support weights and verify the unlinearized diagonal bound."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    faces = defaultdict(list)
    for p, I in enumerate(vertices):
        for r in range(n+1):
            for J in combinations(I, r):
                faces[frozenset(J)].append(p)
    polygons = [J for J in faces if len(J) == n-2]
    schema = am.scope(n, False)
    allowed = sorted({T for types in schema.values() for T in types})
    parts = [am.match_components(I, G, allowed) for I in vertices]
    assert all(G[i][j] == 0 or G[i][j].sign() < 0
               for I in vertices for i, j in combinations(I, 2))
    supports = []
    for J in sorted(faces, key=lambda S: (len(S), sorted(S))):
        # Every induced diagram in the control is a forest.
        if J and sum(G[i][j].sign() < 0 for i, j in combinations(J, 2)) != len(J)-1:
            continue
        L = sorted(J)
        C = fixture.inverse([[G[i][j] for j in L] for i in L], F) if L else []
        supports.append((J, L, C, sum(J <= P for P in polygons)))
    for I in vertices:
        S = frozenset(I)
        for i in I:
            count = Counter(n-len(J) for J, *_ in supports if J <= S-{i})
            assert all(a <= multiplicity(n, m) for m, a in count.items())
    constraints = list(rows(n))
    checked = 0
    for _, centre, *_ in actual.values():
        delta = -dot(centre, centre)
        f = [-dot(centre, w) for w in walls]
        H = [dot(centre, p)*dot(centre, p)/a for p, a in zip(rays, norms, strict=True)]
        point = {"total": sum(H, F(0)), "slack": len(vertices)*delta,
                 polygon(n, n): len(polygons)*delta}
        for m in range(n):
            point[vertex(n, m)] = F(0)
            if m >= 2:
                point[polygon(n, m)] = F(0)
        for T in curv.schema(n):
            point[join("face_single", n, T)] = F(0)
        for c, types in schema.items():
            for T in types:
                point[join("copies", c, T)] = F(0)
                for D in types:
                    if am.types_together(n, c, T, D):
                        point[join("charge", c, T, D)] = F(0)
                for i in range(T[1]):
                    point[join("axis", c, T, i)] = F(0)
        heights = {}
        weights = {}
        for J, L, C, count in supports:
            z = delta+sum((C[a][b]*f[i]*f[j] for a, i in enumerate(L)
                           for b, j in enumerate(L)), F(0))
            w = z-sum((v for K, v in weights.items() if K < J), F(0))
            assert w.sign() >= 0
            weights[J] = w
            m = n-len(J)
            if J:
                point[vertex(n, m)] += w*len(faces[J])
                if m >= 2:
                    point[polygon(n, m)] += w*count
            heights[J] = z
        inverse_edges = {}
        for p, (I, components) in enumerate(zip(vertices, parts, strict=True)):
            c = len(components)
            S = frozenset(I)
            assert sum((v for J, v in weights.items() if J <= S), F(0)) == H[p]
            for a, (T, L) in enumerate(components):
                assert T in schema[c]
                point[join("face_single", n, T)] += delta
                point[join("copies", c, T)] += H[p]
                energy = heights[frozenset(L)]-delta
                for b, (D, _) in enumerate(components):
                    if a != b:
                        point[join("charge", c, T, D)] += energy
                for i, s in enumerate(L):
                    R = S-{s}
                    h = sum((v for J, v in weights.items() if J <= R), F(0))
                    assert h.sign() > 0 and (H[p]-h).sign() >= 0
                    point[join("axis", c, T, i)] += H[p]-h
                    inverse_edges[p, s] = F(1)/h
        for m, row in denominators(n).items():
            measured = sum((F(1)/inverse_edges[p, i] for J, *_ in supports if n-len(J) == m
                            for p in faces[J] for i in vertices[p] if i not in J), F(0))
            assert (am.element_value(row, point, F)-measured).sign() >= 0
        for J, _, _, count in supports:
            m = n-len(J)
            if m:
                bound = heights[J]*sum((inverse_edges[p, i] for p in faces[J]
                                         for i in vertices[p] if i not in J), F(0))
                assert (8*count-m*(m-2)*len(faces[J])-bound).sign() >= 0
                checked += 1
        for kind, tag, row in constraints:
            assert kind == "ge" and row.keys() <= point.keys(), tag
            assert am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(constraints), faces=len(faces), supports=len(supports),
                centres=len(actual), unlinearized_faces=checked)
