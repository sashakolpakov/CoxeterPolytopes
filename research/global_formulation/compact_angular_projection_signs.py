"""Sign variance from projected edge directions, uniform up to the ideal limit."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_model as am, compact_angular_walks as walks
from .compact_angular_links import curv, join, pool
from .compact_angular_signs import LOW, HIGH, combine, multiplicity, polygon, vertex

DESCRIPTION = "research/global_formulation/compact_angular_projection_signs.md"
# (power of the charge, r). Squared charges cap d at 1/2.
CHOICES = ((1, Q(1)), (1, Q(1, 4)), (2, Q(1, 4)))


@lru_cache(None)
def diagonal(T, power, r):
    """Nodewise row-sum bounds on K inverse and K, rounded against the charge."""
    if T == am.BIG:
        return (Q(0), Q(0))
    C = am.cert.Cpair(T)[1]
    K = am.cert.data_at(T)[3]
    bonds = {3: Q(1, 2), 4: am.root(Q(1, 2), True), 5: (1+am.root(5, True))/4}
    out = []
    for i, neighbors in curv.weights(T).items():
        a = C[i][i] + sum(bonds[m]*am.root(C[i][i]*C[j][j], True)
                          for j, m in neighbors.items())
        cap = r/sum(K[i]) if power == 1 else Q(1, 2)
        d = am.cert.floor(min(1/a, cap), 10000)
        assert i == len(out) and 0 <= d**power <= r
        out.append(d)
    return tuple(out)


def charges(n, power, r):
    """Empty support and all supports, respectively."""
    ordinary, full = Counter(), Counter()
    for T in curv.schema(n):
        ordinary[join("face_single", n, T)] = sum(d**power for d in diagonal(pool(T), power, r))
    for c, types in am.scope(n, False).items():
        for T in types:
            for i, d in enumerate(diagonal(T, power, r)):
                full[join("copies", c, T)] += d**power
                full[join("axis", c, T, i)] -= d**power
    return ordinary, full


def rows(n):
    assert n in (8, 9, 10) and LOW*am.cert.PI1 < 2 < HIGH*am.cert.PI0
    rho = 1-HIGH
    N = Q(97*(n-1), 72)
    H = {vertex(n, m): m for m in range(1, n+1)}
    sigma = {"slack": 1}
    for k, (power, r) in enumerate(CHOICES):
        ordinary, full = charges(n, power, r)
        counts = Counter()
        for m in range(1, n+1):
            counts[vertex(n, m)] = m*(2-m)+2*r*rho
            if m >= 2:
                counts[polygon(n, m)] = 8
        base = {vertex(n, n): counts[vertex(n, n)], polygon(n, n): 8}
        empty = combine((1, base), (-rho, ordinary))
        if n % 2 == 0 or (n-2)*r*rho > 1:
            yield "ge", join("projection_sign_ordinary", k), empty
        all_terms = combine((1, counts), (-rho, full), (-LOW/N, H))
        yield "ge", join("projection_sign_proper", k), combine(
            (1, all_terms), (-1, empty), (n*LOW/N, sigma))
        yield "ge", join("projection_sign_all", k), combine(
            (1, all_terms), (-n*LOW*(1-Q(2, N)), sigma))


def check_psd(matrix):
    """Exact Schur complements in the control field, allowing zero pivots."""
    while matrix:
        pivot = matrix[0][0]
        assert pivot.sign() >= 0
        if not pivot.sign():
            assert all(x == 0 for x in matrix[0])
            matrix = [row[1:] for row in matrix[1:]]
        else:
            matrix = [[a-row[0]*b/pivot for a, b in zip(row[1:], matrix[0][1:], strict=True)]
                      for row in matrix[1:]]


def control(fixture):
    """Check both matrix bounds and the transfer from walk weights to the rows."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    N = Q(97*(n-1), 72)
    count_limit = sum(multiplicity(n, m) for m in range(1, n))
    schema = am.scope(n, False)
    allowed = sorted({T for types in schema.values() for T in types})
    parts = [am.match_components(I, G, allowed) for I in vertices]
    polygons = {frozenset(L) for I in vertices for L in combinations(I, n-2)}
    supports = {frozenset()}
    inverses = {}
    for components in parts:
        for T, L in components:
            supports.update(frozenset(L[i] for i in J)
                            for J in walks.connected(am.data.graph(*T)))
            if L in inverses:
                continue
            C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
            inverses[L] = C
            for power, r in CHOICES:
                d = diagonal(T, power, r)
                I = range(len(L))
                check_psd([[C[i][j]-C[i][i]*d[i]*(i == j) for j in I] for i in I])
                if power == 1:
                    A = [i for i in I if d[i]]
                    check_psd([[C[i][i]*(r/d[i])*(i == j)-C[i][j] for j in A] for i in A])
    faces = []
    for J in sorted(supports, key=lambda S: (len(S), sorted(S))):
        L = sorted(J)
        C = fixture.inverse([[G[i][j] for j in L] for i in L], F) if L else []
        faces.append((J, L, C, sum(J <= set(I) for I in vertices), sum(J <= P for P in polygons)))
    checks = list(rows(n))
    for _, centre, *_ in actual.values():
        f = [-dot(centre, w) for w in walls]
        delta = -dot(centre, centre)
        point = {vertex(n, m): F(0) for m in range(1, n+1)}
        point.update({polygon(n, m): F(0) for m in range(2, n+1)})
        point.update({join("face_single", n, T): F(0) for T in curv.schema(n)})
        for c, types in schema.items():
            for T in types:
                point[join("copies", c, T)] = F(0)
                for i in range(T[1]):
                    point[join("axis", c, T, i)] = F(0)
        weights, heights = {}, {}
        for J, L, C, v, p in faces:
            z = delta+sum((C[i][j]*f[a]*f[b] for i, a in enumerate(L)
                           for j, b in enumerate(L)), F(0))
            w = z-sum((u for A, u in weights.items() if A < J), F(0))
            assert w.sign() >= 0
            weights[J], heights[J] = w, z
            m = n-len(J)
            if m:
                point[vertex(n, m)] += w*v
                if m >= 2:
                    point[polygon(n, m)] += w*p
        direct = [F(0) for _ in CHOICES]
        for p, components in enumerate(parts):
            S = set(vertices[p])
            c = len(components)
            t = dot(centre, rays[p])
            H2 = t*t/norms[p]
            for T, L in components:
                C = inverses[L]
                point[join("face_single", n, T)] += delta
                point[join("copies", c, T)] += H2
                for i, a in enumerate(L):
                    t = sum((C[i][j]*f[b] for j, b in enumerate(L)), F(0))
                    x2 = t*t/C[i][i]
                    point[join("axis", c, T, i)] += x2
                    h = H2-x2
                    nonempty = [J for J in supports if J and J <= S-{a}]
                    assert h.sign() > 0 and len(nonempty) <= count_limit
                    mass = sum((weights[J] for J in nonempty), F(0))
                    assert h == mass+delta
                    zsum = sum((weights[J]*heights[J] for J in nonempty), F(0))
                    assert (N*(zsum-delta*mass)-mass*mass).sign() >= 0
                    assert (N*zsum-h*mass).sign() >= 0
                    assert (N*(zsum+delta*delta)-h*(h+(N-2)*delta)).sign() >= 0
                    for k, (power, r) in enumerate(CHOICES):
                        direct[k] += mass*(diagonal(T, power, r)[i]**power)
        for k, choice in enumerate(CHOICES):
            ordinary, full = charges(n, *choice)
            proper = combine((1, full), (-1, ordinary))
            assert direct[k] == am.element_value(proper, point, F)
        for kind, tag, row in checks:
            assert kind == "ge" and row.keys() <= point.keys(), tag
            assert am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(checks), centres=len(actual), supports=len(faces),
                component_matrices=len(inverses), choices=len(CHOICES))
