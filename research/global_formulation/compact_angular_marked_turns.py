"""Polygon turns with a marked component of the retained wall diagram."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_angular_curvature as curv, compact_angular_model as am
from .compact_all_vertices import bracket
from .compact_angular_model import cert, down, join, root, up

DESCRIPTION = "research/global_formulation/compact_angular_marked_turns.md"
MODES = ("pentagon", "triangle", "turn3", "turn4")


@lru_cache(None)
def fragments(T, *deleted):
    """All dihedral components of label at least five share one type."""
    return Counter(curv.split(curv.weights(T), set(range(T[1])) - set(deleted)))


@lru_cache(None)
def charge(mode, k):
    """Coefficients h,b of h Z^2 - b D. k is a lower bound, positive iff acute."""
    if mode in ("pentagon", "triangle"):
        t = up(5-2*root(5)) if mode == "pentagon" else Q(5, 7)
        assert 0 < t <= Q(5, 7)
        return 1-4*(1-t)*(k > 0), t
    assert mode in ("turn3", "turn4")
    u = (Q(3, 4) if mode == "turn3" else Q(1))*down(root((1+k)/(1-k)))
    a, b = am.tangent(u)
    return a-Q(1+(k > 0), 5), b


def cosine(T, i, j):
    k = down((1+root(5))/4) if T == am.BIG else cert.data_at(T)[2][i][j]
    assert 0 < k < 1
    return k


def line(points, target):
    """Lower supporting line at a chosen abscissa on the convex hull."""
    hull = []
    for x, y in sorted(points):
        if hull and x == hull[-1][0]:
            continue
        while len(hull) >= 2:
            a, b = hull[-2]
            u, v = hull[-1]
            if (v-b)*(x-u) < (y-v)*(u-a):
                break
            hull.pop()
        hull.append((x, y))
    slope = Q(0)
    for (x, y), (u, v) in zip(hull, hull[1:]):
        slope = down((v-y)/(u-x))
        if target <= u:
            break
    intercept = down(min(y-slope*x for x, y in points))
    return intercept, slope


@lru_cache(None)
def outside(mode, T):
    """Lower bounds A H^2 + alpha e_T + s sum X_i^2 for all internal pairs."""
    if T[1] == 1:
        return Q(0), Q(0), Q(0)
    if T == am.BIG:
        k = cosine(T, 0, 1)
        h, b = charge(mode, k)
        return down(h-b*(1-k)/(1+k)), -h, Q(0)
    I = range(T[1])
    C, U = cert.Cpair(T)
    v, V, K, R, _ = cert.data_at(T)
    M = Counter()
    A = Q(0)
    for i, j in combinations(I, 2):
        k, l = K[i][j], R[i][j]
        assert 0 < k <= l < 1
        h, b = charge(mode, k)
        A += cert.floor(h-b*(1-k)/(1+k))
        L, J = cert.deleted(T, i, j)
        lo = [v[i][a]-V[j][a] for a in I]
        hi = [V[i][a]-v[j][a] for a in I]
        for a, d in combinations_with_replacement(I, 2):
            loss = U[a][d]-L[a][d] if h >= 0 else C[a][d]-J[a][d]
            w = cert.mul(lo[a], hi[a], lo[d], hi[d])
            M[a, d] += cert.floor(-h*loss+b*w/(1+(l if w >= 0 else k)))
    points = []
    for a, d in combinations_with_replacement(I, 2):
        assert 0 < C[a][d] <= U[a][d]
        y = M[a, d]/(U[a][d] if M[a, d] >= 0 else C[a][d])
        x0 = sum(v[i][a]*v[i][d] for i in I)/U[a][d]
        x1 = sum(V[i][a]*V[i][d] for i in I)/C[a][d]
        points.extend(((x0, y), (x1, y)))
    target = sum(v[i][a]*v[i][a] for i in I for a in I)/sum(C[a][a] for a in I)
    alpha, slope = line(points, target)
    return down(A), alpha, slope


def rows(n):
    """One inequality for each type of mark and each polygon support."""
    assert n in (8, 9, 10)
    classes = am.scope(n, False)
    for mode in MODES:
        h0, b0 = charge(mode, Q(0))
        a0 = h0-b0
        expressions = defaultdict(Counter)
        for c, types in classes.items():
            for D in types:
                I = range(D[1])
                o = n-len(I)
                mass = join("copies", c, D)
                partners = [T for T in types if am.types_together(n, c, T, D)]
                # Both released directions lie outside this occurrence of D.
                if o >= 2:
                    r = expressions[D]
                    r[mass] += comb(o, 2)*a0
                    for T in partners:
                        A, alpha, s = outside(mode, T)
                        r[join("pair", c, *sorted((T, D)))] += A-comb(T[1], 2)*a0
                        r[join("charge", c, T, D)] += alpha
                        r[join("retained_forward", c, T, D)] += s-(o-T[1])*h0
                # Exactly one direction lies in the component supplying the mark.
                if o:
                    for i in I:
                        for U, multiplicity in fragments(D, i).items():
                            r = expressions[U]
                            r[mass] += multiplicity*o*a0
                            r[join("axis", c, D, i)] -= multiplicity*o*h0
                            for T in partners:
                                r[join("retained_forward", c, T, D)] -= multiplicity*h0
                # Both releases are in D, so use the original corner columns.
                for i, j in combinations(I, 2):
                    for U, multiplicity in fragments(D, i, j).items():
                        h, b = charge(mode, cosine(D, i, j))
                        r = expressions[U]
                        r[join("projection", "in", c, D, i, j)] += multiplicity*h
                        r[join("direction", "in", c, D, i, j)] -= multiplicity*b
        for U, expression in sorted(expressions.items()):
            row = {key: -value for key, value in expression.items() if value}
            assert row and U[1] <= n-2
            yield "ge", join("marked_turn", mode, U), row


def control(fixture):
    """Check the eight-dimensional example with one common interior centre."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    z = next(iter(actual.values()))[1]
    f = [-dot(z, w) for w in walls]
    n = 8
    allowed = sorted({T for group in am.scope(n, False).values() for T in group})
    point = defaultdict(lambda: F(0))
    polygons = defaultdict(list)
    tested = 0
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        H2 = dot(z, p)*dot(z, p)/norm
        chosen = am.match_components(I, G, allowed)
        c = len(chosen)
        indices = {}
        projection = {}
        for a, (T, L) in enumerate(chosen):
            J = range(len(L))
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            q = [sum((C[i][j]*f[u] for j, u in enumerate(L)), F(0)) for i in J]
            e = sum((q[i]*f[u] for i, u in enumerate(L)), F(0))/2
            x = [q[i]*q[i]/(2*C[i][i]) for i in J]
            point[join("copies", c, T)] += H2
            for i, node in enumerate(L):
                indices[node] = a, i, x[i]
                point[join("axis", c, T, i)] += x[i]
            for i, j in combinations(J, 2):
                t = C[i][j]/(C[i][i]*C[j][j])
                loss = (x[i]+x[j]-t*q[i]*q[j])/(1-t*C[i][j])
                projection[a, i, j] = H2-loss
                point[join("projection", "in", c, T, i, j)] += H2-loss
                # The row has a positive coefficient on D. Test at a lower
                # endpoint computed from the actual squared side distances.
                lo, hi = bracket(t*C[i][j], True)
                shared = x[i]+x[j]-loss
                assert 0 < lo <= hi < 1 and shared.sign() >= 0
                lower = (H2-loss+shared/hi)*((1-hi)/(1+hi))
                upper = (H2-loss+shared/lo)*((1-lo)/(1+lo))
                assert lower.sign() > 0 and (upper-lower).sign() >= 0
                point[join("direction", "in", c, T, i, j)] += lower
                tested += 1
            for d, (D, _) in enumerate(chosen):
                if d == a:
                    continue
                if T <= D:
                    point[join("pair", c, T, D)] += H2
                point[join("charge", c, T, D)] += e
                point[join("retained_forward", c, T, D)] += sum(x, F(0))
        for u, v in combinations(I, 2):
            a, i, x = indices[u]
            b, j, y = indices[v]
            marks = Counter()
            for d, (T, _) in enumerate(chosen):
                deleted = tuple(sorted(t for h, t in ((a, i), (b, j)) if h == d))
                marks.update(fragments(T, *deleted))
            assert sum(U[1]*count for U, count in marks.items()) == n-2
            S = frozenset(I)-{u, v}
            Z2 = H2-x-y if a != b else projection[a, min(i, j), max(i, j)]
            polygons[S].append((a == b, marks, Z2))
    for corners in polygons.values():
        assert sum(acute for acute, _, _ in corners) >= 5-len(corners)
        assert all(item[1:] == corners[0][1:] for item in corners)
    tests = 0
    for kind, label, row in rows(n):
        assert all(v > 0 for name, v in row.items() if name.startswith("direction_"))
        value = am.element_value(row, point, F)
        assert kind == "ge" and value.sign() >= 0, (label, value.encoded())
        tests += 1
    assert tested == 492
    return dict(rows=tests, polygons=len(polygons), corners=sum(map(len, polygons.values())),
                enclosed_direction_terms=tested)
