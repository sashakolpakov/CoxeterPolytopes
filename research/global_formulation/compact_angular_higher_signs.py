"""Projected sign moments on all q-faces, including the high-surplus classes."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_links as links
from . import compact_angular_model as am
from . import compact_angular_walks as walks
from .compact_angular_signs import combine, curv, join, pool, vertex

DESCRIPTION = "research/global_formulation/compact_angular_higher_signs.md"
GRID = (Q(1, 4), Q(3, 8), Q(1, 2), Q(5, 8), Q(3, 4), Q(7, 8), Q(1))
MARKED = (Q(1, 2), Q(3, 4))


def face(n, m, j):
    assert 2 <= j <= m
    return join("face_units", n-j) if n == m else join("walks", m, "face", j)


def link(n, m, *items):
    return ("" if n == m else join("walks", m)+"_")+join(*items)


@lru_cache(None)
def score(q, r):
    """r=0 counts maxima. The other scores are even powers of the sign sum."""
    f = tuple(2**q*int(i == 0) if not r else (2*i-q)**(2*r) for i in range(q+1))
    # Walsh coefficients for one specified set of k signs.
    beta = {}
    for k in range(0, min(4, q)+1, 2):
        beta[k] = Q(sum((-1)**(k-i)*comb(k, i)*comb(q-k, j)*f[i+j]
                        for i in range(k+1) for j in range(q-k+1)), 2**q)
        assert beta[k] >= 0
    extra = Q((f[0]+f[q])*(q-1), 6*2**q)
    assert 0 < extra <= beta[0]*Q(q-1, 6)
    return f, beta, extra


def tangent(q, b, u, t):
    """Slope and nonnegative intercept cost for x^((q+1)/2)(b+u(1-x))."""
    a = Q(q+1, 2)
    slope = t**(q-1)*(a*(b+u)-(a+1)*u*t*t)
    loss = t**(q+1)*((a-1)*(b+u)-a*u*t*t)
    assert slope > 0 and loss > 0
    return slope, loss


def incidence(n, q, r, slices):
    """Use the face polynomial, plus an upper cap on the known products."""
    f, beta, _ = score(q, r)
    raw, mass, cap = Counter(), Counter(), Counter()
    for m in slices:
        mass[vertex(n, m)] += comb(m, q)
        for j in range(q+1):
            a = comb(m-j, q-j)*sum((-1)**(j-i)*comb(j, i)*f[i] for i in range(j+1))
            if j < 2:
                raw[vertex(n, m)] += a*(Q(m, 2) if j else 1)
            else:
                raw[face(n, m, j)] += a
        for A in links.partitions(q):
            if len(A) <= 2:
                h = links.product_data(q, A, 1)
                excess = sum(h[i]*(f[i]-beta[0]) for i in range(q+1))
                if excess > 0:
                    cap[link(n, m, "link_product", q, links.token(A))] += excess
    return raw, mass, cap


def pooled(n, q, r):
    """Only q-faces with at least 2q facets. These g-vectors include g_1."""
    f, _, _ = score(q, r)
    raw, mass = {}, {}
    for m in range(q, n+1):
        for i in range(q//2+1):
            tag = link(n, m, "link_g", q, q, i)
            raw[tag] = sum(f[i:q-i+1])
            mass[tag] = q-2*i+1
    return raw, mass, {}


@lru_cache(None)
def mark_weights(T, k):
    """One lower bound on each marked pair or quartet in a component."""
    if T[1] < k:
        return {}
    if k == 2:
        if T == am.BIG:
            return {(0, 1): Q(3, 5)}
        K = am.cert.data_at(T)[2]
        return {(i, j): am.cert.floor(2*am.excess(min(K[i][j], K[j][i]), False), 1000)
                for i, j in combinations(range(T[1]), 2)}
    assert k == 4
    a = mark_weights(T, 2)
    return {(i, j, l, h): max(a[i, j]*a[l, h], a[i, l]*a[j, h], a[i, h]*a[j, l])
            for i, j, l, h in combinations(range(T[1]), 4)}


@lru_cache(None)
def marks(T, k, avoid=()):
    return sum(v for A, v in mark_weights(T, k).items() if set(A).isdisjoint(avoid))


@lru_cache(None)
def inside(n, q, k, T):
    """Walk contributions from the same component as the marked subset."""
    out = Counter()
    if T[1] <= k or n == q:
        return out
    for J, (low, _) in walks.coefficients(T).items():
        m = n-len(J)
        if m < q:
            continue
        price = comb(m-k, q-k)*marks(T, k, J)
        if price:
            for i in J:
                for j in J:
                    if i <= j:
                        out[i, j] += price*(1 if i == j else 2)*low[i][j]
    # Only nonnegative wall-height products are used.
    return {a: am.cert.floor(v, 10**5) for a, v in out.items() if v}


@lru_cache(None)
def bonus(n, q, k):
    """Lower marked W sum and exact marked H^2 sum with the same rational prices."""
    assert 2 <= k <= q
    w, h = Counter(), Counter()
    for T in curv.schema(n):
        a = marks(pool(T), k)
        if a:
            w[join("face_single", n, T)] = comb(n-k, q-k)*a
    for c, types in am.scope(n, False).items():
        for T in types:
            a = marks(T, k)
            if not a:
                continue
            h[join("copies", c, T)] = comb(n-k, q-k)*a
            for (i, j), v in inside(n, q, k, T).items():
                w[join("wall", c, T, i, j)] += v
            for D in types:
                if n-D[1] >= q and am.types_together(n, c, D, T):
                    w[join("charge", c, D, T)] += comb(n-D[1]-k, q-k)*a
    return w, h


def rows(n):
    assert n in (8, 9, 10)
    for q in range(3, n+1):
        for r in (0, 1, 2):
            _, beta, extra = score(q, r)
            whole = incidence(n, q, r, range(q, n+1))
            cases = {"all": whole, "pool": pooled(n, q, r)}
            if q < n:
                cases["ordinary"] = incidence(n, q, r, (n,))
                cases["facet"] = incidence(n, q, r, (n-1,))
            for label, (lhs, v, cap) in cases.items():
                for j, t in enumerate(GRID):
                    s, d = tangent(q, beta[0], extra, t)
                    row = combine((1, lhs), (-1, cap), (-s, v), (d*comb(n, q), {"total": 1}))
                    yield "ge", join("higher_sign", q, r, label, j), row
            # The marked bounds sum all supports. No cap is subtracted here.
            lhs, v, _ = whole
            for j, t in enumerate(MARKED):
                s, d = tangent(q, beta[0], extra, t)
                parts = [(1, lhs), (-s, v), (d*comb(n, q), {"total": 1})]
                for k in (2, 4):
                    if beta.get(k):
                        w, h = bonus(n, q, k)
                        s, d = tangent(q, beta[k], 0, t)
                        parts.extend(((d, h), (-s, w)))
                yield "ge", join("higher_marked", q, r, j), combine(*parts)


def control(fixture):
    """Obtain every h-vector in a single lexicographic orientation of H8."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    faces = defaultdict(list)
    for p, I in enumerate(vertices):
        for r in range(n+1):
            for J in combinations(I, r):
                faces[frozenset(J)].append(p)
    centre = next(iter(actual.values()))[1]
    chart = [[x/a for x in y] for y in rays for a in (-dot(centre, y),)]
    up = []
    for p, I in enumerate(vertices):
        rising = set()
        for i in I:
            u, = set(faces[frozenset(I)-{i}])-{p}
            first = next((a-b).sign() for a, b in zip(chart[u], chart[p], strict=True) if a != b)
            if first > 0:
                rising.add(i)
        up.append(rising)
    data = {}
    for R, points in faces.items():
        q = n-len(R)
        if q < 2:
            continue
        h = Counter(len(up[p]-R) for p in points)
        assert h[0] == h[q] == 1 and all(h[j] == h[q-j] for j in range(q+1))
        b = h[1]
        A = None
        if q >= 3 and b <= 2:
            A, = [P for P in links.partitions(q) if len(P) == b and
                  links.product_data(q, P, 1) == [h[i] for i in range(q+1)]]
        data[R] = q, h, A

    supports = []
    for J in sorted(faces, key=lambda S: (len(S), sorted(S))):
        if J and sum(G[i][j].sign() < 0 for i, j in combinations(J, 2)) != len(J)-1:
            continue
        m = n-len(J)
        if m < 3:
            continue
        L = sorted(J)
        C = fixture.inverse([[G[i][j] for j in L] for i in L], F) if J else []
        counts = Counter({vertex(n, m): len(faces[J])})
        for R, (q, h, A) in data.items():
            if J <= R:
                counts[face(n, m, q)] += 1
                if q >= 3 and A:
                    counts[link(n, m, "link_product", q, links.token(A))] += 1
                if q >= 3 and h[1] >= q:
                    for j in range(q//2+1):
                        counts[link(n, m, "link_g", q, q, j)] += h[j]-h[j-1]
        supports.append((J, L, C, counts))

    schema = am.scope(n, False)
    allowed = sorted({T for types in schema.values() for T in types})
    parts = [am.match_components(I, G, allowed) for I in vertices]
    # Direct mark totals on each individual face at each vertex.
    prices = defaultdict(Counter)
    for p, components in enumerate(parts):
        for T, L in components:
            for k in (2, 4):
                for A, value in mark_weights(T, k).items():
                    unused = sorted(set(vertices[p])-{L[i] for i in A})
                    for size in range(n-max(k, 3)+1):
                        for R in combinations(unused, size):
                            prices[p, frozenset(R)][k] += value

    blank = {"total"}
    for m in range(3, n+1):
        blank.add(vertex(n, m))
        for q in range(2, m+1):
            blank.add(face(n, m, q))
            if q >= 3:
                blank.update(link(n, m, "link_g", q, q, j) for j in range(q//2+1))
                blank.update(link(n, m, "link_product", q, links.token(P))
                             for P in links.partitions(q) if len(P) <= 2)
    blank.update(join("face_single", n, T) for T in curv.schema(n))
    for c, types in schema.items():
        for T in types:
            blank.add(join("copies", c, T))
            blank.update(join("charge", c, T, D) for D in types if am.types_together(n, c, T, D))
            if T != am.BIG:
                blank.update(join("wall", c, T, i, j) for i in range(T[1]) for j in range(i, T[1]))
    constraints = list(rows(n))
    checked = 0
    for _, centre, *_ in actual.values():
        delta = -dot(centre, centre)
        f = [-dot(centre, w) for w in walls]
        H = [dot(centre, p)*dot(centre, p)/a for p, a in zip(rays, norms, strict=True)]
        point = {s: F(0) for s in blank}
        point["total"] = sum(H, F(0))
        weights = {}
        for J, L, C, counts in supports:
            height = delta+sum((C[a][b]*f[i]*f[j] for a, i in enumerate(L)
                                for b, j in enumerate(L)), F(0))
            w = height-sum((v for K, v in weights.items() if K < J), F(0))
            assert w.sign() >= 0
            weights[J] = w
            for key, count in counts.items():
                point[key] += w*count
        for p, components in enumerate(parts):
            c = len(components)
            for a, (T, L) in enumerate(components):
                point[join("face_single", n, T)] += delta
                point[join("copies", c, T)] += H[p]
                C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
                e = sum((C[i][j]*f[x]*f[y] for i, x in enumerate(L)
                         for j, y in enumerate(L)), F(0))
                for b, (D, _) in enumerate(components):
                    if a != b:
                        point[join("charge", c, T, D)] += e
                if T != am.BIG:
                    for i, x in enumerate(L):
                        for j in range(i, len(L)):
                            point[join("wall", c, T, i, j)] += f[x]*f[L[j]]/2
        observed_w = defaultdict(lambda: F(0))
        observed_h = defaultdict(lambda: F(0))
        projected = {R: sum((w for J, w in weights.items() if J <= R), F(0))
                     for R, (q, _, _) in data.items() if q >= 3}
        for (p, R), sums in prices.items():
            for k, value in sums.items():
                observed_w[n-len(R), k] += value*projected[R]
                observed_h[n-len(R), k] += value*H[p]
        for q in range(3, n+1):
            for k in (2, 4):
                if q < k:
                    continue
                w, h = bonus(n, q, k)
                assert (observed_w[q, k]-am.element_value(w, point, F)).sign() >= 0
                assert observed_h[q, k] == am.element_value(h, point, F)
                checked += 1
            for r in (0, 1, 2):
                raw, _, _ = incidence(n, q, r, range(q, n+1))
                fscore = score(q, r)[0]
                direct = sum((projected[R]*sum(h[i]*fscore[i] for i in h)
                              for R, (d, h, _) in data.items() if d == q), F(0))
                assert am.element_value(raw, point, F) == direct
        for kind, tag, row in constraints:
            assert kind == "ge" and row.keys() <= point.keys(), tag
            assert am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(constraints), oriented_faces=len(data), supports=len(supports),
                marked_comparisons=checked, centres=len(actual))
