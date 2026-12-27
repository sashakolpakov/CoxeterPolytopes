"""From Gram nullity to a lower bound on the sum of side heights."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from .compact_angular_near_walls import (
    SUPPLEMENTS as BASE, class_key, combine, compact_incenter_example, count, join,
)

DESCRIPTION = "research/global_formulation/compact_angular_cycle_energy.md"
SUPPLEMENTS = (*BASE, *("research/global_formulation/compact_angular_"+name for name in (
    "near_walls.py", "near_walls.md", "cycle_rank.md", "areas.md", "sperner.md")))


def price(d, q):
    return max(Q(), (Q(12, 5)*(q-d)-6)/q)


def affine(d):
    """Averaging all q-subsets gives the last ray. Join it to the first integer."""
    start, q = 2*d, 2*d+5
    slope = price(d, q)/q
    offset = min(price(d, k)-slope*k for k in range(start, q+1))
    assert offset <= 0
    return slope, offset


def intrinsic(n, d, b):
    """U >= constant - coeff*g2 from the intrinsic graph at fixed surplus."""
    m, r = d+b, n-d
    coeff = Q(2*(r+1), (r+2)*m)
    return Q(2*(m+2*b-6), (r+2)*m)-1+coeff*comb(b, 2), coeff


def pooled(n, d, t):
    """Tangent in m at t for b>=d, weakening only the negative g2 term."""
    r = n-d
    # (r+2)*U >= C*m + A + B/m - 2*C*g2/m.
    C = r+1
    A = 6-(r+2)-C*(2*d+1)
    B = C*d*(d+1)-4*d-12
    assert B > 0 and t >= 2*d
    return (C-Q(B, t*t))/(r+2), (A+Q(2*B, t))/(r+2), Q(C, d*(r+2))


def rows(n):
    assert n in (8, 9, 10)
    for d in range(2, n+1):
        inc = count(n, d, d-1)
        cost = combine((n-d+1, count(n, d-1, d-1)), (-1, inc))
        slope, offset = affine(d)
        if d == 2:
            yield "ge", join("cycle_height", d), combine(
                (1, cost), (-slope, inc), (-offset, count(n, d, d)))
            continue
        options = [(slope, offset, Q())]
        if d >= 4 and (n-d+1)*d*(d+1) > 4*d+12:
            options.extend(pooled(n, d, t) for t in (2*d, 3*d))
        for variant, (a, h, k) in enumerate(options):
            line = Counter(cost)
            for m in range(d, n+1):
                for b in range(3, d):
                    # Use the intrinsic estimate only if stronger at g2=0.
                    u, v = price(d, d+b), Q()
                    if variant:
                        c, factor = intrinsic(n, d, b)
                        if c > u:
                            u, v = c, factor
                    line[class_key(n, m, d, b, 0)] -= u
                    if v:
                        line[class_key(n, m, d, b, 2)] += v
                line[class_key(n, m, d, d, 0)] -= a*(d+1)+h
                line[class_key(n, m, d, d, 1)] -= a
                if k:
                    line[class_key(n, m, d, d, 2)] += k
            yield "ge", join("cycle_height", d, variant), combine((1, line))


def control(fixture):
    """Compare the full face incidences with the independently inverted walk counts."""
    sample = fixture.example()
    field, _, dot, walls, gram, vertices, rays, norms, _ = sample
    n = 8
    z, center = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    zero = field(0)

    def subsets(I):
        for r in range(len(I)+1):
            for J in combinations(I, r):
                yield frozenset(J)

    faces = sorted({I for V in vertices for I in subsets(V)}, key=lambda I: (len(I), sorted(I)))
    vectors = defaultdict(Counter)
    W, weight = {}, {}
    for I in faces:
        nodes = sorted(I)
        C = fixture.inverse([[gram[i][j] for j in nodes] for i in nodes], field) if I else []
        W[I] = delta+sum((f[i]*C[x][y]*f[j] for x, i in enumerate(nodes)
                          for y, j in enumerate(nodes)), zero)
        weight[I] = W[I]-sum((weight[J] for J in subsets(I) if J != I), zero)
        assert weight[I].sign() >= 0
        for J in subsets(I):
            vectors[J][n-len(I)] += 1
    for V, ray, norm in zip(vertices, rays, norms, strict=True):
        h = -dot(z, ray)
        assert W[frozenset(V)] == h*h/norm

    point = defaultdict(lambda: zero)
    direct = defaultdict(lambda: zero)
    for I in faces:
        d, fv = n-len(I), vectors[I]
        for g in range(d+1):
            direct[d, g] += W[I]*fv[g]
        if not I:
            for g in range(n+1):
                point[join("face_units", n-g)] = delta*fv[g]
        else:
            point[join("walk_vertex", d)] += weight[I]*fv[0]
            for g in range(2, d+1):
                point[join("walks", d, "face", g)] += weight[I]*fv[g]
        if d < 3 or fv[d-1] < d+3:
            continue
        b = min(d, fv[d-1]-d)
        h = [sum((-1)**(k-j)*comb(k, j)*fv[k] for k in range(j, d+1)) for j in range(d+1)]
        assert h == h[::-1] and h[0] == 1
        for J in subsets(I):
            m = n-len(J)
            for i in range(d//2+1):
                if i != 1 or b == d:
                    point[class_key(n, m, d, b, i)] += weight[J]*(h[i]-(h[i-1] if i else 0))

    def value(row):
        return sum((point[k]*v for k, v in row.items()), zero)

    for key, expected in direct.items():
        assert value(count(n, *key)) == expected, key
    checks = Counter()
    for I in faces:
        d = n-len(I)
        if d < 2:
            continue
        Y = [W[I | {i}]-W[I] for i in range(len(walls)) if i not in I and I | {i} in W]
        m = len(Y)
        assert m == vectors[I][d-1]
        for q in range(d+3, m+1):
            for group in combinations(Y, q):
                assert (sum(group, zero)-price(d, q)*W[I]).sign() >= 0
                checks["subsets"] += 1
        if m >= 2*d or d == 2:
            slope, offset = affine(d)
            assert (sum(Y, zero)-(slope*m+offset)*W[I]).sign() >= 0
            checks["averaged"] += 1
        b = m-d
        if b >= 3 and d >= 4:
            g2 = comb(b, 2)-comb(m, 2)+vectors[I][d-2]
            c, k = intrinsic(n, d, b)
            assert (sum(Y, zero)-(c-k*g2)*W[I]).sign() >= 0
            checks["intrinsic"] += 1
    array = list(rows(n))
    for kind, tag, row in array:
        assert kind == "ge" and value(row).sign() >= 0, tag
    return dict(faces=len(faces), rows=len(array), variables=0, checks=dict(checks))
