"""Clearance and packing from one projected centre in every nontrivial face."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from . import compact_incenter_example
from .compact_angular_signs import combine, join

DESCRIPTION = "research/global_formulation/compact_angular_near_walls.md"
SUPPLEMENTS = (
    "research/global_formulation/compact_incenter_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/compact_endpoint_reach.md",
    "research/global_formulation/compact_inradius_moments.md",
    *("research/global_formulation/compact_angular_"+name for name in
      ("contact_floor.md", "groups.md", "omitted.md", "signs.py", "links.py", "weighted.md",
       "weighted.py", "walks.md")))

SMALL, NEAR = Q(1, 400), Q(1, 70)


def count(n, d, g):
    """Sum W_F f_g(F) over all d-faces, including the empty walk."""
    out = {}
    for m in range(d, n+1):
        a = comb(m-g, d-g)
        if m == n:
            out[join("face_units", n-g)] = a
        elif g >= 2:
            out[join("walks", m, "face", g)] = a
        else:
            out[join("walk_vertex", m)] = a if g == 0 else Q(a*m, 2)
    return out


def limits(d, g):
    """Maximum all-small and all-near g-face counts."""
    p = (d+2)//2
    return (comb(d+1, g+1)-comb(d-1, g+1),
            comb(d+2, g+2)-comb(p, g+2)-comb(d+2-p, g+2))


def class_key(n, m, d, b, i):
    prefix = () if m == n else ("walks", m)
    return join(*prefix, "link_g", d, b, i)


def by_surplus(n, d, g, large=None):
    """Price each surplus class >=3, taking the last class with its true g1."""
    a, b = limits(d, g)
    coeff = [sum(comb(j, g) for j in range(i, d-i+1)) for i in range(d//2+1)]
    result = {}
    for r in range(3, d+1):
        if large is not None and r == d:
            assert g == d-1
            slope, intercept = large
        else:
            # Always use the small threshold. Add the second layer in classes
            # where even the first two terms in the f-vector justify its cost.
            slope, intercept = SMALL, SMALL*a
            if coeff[0]+(r-1)*coeff[1] >= b:
                slope, intercept = NEAR, SMALL*a+(NEAR-SMALL)*b
        for m in range(d, n+1):
            for i, c in enumerate(coeff):
                if r < d and i == 1:
                    continue
                v = slope*c
                if i == 0:
                    v -= intercept
                    if r < d:
                        v += slope*(r-1)*coeff[1]
                if v:
                    result[class_key(n, m, d, r, i)] = v
    return result


def packing(d, t):
    """Two terms of the disjoint spherical cap bound at 1+h^2=t^2."""
    integral = Q(22, 7) if d % 2 == 0 else Q(2)
    for j in range(4 if d % 2 == 0 else 5, d+1, 2):
        integral *= Q(j-3, j-2)
    a = b = Q(0)
    for j, u in enumerate((1, Q(1, 2))):
        k = d-1+2*j
        p = Q(k, 2)
        c = u*(Q(70, 99) if k % 2 else Q(1))/(2**(k//2)*k*integral)
        term = c/t**(k+2)
        a += term*((1+p)*t*t-p)
        b += term*p
    # Decrease the slope and increase the subtracted constant.
    return (Q((10000*a)//b, 10000), -Q((-10000)//b, 10000))


def rows(n):
    assert n in (8, 9, 10)
    for d in range(2, n+1):
        faces = count(n, d, d)
        for g in range(d):
            scale = comb(n-g, d-g)
            inc = count(n, d, g)
            cost = combine((scale, count(n, g, g)), (-1, inc))
            a, b = limits(d, g)
            for tag, rate, bound in (("small", SMALL, SMALL*a),
                                     ("both", NEAR, SMALL*a+(NEAR-SMALL)*b)):
                yield "ge", join("near_walls", tag, d, g), combine(
                    (1, cost), (-rate, inc), (bound, faces))
            if d >= 3:
                yield "ge", join("near_walls_surplus", d, g), combine(
                    (1, cost), (-1, by_surplus(n, d, g)))
            # Mark one vertex of the g-face before summing.
            extra = (SMALL*(d-1)+(NEAR-SMALL)*max(0, d-8))/5
            yield "ge", join("near_walls_vertex", d, g), combine(
                (scale, count(n, g, 0)),
                (-comb(d, g)-extra*comb(d-1, g), count(n, d, 0)))
            if g != d-1:
                continue
            for j, (slope, intercept) in enumerate((
                    (Q(1, d), Q(2)), packing(d, Q(1)), packing(d, Q(3, 2)))):
                price = (by_surplus(n, d, g, (slope, intercept)) if d >= 3 else
                         combine((slope, inc), (-intercept, faces)))
                yield "ge", join("near_walls_large", d, j), combine((1, cost), (-1, price))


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
    # Each actual side uses the height difference in its parent, including
    # the parents whose side normals are not Coxeter roots.
    close = {}
    bins = defaultdict(Counter)
    for I in faces:
        d = n-len(I)
        if d < 2:
            continue
        Y = {i: W[I | {i}] for i in range(len(walls)) if I | {i} in W and i not in I}
        assert len(Y) == vectors[I][d-1]
        for level, t in enumerate((SMALL, NEAR)):
            close[I, level] = {i for i, y in Y.items() if (y-(1+t)*W[I]).sign() < 0}
            assert len(close[I, level]) <= d+1+level
    for G in faces:
        g = n-len(G)
        for I in subsets(G):
            if I == G or n-len(I) < 2:
                continue
            for level in (0, 1):
                if G-I <= close[I, level]:
                    bins[I, level][g] += 1
    for (I, level), counts in bins.items():
        for g, v in counts.items():
            assert v <= limits(n-len(I), g)[level]
    array = list(rows(n))
    assert len({tag for _, tag, _ in array}) == len(array)
    for kind, tag, row in array:
        assert kind == "ge" and row and value(row).sign() >= 0, tag
    return dict(rows=len(array), variables=0, faces=len(faces), vertices=len(vertices),
                centre=center, projected_faces=len(close)//2, checked_marginals=len(direct))
