"""Exact planar caps with a separate weight on every retained component."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_angular_retained_polar as marked
from .compact_angular_retained_polar import am, balance, curv, fm, join, pool, rp
from .compact_angular_model import cert, root

DESCRIPTION = "research/global_formulation/compact_angular_polygon_polar.md"
SUPPLEMENTS = tuple(sorted({*marked.SUPPLEMENTS, marked.DESCRIPTION,
    "research/global_formulation/compact_angular_retained_polar.py",
    "research/global_formulation/compact_angular_marked_turns.md",
    "research/global_formulation/compact_angular_census.py"}))
TRIALS = tuple(map(Q, (0, "1/16", "1/4", 1, 4)))


@lru_cache(None)
def price(s, D=None, i=None, j=None):
    """Outward lower intercept and upper loss coefficient in 2*w*P'."""
    if D is None:
        k = Q(0)
    elif D == am.BIG:
        k = (1+root(5))/4
    else:
        k = cert.data_at(D)[2][i][j]
    assert 0 <= k < 1 and s >= 0
    # Choose a rational value for tau/sqrt(1+s); the resulting tau
    # is a valid fixed lower bound for this entire tangent.
    u = root((1+k)/((1-k)*(1+s)))
    assert u > 0 and u*u*(1-k)*(1+s) <= 1+k
    bpi = u/((1+s)*(1+u*u))
    a = cert.floor((2*cert.atan(u)[0]+s*bpi)/cert.PI1)
    b = cert.ceil(bpi/cert.PI0)
    assert 0 < a <= 1 and b > 0
    return a, b


@lru_cache(None)
def outside(D, s):
    """Extra intercept over right angles, plus an upper cost per unit energy."""
    if D[1] == 1:
        return Q(0), Q(0)
    a0, _ = price(s)
    if D == am.BIG:
        a, b = price(s, D, 0, 1)
        return a-a0, b
    nodes = range(D[1])
    C, U = cert.Cpair(D)
    extra, coeff = Q(0), Counter()
    for i, j in combinations(nodes, 2):
        a, b = price(s, D, i, j)
        extra += a-a0
        L = fm.walks.principal(D, tuple(k for k in nodes if k not in (i, j)))[0]
        for p, q in combinations_with_replacement(nodes, 2):
            coeff[p, q] += b*(U[p][q]-L[p][q])
    assert extra >= 0 and all(C[p][q] > 0 for p, q in coeff)
    rate = cert.ceil(max(val/C[p][q] for (p, q), val in coeff.items()))
    assert all(rate*C[p][q] >= val for (p, q), val in coeff.items())
    return extra, rate


@lru_cache(None)
def fragments(D, deleted):
    keep = set(range(D[1]))-set(deleted)
    G = curv.weights(D)
    result = []
    while keep:
        path = [min(keep)]
        keep.remove(path[0])
        for i in path:
            for j in G[i]:
                if j in keep:
                    keep.remove(j)
                    path.append(j)
        T, = curv.split(G, path)
        result.append((pool(T), tuple(sorted(path))))
    return tuple(result)


def capacity(n, T, lam):
    r = n-2
    row = Counter(marked.capacity(r, T))
    if lam == 0:
        for U in curv.schema(r):
            if pool(U) == T:
                del row[join("face_single", r, U)]
    return row


def debits(n, lam, s):
    """Lower estimate for the total of twice the weighted probabilities."""
    a0, b0 = price(s)
    expressions = defaultdict(Counter)
    for c, types in am.scope(n, False).items():
        for D in types:
            m = n-D[1]
            nodes = range(D[1])
            others = [U for U in types if am.types_together(n, c, D, U)]
            count = balance.ordinary(n, c, D)
            if m >= 2:
                row = expressions[D]
                row[join("energy", c, D)] += comb(m, 2)*a0
                balance.add(row, count, lam*comb(m, 2)*a0)
                for U in others:
                    extra, loss = outside(U, s)
                    row[join("ordinary_pair", c, *sorted((D, U)))] += lam*extra
                    row[join("charge", c, D, U)] += extra
                    row[join("charge", c, U, D)] -= loss
                    row[join("retained_forward", c, U, D)] -= b0*(m-U[1])
            for d in (1, 2):
                if d >= D[1] or m < 2-d:
                    continue
                for removed in combinations(nodes, d):
                    if d == 1:
                        a, b = m*a0, b0
                        loss = Counter({join("axis", c, D, removed[0]): m})
                        for U in others:
                            loss[join("retained_forward", c, U, D)] += 1
                    else:
                        a, b = price(s, D, *removed)
                        loss = Counter({join("energy", c, D): 1})
                        keep = tuple(i for i in nodes if i not in removed)
                        lower = fm.walks.principal(D, keep)[0]
                        for p, q in combinations_with_replacement(keep, 2):
                            loss[join("wall", c, D, p, q)] -= (1+(p != q))*lower[p][q]
                    for T, J in fragments(D, removed):
                        row = expressions[T]
                        balance.add(row, marked.numerator(n, c, D, J), a)
                        balance.add(row, count, (lam-1)*a)
                        balance.add(row, loss, -b)
    assert set(expressions) == set(fm.types(n-2))
    return expressions


def rows(n):
    assert n in (8, 9, 10)
    for lam in (0, 1):
        for l, s in enumerate(TRIALS):
            for T, debit in sorted(debits(n, lam, s).items()):
                row = Counter()
                balance.add(row, capacity(n, T, lam), 2)
                balance.add(row, debit, -1)
                yield "ge", join("polygon_polar", lam, l, T), {k: v for k, v in row.items() if v}


def control(fixture):
    """Check the grouped prices against every actual release at the H8 incenter."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, _ = marked.sections.compact_incenter_example.center(sample)
    f, delta = [-dot(z, x) for x in walls], -dot(z, z)
    point = rp.control_point(fixture, sample)
    allowed = fm.types(8)
    observations = []
    faces = {}
    true = defaultdict(lambda: F(0))

    @lru_cache(None)
    def energy(L):
        C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
        return sum((C[a][b]*f[i]*f[j] for a, i in enumerate(L) for b, j in enumerate(L)), F(0))

    for I, p, norm in zip(vertices, rays, norms, strict=True):
        parts = am.match_components(I, G, allowed)
        owner = {}
        for index, (D, L) in enumerate(parts):
            for i, u in enumerate(L):
                owner[u] = index, D, i
            if D != am.BIG:
                for i, j in combinations_with_replacement(range(D[1]), 2):
                    point[join("wall", len(parts), D, i, j)] += f[L[i]]*f[L[j]]/2
        H2 = dot(z, p)*dot(z, p)/norm
        for x, y in combinations(I, 2):
            S = tuple(sorted(set(I)-{x, y}))
            if S not in faces:
                faces[S] = am.match_components(S, G, allowed)
                for T, L in faces[S]:
                    point[join("face_single", 6, T)] += delta
                    for key, orb in fm.orbits(T)[0].items():
                        point[fm.name(6, key)] += sum((f[L[i]]*f[L[j]]/2 for i, j in orb), F(0))
                    for lam in (0, 1):
                        true[lam, T] += lam*delta+energy(tuple(L))
                for i, j in combinations(S, 2):
                    if (G[i][j]*G[i][j]-2).sign() > 0:
                        point[fm.name(6, fm.BOND)] += energy((i, j))-(f[i]*f[i]+f[j]*f[j])/2
            h, D, i = owner[x]
            g, _, j = owner[y]
            label = (D, *sorted((i, j))) if h == g else ()
            R = H2-delta-energy(S)
            assert R.sign() >= 0
            for T, L in faces[S]:
                observations.append((T, label, energy(tuple(L)), R))
    checks = 0
    for lam in (0, 1):
        for s in TRIALS:
            direct = defaultdict(lambda: F(0))
            for T, label, e, R in observations:
                a, b = price(s, *label)
                direct[T] += a*(lam*delta+e)-b*R
            for T, debit in debits(8, lam, s).items():
                estimate = am.element_value(debit, point, F)
                cap = am.element_value(capacity(8, T, lam), point, F)
                assert (cap-true[lam, T]).sign() >= 0
                assert (direct[T]-estimate).sign() >= 0, (T, lam, s)
                assert (2*true[lam, T]-direct[T]).sign() >= 0
                checks += 1
    tests = list(rows(8))
    assert len(tests) == checks
    for kind, label, row in tests:
        assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, label
    return dict(rows=checks, vertices=len(vertices), polygons=len(faces),
                marked_corners=len(observations), exact_groups=checks)
