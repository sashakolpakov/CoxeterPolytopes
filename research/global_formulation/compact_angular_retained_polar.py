"""Price the unique maximum separately for each connected retained mark."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt

from . import compact_angular_contact_balance as balance
from . import compact_angular_polar_sections as sections
from .compact_angular_links import choose
from .compact_angular_polar_sections import am, curv, fm, join, polar, pool, rp

DESCRIPTION = "research/global_formulation/compact_angular_retained_polar.md"
SUPPLEMENTS = tuple(sorted({*sections.SUPPLEMENTS, sections.DESCRIPTION,
    "research/global_formulation/compact_angular_polar_sections.py",
    "research/global_formulation/compact_angular_contact_balance.py",
    "research/global_formulation/compact_angular_walks.py",
    "research/global_formulation/compact_angular_links.py",
    "research/global_formulation/compact_angular_curvature.py"}))
TRIALS = (0, 8, 70, None)
GRID = 512


@lru_cache(None)
def outside(m, h, j):
    """Lower bound the mean multiplier on a j-subset of m outside nodes."""
    assert 0 <= h <= m and (h > 0 or m == 0) and 0 <= j <= m
    return sum(Q(comb(m-h, ell)*choose(m-s, j-s), 3**ell * comb(m, j))
               for ell in range(m-h+1) for s in (min(2*ell, m),))


@lru_cache(None)
def marks(D):
    """Group all released sets by the exact marked component J they leave."""
    G = curv.weights(D)
    marks = {}
    for J in fm.walks.connected(G):
        T, = curv.split(G, J)
        mandatory = set().union(*(G[i] for i in J))-set(J)
        free = set(G)-set(J)-mandatory
        charges = Counter()
        for optional in fm.walks.subsets(free):
            L = tuple(sorted(mandatory.union(optional)))
            charges[len(L), polar.factor(D, L)] += 1
        marks[J] = pool(T), len(mandatory), charges
    return marks


@lru_cache(None)
def capacity(r, T):
    """Upper enclosure of the weighted number of marks in rank r."""
    row = Counter({join("face_single", r, U): 1 for U in curv.schema(r) if pool(U) == T})
    assert row and T[1] <= r
    if T == am.BIG:
        row[fm.name(r, (T, 0, 0))] += 1
        row[fm.name(r, fm.BOND)] += 1
        for key, a in fm.kernel(r, 0, 0).items():
            assert key[0][0] == "H"
            row[fm.name(r, key)] -= a
    else:
        upper = am.cert.Cpair(T)[1]
        for key, orbit in fm.orbits(T)[0].items():
            row[fm.name(r, key)] += am.cert.ceil(max((1+(i != j))*upper[i][j] for i, j in orbit))
    return row


def numerator(n, c, D, J):
    row = Counter(balance.ordinary(n, c, D))
    if D == am.BIG:
        row[join("energy", c, D)] += 1
        if len(J) == 1:
            row[join("axis", c, D, 1-J[0])] -= 1
    else:
        C = fm.walks.principal(D, J)[0]
        for i, j in combinations_with_replacement(J, 2):
            assert C[i][j] >= 0
            row[join("wall", c, D, i, j)] += (1+(i != j))*C[i][j]
    return row


@lru_cache(None)
def proxy(D):
    if D is None:
        return Q(0)
    if D == am.BIG:
        return Q(11)
    return sum(map(sum, fm.walks.principal(D, tuple(range(D[1])))[0]))


def contacts(n, c, D, T):
    m = n-D[1]
    size = proxy(D) + m + 2*(m-c+1)
    weight = proxy(T)
    assert size > 0
    return tuple(Q(1) if u is None else min(Q(1), (u+weight)/(u+size)) for u in TRIALS)


@lru_cache(None)
def tangent(q, eta, y):
    assert 2 <= q <= 10 and 1 <= eta <= 2**(q-1) and 0 <= y <= 1
    a = 4*polar.rounded(q, eta)-1
    assert a > 0 and (1+a)**(q-1)*eta**2 >= 4**(q-1)
    u = y/(y+a)
    t = Q(isqrt(GRID**2*u.numerator//u.denominator), GRID)
    b = Q(q-1, 2)
    return t**(q-1)*(1+b*(1-t*t)), b*a*t**(q+1)


def proper(n, q):
    r = n-q
    out = {(T, l): Counter({s: 2*a for s, a in capacity(r, T).items()})
           for T in fm.types(r) for l in range(len(TRIALS))}
    for c, types in am.scope(n, False).items():
        for D in types:
            m = n-D[1]
            for J, (T, mandatory, costs) in marks(D).items():
                k = choose(n-len(J)-mandatory, q-mandatory)
                if not k:
                    continue
                prices = Counter()
                for (i, eta), copies in costs.items():
                    if 0 <= q-i <= m:
                        prices[eta*outside(m, c-1, q-i)] += copies*comb(m, q-i)
                assert sum(prices.values()) == k
                N = numerator(n, c, D, J)
                for l, y in enumerate(contacts(n, c, D, T)):
                    s, d = Q(0), Q(0)
                    for eta, mult in prices.items():
                        x, z = tangent(q, eta, y)
                        s += mult*x
                        d += mult*z
                    row = out[T, l]
                    balance.add(row, N, -s)
                    row[join("copies", c, D)] += d
    return out


def chamber(n):
    out = {l: Counter({balance.UNIT: 2}) for l in range(1, len(TRIALS))}
    for c, types in am.scope(n, False).items():
        for D in types:
            d = D[1]
            ratio = 2**d*polar.polar(D)/Q(4, 3)**(d-1)
            assert ratio >= 1
            share = Q(d-1, n-c) if c < n else Q(1, n)
            theta = (ratio-1+share)/ratio
            if not theta:
                continue
            eta = Q(4, 3)**(n-c)*ratio
            N = balance.ordinary(n, c, D)
            for l, y in enumerate(contacts(n, c, D, None)):
                if not l:
                    continue
                s, dprice = tangent(n, eta, y)
                balance.add(out[l], N, -theta*s)
                out[l][join("copies", c, D)] += theta*dprice
    return out


def rows(n):
    assert n in (8, 9, 10)
    for q in range(2, n):
        for (T, l), row in proper(n, q).items():
            yield "ge", join("retained_polar", q, T, l), {s: a for s, a in row.items() if a}
    for l, row in chamber(n).items():
        yield "ge", join("retained_polar", n, l), {s: a for s, a in row.items() if a}


def control(fixture):
    """Compute face capacities and incidence energies directly on the H8 chamber."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, _, _, _ = sample
    z, _ = sections.compact_incenter_example.center(sample)
    f = [-dot(z, x) for x in walls]
    delta = -dot(z, z)
    point = rp.control_point(fixture, sample)
    point[balance.UNIT] = delta
    faces = {frozenset(J) for I in vertices for J in fm.walks.subsets(I)}
    exact = defaultdict(lambda: F(0))
    allowed = fm.types(8)

    @lru_cache(None)
    def energy(L):
        C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
        return sum((C[a][b]*f[i]*f[j] for a, i in enumerate(L) for b, j in enumerate(L)), F(0))

    incidents = defaultdict(lambda: F(0))
    for I in faces:
        r = len(I)
        if not 1 <= r <= 6 and r != 8:
            continue
        pieces = am.match_components(I, G, allowed)
        c = len(pieces)
        for T, nodes in pieces:
            L = tuple(nodes)
            if r == 8:
                for J in marks(T):
                    incidents[c, T, J] += delta+energy(tuple(L[i] for i in J))
                if T != am.BIG:
                    for i, j in combinations_with_replacement(range(len(L)), 2):
                        point[join("wall", c, T, i, j)] += f[L[i]]*f[L[j]]/2
                continue
            exact[r, T] += delta+energy(L)
            point[join("face_single", r, T)] += delta
            for key, orbit in fm.orbits(T)[0].items():
                point[fm.name(r, key)] += sum((f[L[i]]*f[L[j]]/2 for i, j in orbit), F(0))
        if r < 8:
            for i, j in combinations(I, 2):
                if (G[i][j]*G[i][j]-2).sign() > 0:
                    point[fm.name(r, fm.BOND)] += energy((i, j))-(f[i]*f[i]+f[j]*f[j])/2
    for (r, T), a in exact.items():
        assert (am.element_value(capacity(r, T), point, F)-a).sign() >= 0
    for (c, D, J), a in incidents.items():
        b = am.element_value(numerator(8, c, D, J), point, F)
        assert b.sign() > 0 and (a-b).sign() >= 0
    tests = list(rows(8))
    for kind, label, row in tests:
        assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, label
    return dict(rows=len(tests), vertices=len(vertices), faces=len(faces),
                capacities=len(exact), marked_incidence_classes=len(incidents))
