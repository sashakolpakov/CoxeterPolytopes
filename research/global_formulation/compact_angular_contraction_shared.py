"""Retain the same projected centre on every flag out of a given source face."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from . import compact_angular_contraction as base
from . import compact_incenter_example
from .compact_angular_contraction import am, curv, join, series

DESCRIPTION = "research/global_formulation/compact_angular_contraction_shared.md"
SUPPLEMENTS = (base.DESCRIPTION, *base.SUPPLEMENTS, series.DESCRIPTION,
               "research/global_formulation/compact_angular_contraction.py",
               "research/global_formulation/compact_angular_face_series.py",
               "research/global_formulation/data.py",
               "research/global_formulation/compact_incenter_example.py",
               "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py")


def types(k, S):
    return tuple(sorted(S+(curv.A1,)*(k-series.weight(S))))


@lru_cache(None)
def energy_factor(D):
    """Certify a lower bound on sum(f_i^2) / e_D by a positive row test."""
    if D in (curv.I6, curv.IINF):
        return Q(0)
    contacts = {3: Q(1, 2), 4: Q(707107, 10**6), 5: Q(809017, 10**6)}
    assert 2*contacts[4]**2 >= 1 and (4*contacts[5]-1)**2 >= 5
    graph = curv.weights(D)
    I = range(D[1])
    G = [[-contacts[graph[i][j]] if j in graph[i] else Q(i == j) for j in I] for i in I]
    A = [row+[Q(1)] for row in G]
    for i in I:
        p = A[i][i]
        assert p > 0
        A[i] = [x/p for x in A[i]]
        for j in I:
            if j != i:
                A[j] = [x-A[j][i]*y for x, y in zip(A[j], A[i], strict=True)]
    v = [row[-1] for row in A]
    assert min(v) > 0 and all(sum(G[i][j]*v[j] for j in I) == 1 for i in I)
    return Q(10**8//max(v), 10**8)


@lru_cache(None)
def lines(d, r):
    """Affine lower bounds in z=e_F/e_E, integrated in the contracted volume."""
    m = d+r
    b = Q(r-1, 2)
    a = Q(1, 4) if r <= 3 else min(Q(1, 4), (b-1)/(b+1))
    q = term = Q(d, m-1)
    for i in range(8):
        term *= a*Q(r-1+2*i, m+1+2*i)
        q += term
    if r <= 3:
        return ((q, 1-q),)
    slope = term = 2*b*d*(1-a)/((m-3)*(m-1))
    for i in range(8):
        term *= a*Q((r+1+2*i)*(i+2), (i+1)*(m+1+2*i))
        slope += term
    last = 2*b*(1-a)/(d+2)
    assert 0 < q < q+slope <= 1
    return ((q, slope), (1-last, last))


@lru_cache(None)
def exterior_sum(k, S, r):
    if k < r:
        return Q(0)
    return sum((b for (s, _), b in base.exterior(k, S).items() if s == k-r), Q(0))


@lru_cache(None)
def retained(k, merged, r):
    """Lower bound for the sum of P(E,F) e_F/e_E over all r-node releases."""
    assert merged == base.minimum_tag(merged) and 2 <= r < k
    A = types(k, merged)
    prices = []
    for i, D in enumerate(A):
        rest = series.monomial(A[:i]+A[i+1:])
        full = exterior_sum(k-D[1], rest, r)
        partial = comb(k-1, r)-comb(k-D[1], r)
        prices.append(full+energy_factor(D)*Q(partial, 2**r))
    bound = min(prices)
    assert 0 <= bound <= exterior_sum(k, merged, r)
    return bound


def old(n, k, S, s, singles):
    """Sum the actual coefficients of the parent over the prescribed targets."""
    return sum((B*base.integrated(n, k, S, s, U)
                for (j, U), B in base.exterior(k, S).items()
                if s == j and (not singles or not U)), Q(0))


def grouped(n, d, m, singles):
    """Choose a single valid comparison per merged source, including all tag refinements."""
    k, s, r = n-d, n-m, m-d
    groups = defaultdict(list)
    for S in series.indices(k):
        groups[base.minimum_tag(S)].append(S)
    result = {}
    changed = False
    for merged, group in groups.items():
        previous = {S: old(n, k, S, s, singles) for S in group}
        selected = previous
        # In the singleton-target row improve just the all-singleton source.
        if not singles or not merged:
            gain = retained(k, merged, r)
            for a, b in lines(d, r):
                trial = {}
                for S in group:
                    price = a*exterior_sum(k, S, r)+b*gain
                    trial[S] = Q((10**8*price)//1, 10**8)
                if all(trial[S] >= selected[S] for S in group):
                    selected = trial
        for S in group:
            if selected[S] != previous[S]:
                changed = True
            B = (base.exterior(k, S).get((s, ()), Q(0)) if singles else
                 exterior_sum(k, S, r))
            v = B-selected[S]
            assert v >= 0
            if v:
                result[join("div_volume", d, *S)] = v
    return result if changed else None


def rows(n):
    assert n in (8, 9, 10)
    for m in range(4, n):
        for d in range(2, m-1, 2):
            for singles in range(1+int(n-m >= 2)):
                row = grouped(n, d, m, singles)
                if row is None:
                    continue
                for j in range(d+2, m+1, 2):
                    k = n-j
                    for S in series.indices(k):
                        B = (base.exterior(k, S).get((n-m, ()), Q(0)) if singles else
                             exterior_sum(k, S, m-j))
                        if B:
                            row[join("div_volume", j, *S)] = (-1)**((j-d)//2)*B
                assert min(row.values()) < 0 < max(row.values())
                yield "ge", join("contraction_shared", m, d, singles), row


def control(fixture):
    """Reconstruct unshifted volume sums and check the common-height charges in H8."""
    n = 8
    sample = fixture.example()
    field, _, dot, walls, G, vertices, *_ = sample
    z, center = compact_incenter_example.center(sample)
    f = [-dot(z, w) for w in walls]
    allowed = sorted({D for group in am.scope(n, False).values() for D in group})
    support = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    census, volumes, data = Counter(), Counter(), {}
    checks = flags = 0
    energies = {}
    for I in sorted(support, key=len):
        parts = am.match_components(I, G, allowed)
        A = tuple(sorted(D for D, _ in parts))
        k = len(I)
        S = series.monomial(A)
        census[k, S] += 1
        for (s, U), price in series.direct_angles(A).items():
            if (n-s) % 2 == 0:
                volumes[s, U] += (-1)**(n-k+(n-s)//2)*price
        if k > n-2:
            continue
        C = fixture.inverse([[G[a][b] for b in I] for a in I], field) if I else []
        energies[I] = sum((f[a]*C[x][y]*f[b] for x, a in enumerate(I)
                           for y, b in enumerate(I)), field(0))
        if k < 3 or (n-k) % 2:
            continue
        assert S == base.minimum_tag(S)
        energy = field(0)
        lower = defaultdict(lambda: field(0))
        intact = defaultdict(lambda: field(0))
        components = {}
        for i, (D, nodes) in enumerate(parts):
            e = energies[tuple(sorted(nodes))]
            components[frozenset(nodes)] = e
            single = sum((f[a]*f[a]/2 for a in nodes), field(0))
            assert (single-e*energy_factor(D)).sign() >= 0
            energy += e
            other = series.monomial(tuple(T for j, (T, _) in enumerate(parts) if i != j))
            for r in range(2, k):
                partial = comb(k-1, r)-comb(k-D[1], r)
                intact[r] += e*exterior_sum(k-D[1], other, r)
                lower[r] += single*Q(partial, 2**r)
        assert energy == energies[I]
        partials = defaultdict(lambda: field(0))
        for J in series.subset_counts(I):
            r = k-len(J)
            if 2 <= r < k:
                keep = frozenset(J)
                rest = energies[J]-sum((v for A, v in components.items() if A <= keep), field(0))
                assert rest.sign() >= 0
                partials[r] += rest/(2**r)
                flags += 1
        for r in range(2, k):
            assert (partials[r]-lower[r]).sign() >= 0
            assert (intact[r]+lower[r]-energy*retained(k, S, r)).sign() >= 0
            checks += 1
    identity = Counter()
    for k in range(0, n+1, 2):
        d = n-k
        for S in series.indices(k):
            V = volumes[k, S]
            assert V >= 0 and bool(V) == bool(census[k, S])
            if d:
                data[join("div_volume", d, *S)] = V
            for key, B in base.exterior(k, S).items():
                identity[key] += (-1)**(d//2)*B*V
    assert {key: v for key, v in identity.items() if v} == dict(census)
    tests = list(rows(n))
    assert tests and len({tag for _, tag, _ in tests}) == len(tests)
    strict = 0
    for kind, tag, row in tests:
        assert kind == "ge" and set(row) <= data.keys()
        slack = series.value(row, data)
        assert slack >= 0, tag
        strict += int(slack > 0)
    return dict(rows=len(tests), variables=0, strict=strict, center=center, faces=len(support),
                checked_retention=checks, partial_flags=flags, exterior_identity=True)
