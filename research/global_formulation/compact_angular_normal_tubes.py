"""Disjoint normal sectors at ridges with a common exceptional support."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_divergence as div
from . import compact_angular_radial_flux as radial
from .compact_angular_face_series import am, combine, curv, join

series, cert = div.series, am.cert
DESCRIPTION = "research/global_formulation/compact_angular_normal_tubes.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    div.DESCRIPTION, *div.SUPPLEMENTS, series.DESCRIPTION, *series.SUPPLEMENTS,
    radial.DESCRIPTION, *radial.SUPPLEMENTS,
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/data.py",
    *("research/global_formulation/compact_angular_"+name for name in (
        "divergence.py", "radial_flux.py", "curvature.py", "model.py", "model.md", "signs.py",
        "areas.md", "surplus.md", "contact_floor.md")))))
F4, H4, E8 = ("F", 4), ("H", 4), ("E", 8)
ANCHORS = (F4, H4, E8)


@lru_cache(None)
def factors(m, T, i, j):
    """Downward enclosures of the volume and both radial correction factors."""
    assert T in ANCHORS and 2 <= m <= 8 and not m % 2
    h = div.cosine(T, i, j)[1]
    assert 0 < h < 1
    theta = 2*cert.atan(cert.root((1-h)/(1+h)))[0]
    angle = theta/(2*cert.PI1)
    radius = cert.root(2) if T == E8 else (1+cert.root(5))/2
    def integral(k):
        return (m-1)*(radius**k-1)/k
    loss = theta**2/12-theta**4/360
    a, b, c = (integral(m-j) for j in (1, 3, 5))
    assert a > b > c > 0 and 0 < loss < 1
    prices = tuple(cert.floor(angle*x, 10**12) for x in (a, a-b, loss*(b-c)))
    assert min(prices) > 0
    return prices


def channels(n, m):
    """For each target collect the price by ridge type and surviving branches."""
    out = defaultdict(Counter)
    for S in series.indices(n-m+2):
        for a, T in enumerate(S):
            if T not in ANCHORS:
                continue
            outside = S[:a]+S[a+1:]
            for i, j in combinations(range(T[1]), 2):
                branches = div.deletion(T, (i, j))
                U = series.monomial(outside+branches)
                assert series.weight(U) <= n-m
                for k, v in enumerate(factors(m, T, i, j)):
                    out[U][S, branches, k] += v
    return out


def families(r, U, branches):
    """Fractions of completions selected by a common physical component."""
    counts = Counter(U)
    counts[curv.A1] += r-series.weight(U)
    options = {A: Counter(A) for A in branches}
    assert all(C <= counts for C in options.values())
    # E8 also separates from disjoint rank-four components by ambient rank.
    assert r <= 8
    large = {A for A in options if series.weight(A) == 6}
    small = [C for A, C in options.items() if A not in large]
    universal = {A for A, C in options.items()
                 if A in large or all(not (C+B <= counts) for B in small)}
    if len(universal) == len(options):
        yield "all", dict.fromkeys(options, Q(1))
        return
    for D, k in sorted(counts.items()):
        selected = [C for C in small if C[D]]
        if not selected:
            continue
        intersect = all(not (C+B <= counts) for C in selected for B in selected)
        shares = {}
        for A, C in options.items():
            share = Q(1) if A in universal or (C[D] and intersect) else Q(C[D], k)
            if share:
                shares[A] = share
        if shares:
            yield join("mark", D), shares


def rows(n):
    assert n in (8, 9, 10)
    counts = series.transfers(n, False)
    for m in range(2, n-1, 2):
        r = n-m
        for U, costs in sorted(channels(n, m).items()):
            dest = {join("div_volume", m, *U): 1}
            seen = set()
            for label, shares in families(r, U, sorted({A for _, A, _ in costs})):
                rates = Counter()
                for (S, A, k), x in costs.items():
                    if A in shares:
                        rates[S, k] += x*shares[A]
                key = tuple(sorted(rates.items()))
                if key in seen:
                    continue
                seen.add(key)
                terms = [(-x, counts[n, S, 0] if m == 2 else {join("div_volume", m-2, *S): 1})
                         for (S, k), x in key if k == 0]
                assert terms
                yield "ge", join("sector", label, m, *U), combine((1, dest), *terms)
                radial_terms = [(1, dest), (-1, {join("div_energy", m, *U): 1})]
                for (S, k), x in key:
                    if m == 2:
                        if k == 2:
                            radial_terms.append((-x, counts[n, S, 0]))
                    else:
                        V, E, J = (join("div_"+t, m-2, *S) for t in ("volume", "energy", "second"))
                        radial_terms.append((-x, ({V: 1, E: -1}, {E: 1, J: -1}, {J: 1})[k]))
                yield "ge", join("sector_radial", label, m, *U), combine(*radial_terms)


def control(fixture):
    """Use the unshifted angle totals of the actual H8 and check all local gaps."""
    n = 8
    F, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    data, volumes, census = Counter(), Counter(), Counter()
    for mu in series.indices(n):
        data[series.column(n, mu)] = Q(0)
    supports = {}
    for I in sorted(faces):
        pieces = am.match_components(I, G, types)
        diagram = tuple(sorted(T for T, _ in pieces))
        r, S = len(I), series.monomial(diagram)
        census[n-r, S] += 1
        for (s, U), x in series.direct_angles(diagram).items():
            if (n-s) % 2 == 0:
                volumes[n-s, U] += (-1)**(n-r+(n-s)//2)*x
        if r == n:
            for mu in series.subset_counts(S):
                data[series.column(n, mu)] += 1/series.scale(mu)
            for T, nodes in pieces:
                if T in ANCHORS:
                    supports[tuple(sorted(nodes))] = T
    for m in range(0, n+1, 2):
        for S in series.indices(n-m):
            V = volumes[m, S]
            assert V >= 0 and bool(V) == bool(census[m, S])
            if m:
                data[join("div_volume", m, *S)] = V
                E, J = radial.radial_mixture(m, V, census[m, S])
                data[join("div_energy", m, *S)] = E
                data[join("div_second", m, *S)] = J
            else:
                assert V == census[0, S]
    # The stored simple roots have square two. Eliminate their raw Gram,
    # then divide the removed square by two to use unit wall normals.
    phi = (F(1)+F(0, 1))/2
    contacts = 0
    for I, T in supports.items():
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F)
        for h in range(len(G)):
            if h in I or not any(G[h][i].sign() for i in I):
                continue
            b = sum((G[h][i]*C[a][l]*G[j][h] for a, i in enumerate(I)
                     for l, j in enumerate(I)), F(0))/2
            assert (b-1-(1 if T == E8 else phi)).sign() >= 0
            contacts += 1
    tests = list(rows(n))
    positive = 0
    for kind, tag, row in tests:
        assert kind == "ge" and set(row) <= data.keys()
        slack = series.value(row, data)
        assert slack >= 0, tag
        positive += int(slack > 0)
    return dict(rows=len(tests), variables=0, positive=positive, faces=len(faces),
                radial_fixture="auxiliary_ball_mixture_with_actual_volumes",
                exceptional_supports=len(supports), contact_bounds=contacts)
