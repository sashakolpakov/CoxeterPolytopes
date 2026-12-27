"""Second radial moments, and a shared charge on the two sides of every ridge."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_divergence as div
from .compact_angular_face_series import am, combine, curv, join
from . import compact_angular_face_series as series

DESCRIPTION = "research/global_formulation/compact_angular_radial_flux.md"
SUPPLEMENTS = (div.DESCRIPTION, *div.SUPPLEMENTS,
               "research/global_formulation/compact_angular_divergence.py",
               "research/global_formulation/compact_angular_face_series.py")
RADII = (Q(1), Q(17, 16), Q(9, 8), Q(5, 4), Q(3, 2), Q(2), Q(3), Q(4))


@lru_cache(None)
def ball(d, u):
    """Normalized integrals of 1, sech^2 and sech^4 out to cosh radius u."""
    assert d in (2, 4, 6, 8, 10) and u >= 1
    b = d//2-1
    scale = Q(d*comb(d, d//2), 2**d)

    def integral(j):
        assert j % 2 == 0
        return (u**(j+1)-1)/(j+1)

    vals = tuple(scale*sum((-1)**(b-i)*comb(b, i)*integral(2*i-2*j)
                           for i in range(b+1)) for j in range(3))
    assert vals[0] >= vals[1] >= vals[2] >= 0
    assert vals[1]-vals[0]/u**2 == div.excess(d, u)
    return vals


@lru_cache(None)
def slope(d, u):
    if u == 1:
        return Q(1)
    v, e, j = ball(d, u)
    y = 1/u**2
    b = (j-y*e)/(e-y*v)
    assert y < b < 1 and j == (y+b)*e-y*b*v
    assert (d-3)*e+3*j == y*((d-1)*v+e)
    return b


def caps(m, r, S):
    """Upper bound the sum of sqrt(1+k) over the same pairs as div.channels."""
    types = S+(curv.A1,)*(r-series.weight(S))
    nodes = [(h, i) for h, T in enumerate(types) for i in range(T[1])]
    result = Counter()
    for i, j in combinations(range(r), 2):
        a, p = nodes[i]
        b, q = nodes[j]
        U = series.monomial(tuple(D for h, T in enumerate(types) for D in div.deletion(
            T, tuple(t for g, t in (nodes[i], nodes[j]) if g == h))))
        k = div.cosine(types[a], p, q)[1] if a == b else Q()
        result[U] += am.cert.root(1+k, True)
    assert set(result) == {U for U, *_ in div.channels(m, r, S)}
    return {U: am.cert.ceil(v, 10**7) for U, v in result.items()}


def extension(n):
    assert n in (8, 9, 10)
    cols, rows = [], []
    counts = series.transfers(n, False)
    incoming = defaultdict(dict)
    allocated = defaultdict(Counter)
    for m in range(2, n+1, 2):
        r = n-m
        for S in series.indices(r):
            tag = join(m, *S)
            V, E, J = (join("div_"+s, tag) for s in ("volume", "energy", "second"))
            cols.append(J)
            rows.append(("ge", join("radial_order", tag), {E: 1, J: -1}))
            for i, u in enumerate(RADII):
                y, b = 1/u**2, slope(m, u)
                rows.append(("ge", join("radial_ray", tag, i), {J: 1, E: -y-b, V: y*b}))
                if i:
                    _, e, j = ball(m, u)
                    assert j-y*e > 0
                    rows.append(("ge", join("radial_ball", tag, i),
                                 combine((1, {J: -1, E: y}), (j-y*e, counts[r, S, m]))))
            if m >= 4:
                c, q = m-3, 2*div.PI_LO/(m-1)
                assert incoming[tag] and allocated[tag]
                for i, u in enumerate(RADII):
                    y = 1/u**2
                    p = c*(c+2)/(c+2-2*y)**2
                    a = c-4*c*y*y/(c+2-2*y)**2
                    demand = {V: (m-1)*a, E: a+2*c*p, J: 6*p}
                    rows.append(("ge", join("radial_demand", tag, i),
                                 combine((1, incoming[tag]), (-q, demand))))
                share = Q(c, c+2)
                rows.append(("ge", join("radial_blend", tag),
                             combine((share, incoming[tag]), (1-share, allocated[tag]),
                                     (-q, {V: c*(m-1), E: 3*c, J: 6}))))
            if r < 2:
                continue
            ceilings = caps(m, r, S)
            for U, joint, _ in div.channels(m, r, S):
                target = join(m+2, *U)
                key = join(tag, "to", target)
                flux = join("div_flux", key)
                incoming[target][flux] = 1
                price = {join("div_axis", tag, i): a for i, a in enumerate(joint) if a}
                allocated[target].update(price)
                for i in range(1, 5):
                    t = Q(i, 4)
                    w = t*t/(m-1)
                    alpha = (1-w)/(1+w)**2
                    beta = ceilings[U]*t*w/(1+w)**2
                    for k, h in enumerate((Q(1, 2), Q(1))):
                        v = 1/(h*(1+h)**2)
                        second = {V: h-v*h**4, E: 1/h+2*v*h*h, J: -v}
                        rows.append(("ge", join("radial_cap", key, i, k),
                                     combine((alpha, price), (beta, second), (-1, {flux: 1}))))
    assert set(incoming) == {join(m, *S) for m in range(4, n+1, 2)
                             for S in series.indices(n-m)}
    return cols, rows


def radial_mixture(m, mass, count):
    """An auxiliary rational distribution of radii realizing the actual volume."""
    assert mass >= 0 and bool(mass) == bool(count)
    if not mass:
        return Q(), Q()
    lo, hi = Q(1), Q(2)
    while ball(m, hi)[0]*count < mass:
        hi *= 2
    for _ in range(10):
        mid = (lo+hi)/2
        if ball(m, mid)[0]*count < mass:
            lo = mid
        else:
            hi = mid
    a, b = ball(m, lo), ball(m, hi)
    x = (mass-a[0]*count)/(b[0]-a[0])
    assert 0 <= x <= count and x*b[0]+(count-x)*a[0] == mass
    return tuple(x*b[i]+(count-x)*a[i] for i in (1, 2))


def control(fixture):
    """Independent eight-dimensional volumes and a compatible assignment on the flux rows."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    data, volumes, census = Counter(), Counter(), Counter()
    for I in faces:
        A = tuple(sorted(T for T, _ in am.match_components(I, G, types)))
        r, S = len(I), series.monomial(A)
        census[n-r, S] += 1
        for mu in series.subset_counts(S):
            data[series.column(r, mu)] += 1/series.scale(mu)
        for (s, U), x in series.direct_angles(A).items():
            if (n-s) % 2 == 0:
                volumes[n-s, U] += (-1)**(n-r+(n-s)//2)*x
    old, old_rows = div.extension(n)
    cols, rows = extension(n)
    fluxes = {k for k in old if k.startswith("div_flux_")}
    for m, r, S, tag, signed in div.volume_table(n):
        V = volumes[m, S]
        assert series.value(signed, data) == V
        E, J = radial_mixture(m, V, census[m, S])
        data[join("div_volume", tag)] = V
        data[join("div_energy", tag)] = E
        data[join("div_second", tag)] = J
        if r >= 2:
            for i in range(r):
                data[join("div_axis", tag, i)] = E/r
    limits = {}
    for kind, label, row in old_rows+rows:
        if label.startswith(("div_joint_", "div_sine_", "div_tangent_", "radial_cap_")):
            k, = fluxes.intersection(row)
            assert row[k] == -1 and data[k] == 0
            value = series.value(row, data)
            limits[k] = min(value, limits.get(k, value))
    assert set(limits) == fluxes
    data.update(limits)
    assert all(x in data and data[x] >= 0 for x in old+cols)
    for kind, label, row in old_rows+rows:
        value = series.value(row, data)
        assert value == 0 if kind == "eq" else value >= 0, (label, value)
    return dict(variables=len(cols), rows=len(rows), parent_divergence_rows=len(old_rows),
                faces=len(faces), channels=len(fluxes), actual_integrals_evaluated=False,
                auxiliary_witness="two rational ball radii per nonempty class with exact volumes")
