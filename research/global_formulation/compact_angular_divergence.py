"""Common normal energies and ridge fluxes of all even faces."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, prod

from . import compact_angular_face_series as series
from .compact_angular_face_series import am, combine, curv, join

DESCRIPTION = "research/global_formulation/compact_angular_divergence.md"
SUPPLEMENTS = (series.DESCRIPTION, curv.DESCRIPTION, am.cert.DESCRIPTION,
               "research/global_formulation/compact_angular_face_series.py",
               "research/global_formulation/compact_angular_dual.py",
               "research/global_formulation/compact_distances.py")
RADII = (Q(1), Q(33, 32), Q(17, 16), Q(9, 8), Q(5, 4), Q(3, 2), Q(2), Q(3), Q(4), Q(8))
PI_LO = Q(314159, 100000)
assert PI_LO < am.cert.PI0


@lru_cache(None)
def excess(m, u):
    """2 omega_(m-1)/omega_m times the polynomial ball integral."""
    assert 2 <= m <= 10 and m % 2 == 0 and u >= 1
    b = m//2-1
    def integral(j):
        return (u**(j+1)-1)/(j+1)
    v = sum((-1)**(b-i)*comb(b, i)*(integral(2*i-2)-integral(2*i)/u**2)
            for i in range(b+1))
    v *= prod(Q(j-1, j-2) for j in range(4, m+1, 2))
    assert v >= 0 and (m != 2 or v == (1-1/u)**2)
    return v


@lru_cache(None)
def cosine(T, i, j):
    if i == j:
        return Q(1), Q(1)
    if T in (curv.I6, curv.IINF):
        return am.cert.root(3)/2, Q(1)
    if T == curv.I5:
        return (1+am.cert.root(5))/4, (1+am.cert.root(5, True))/4
    _, _, low, high, _ = am.cert.data_at(T)
    return low[i][j], high[i][j]


@lru_cache(None)
def deletion(T, removed):
    if not removed:
        return (T,)
    return curv.split(curv.weights(T), [i for i in range(T[1]) if i not in removed])


def channels(m, r, S):
    """Return all deletion targets with upper prices for the same source."""
    types = S+(curv.A1,)*(r-series.weight(S))
    nodes = [(h, i) for h, T in enumerate(types) for i in range(T[1])]
    assert len(nodes) == r
    K = [[Q(i == j) for i in range(r)] for j in range(r)]
    w = defaultdict(Counter)
    caps = defaultdict(Counter)
    c = m-1  # target dimension d=m+2
    for i, j in combinations(range(r), 2):
        a, p = nodes[i]
        b, q = nodes[j]
        U = series.monomial(tuple(D for h, T in enumerate(types)
                                  for D in deletion(T, tuple(t for g, t in (nodes[i], nodes[j])
                                                             if g == h))))
        l, h = cosine(types[a], p, q) if a == b else (Q(), Q())
        assert 0 <= l <= h <= 1
        K[i][j] = K[j][i] = h
        half = am.cert.root((1-l)/(1+l), True)
        w[U][i] += half
        w[U][j] += half
        sine = Q(1, 2) if h == 1 else am.cert.root(1-l*l, True)
        # g(t) = c*sine*t/(c+(1-h)t). Use tangents at zero and one.
        caps[U][0] += sine
        caps[U][1] += c*c*sine/(c+1-h)**2
        caps[U][2] += c*(1-h)*sine/(c+1-h)**2
    up = lambda x: am.cert.ceil(x, 10**7)
    for U in sorted(w):
        joint = tuple(up(sum(K[j][i]*weight for i, weight in w[U].items()))
                      for j in range(r))
        yield U, joint, tuple(up(caps[U][i]) for i in range(3))


def volume_table(n):
    angular = series.transfers(n, True)
    for m in range(2, n+1, 2):
        r = n-m
        for S in series.indices(r):
            tag = join(m, *S)
            signed = combine(*[((-1)**(k+m//2), angular.get((r, S, k), {}))
                               for k in range(m+1)])
            yield m, r, S, tag, signed


def extension(n):
    assert n in (8, 9, 10)
    cols, rows, incoming = [], [], defaultdict(dict)
    joint_in = defaultdict(Counter)
    counts = series.transfers(n, False)
    for m, r, S, tag, signed in volume_table(n):
        V, E = join("div_volume", tag), join("div_energy", tag)
        cols.extend([V, E])
        rows.append(("eq", join("div_signed", tag), combine((1, {V: 1}), (-1, signed))))
        for j, u in enumerate(RADII):
            row = combine((1, {V: 1/u**2, E: -1}), (excess(m, u), counts[r, S, m]))
            rows.append(("ge", join("div_ball", tag, j), row))
        if m >= 4:
            c, q, share = m-3, 2*PI_LO/(m-1), Q(m-3, m-1)
            for j in range(5):
                t = Q(j, 4)
                # The first t=0 bound already implies the basic flux row.
                demand = {V: q*(c*(m-1)-6*share*t*t),
                          E: q*(c+2*share*c+12*share*t)}
                rows.append(("ge", join("div_in", tag, j),
                             combine((1, incoming[tag]), (-1, demand))))
                demand = {V: q*(c*(m-1)-6*t*t), E: q*(3*c+12*t)}
                rows.append(("ge", join("div_blend", tag, j),
                             combine((share, incoming[tag]), (1-share, joint_in[tag]),
                                     (-1, demand))))
        if r < 2:
            continue
        y = [join("div_axis", tag, i) for i in range(r)]
        cols.extend(y)
        rows.append(("eq", join("div_allocation", tag), {**dict.fromkeys(y, 1), E: -1}))
        for U, joint, (zero, slope, offset) in channels(m, r, S):
            target = join(m+2, *U)
            key = join(tag, "to", target)
            flux = join("div_flux", key)
            cols.append(flux)
            incoming[target][flux] = 1
            prices = {v: p for v, p in zip(y, joint, strict=True) if p}
            joint_in[target].update(prices)
            rows.append(("ge", join("div_joint", key), {**prices, flux: -1}))
            rows.append(("ge", join("div_sine", key), {E: zero, flux: -1}))
            tangent = {E: slope, flux: -1}
            if offset:
                tangent[V] = offset
                rows.append(("ge", join("div_tangent", key), tangent))
    assert set(incoming) == {join(m, *S) for m in range(4, n+1, 2)
                             for S in series.indices(n-m)}
    return cols, rows


def control(fixture):
    """Check the ordinary data and exhibit an auxiliary rational assignment."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    diagrams = {I: tuple(sorted(T for T, _ in am.match_components(I, G, types))) for I in faces}
    data, volume, census, flags = Counter(), Counter(), Counter(), Counter()
    for I, A in diagrams.items():
        r, S = len(I), series.monomial(A)
        census[n-r, S] += 1
        for mu in series.subset_counts(S):
            data[series.column(r, mu)] += 1/series.scale(mu)
        for (s, U), x in series.direct_angles(A).items():
            if (n-s) % 2 == 0:
                volume[n-s, U] += (-1)**(n-r+(n-s)//2)*x
        if 2 <= n-r <= n-2 and (n-r) % 2 == 0:
            for J in combinations(I, r-2):
                flags[n-r, S, series.monomial(diagrams[J])] += 1
    totals = Counter()
    for m, r, S, tag, signed in volume_table(n):
        V = volume[m, S]
        assert V == series.value(signed, data) and V >= 0
        assert bool(V) == bool(census[m, S])
        totals[m] += V
        E = min(V/u**2+excess(m, u)*census[m, S] for u in RADII)
        data[join("div_volume", tag)] = V
        data[join("div_energy", tag)] = E
        if r < 2:
            continue
        for i in range(r):
            data[join("div_axis", tag, i)] = E/r
        for U, joint, (zero, slope, offset) in channels(m, r, S):
            if V:
                assert flags[m, S, U] > 0
            data[join("div_flux", tag, "to", m+2, *U)] = min(sum(joint)*E/r,
                                                               zero*E, slope*E+offset*V)
    cols, rows = extension(n)
    assert all(x in data and data[x] >= 0 for x in cols)
    for kind, label, row in rows:
        value = series.value(row, data)
        assert value == 0 if kind == "eq" else value >= 0, (label, value)
    return dict(variables=len(cols), rows=len(rows), faces=len(faces), incidences=sum(flags.values()),
                volumes={str(m): str(v) for m, v in totals.items()},
                auxiliary_witness="minimum ball cap with equal node allocations",
                integrated_at_actual_centre=False)
