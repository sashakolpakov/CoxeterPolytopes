"""Ordinary lower charges for the polygon turns between distinct components."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from . import compact_angular_planar as planar
from . import compact_angular_speed_bins as bins
from .compact_angular_planar import am, combine, div, join, series, tm

DESCRIPTION = "research/global_formulation/compact_angular_cross_turns.md"
SUPPLEMENTS = (planar.DESCRIPTION, *planar.SUPPLEMENTS,
               bins.DESCRIPTION, *bins.SUPPLEMENTS, *bins.ears.SUPPLEMENTS,
               "research/global_formulation/compact_angular_planar.py",
               "research/global_formulation/compact_angular_speed_bins.py")
GRID = 10**9
SLOPES = (Q(0), Q(1, 2))
CENTERS = (Q(2), Q(5, 2), Q(3), Q(7, 2))
PRODUCTS = (Q(0), Q(1, 10))
CLIPS = (Q(0), Q(2, 3))
AREA_PRICES = (Q(1), Q(17, 16), Q(9, 8), Q(5, 4))


@lru_cache(None)
def edge_price(t, mu):
    """Lower bound on x+y+mu*(x²+y²) when tanh L >= t."""
    assert 0 <= t < 1 and mu >= 0
    if not t or not mu:
        return t
    upper = 2*t/(1+am.root(1-t*t))
    u = max(t, min(upper, 1/t-1/(2*mu)))
    return am.cert.floor(u+mu*(u*u-2*u/t+2), GRID)


def edge_sum(n, mu):
    """Each term in the unoriented edge inequality occurs twice here."""
    counts = {}
    for c, types in am.scope(n, False).items():
        for degree in sorted({a for T in types for a in am.degrees(T)}):
            for k, b in enumerate(bins.CUT[:-1]):
                counts[bins.label(c, degree, k, "count")] = edge_price(b, mu)
    # A floor in the last interval identifies its bin without a joint label.
    terms = [(1, counts)]
    types, mass = tm.census(n)
    for T in types:
        terms.append((sum(extra(T, i, mu) for i in range(T[1])), mass[T]))
    return combine(*terms)


@lru_cache(None)
def extra(T, i, mu):
    t = Q(bins.ears.individual(T, i), bins.ears.SCALE)
    b = bins.CUT[-2]
    return max(Q(), edge_price(t, mu)-edge_price(b, mu)) if t >= b else Q()


@lru_cache(None)
def square_forms(T):
    """Upper coefficients of sum x_i² and (sum x_i)², within one occurrence."""
    if T == am.BIG:
        return {tm.POOL: 2}, {tm.POOL: 4}
    v = am.cert.data_at(T)[1]
    totals = [sum(col) for col in zip(*v, strict=True)]
    axis, whole = {}, {}
    for i, j in tm.entries(T):
        key = tm.moment(T, i, j)
        mult = 1+(i != j)
        axis[key] = mult*am.cert.ceil(sum(row[i]*row[j] for row in v), GRID)
        whole[key] = mult*am.cert.ceil(totals[i]*totals[j], GRID)
    return axis, whole


def rows(n):
    assert n in (8, 9, 10)
    types, mass = tm.census(n)
    slack = {"slack": 1}
    budget = {join(key, 2, *S): 2*am.cert.PI1
              for S in series.indices(n-2) for key in ("div_volume", "div_energy")}
    area = {join("div_volume", 2, *S): 2*am.cert.PI1 for S in series.indices(n-2)}
    inside = combine((1, planar.tail(n)),
                     *((1, form) for T in types if T != am.BIG
                       for _, form, _ in planar.channels(T)))
    outside = combine((comb(n, 2), slack),
                      *((-comb(T[1], 2), mass[T]) for T in types))
    # Total sine of the hyperbolic angles. Each cross pair has sine one.
    sine = [(1, outside)]
    for T in types:
        if T == am.BIG:
            sine.extend(((Q(3, 5), mass[T]),
                         (-Q(3, 5), {join("face_single", n, planar.curv.IINF): 1})))
        else:
            K = am.cert.data_at(T)[2]
            price = sum((am.root(1-K[i][j]**2, True) for i in range(T[1]) for j in range(i)), Q())
            sine.append((price, mass[T]))
    sine_bound = combine(*sine)
    axes = combine(*((1, square_forms(T)[0]) for T in types))
    for h, mu in enumerate(SLOPES):
        edge = edge_sum(n, mu)
        for j, r in enumerate(CENTERS):
            for k, clip in enumerate(CLIPS):
                terms = [(r, edge), (-2*r*mu, axes), (-r*r, slack)]
                for T in types:
                    v = max(r, clip*T[1])
                    terms.extend(((-r/v, square_forms(T)[1]), (-r*(v-r), mass[T])))
                mixed = combine(*terms)
                for l, u in enumerate(PRODUCTS):
                    row = combine((1, budget), (-1, inside),
                                  (-1-4*u/3, mixed), (4*u*u/3, outside))
                    yield "ge", join("cross_turns", h, j, k, l), row
                # One projected Euclidean polygon. The area comparison
                # below has no column for a centre-dependent integral.
                for l, p in enumerate(AREA_PRICES):
                    row = combine((1, area), (-p*p/2, inside), (-p*p/2, mixed),
                                  ((p-1)**2, sine_bound))
                    yield "ge", join("area_turns", h, j, k, l), row


def control(fixture):
    """Check exact edge prices, actual Q and counts, and an upper assignment for E."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = bins.ir.compact_incenter_example.center(sample)
    n = 8
    types = tm.census(n)[0]
    f = [-dot(z, w) for w in walls]
    assert dot(z, z).sign() < 0 and all(a.sign() > 0 for a in f)
    # Take one ordinary unit per vertex, with unit normals w/sqrt(2).
    data = defaultdict(lambda: F(0))
    ends = defaultdict(list)
    for p, I in enumerate(vertices):
        H = dot(z, rays[p])
        assert H.sign() < 0
        H2 = H*H/norms[p]
        data["slack"] += 1
        parts = am.match_components(I, G, types)
        for T, L in parts:
            data[join("face_single", n, T)] += 1
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            v = [sum((a*f[j] for a, j in zip(row, L, strict=True)), F(0)) for row in C]
            if T == am.BIG:
                data[tm.POOL] += sum(a*f[j] for a, j in zip(v, L, strict=True))/(2*H2)
            else:
                for i, j in tm.entries(T):
                    data[tm.moment(T, i, j)] += f[L[i]]*f[L[j]]/(2*H2)
            for i, wall in enumerate(L):
                x2 = v[i]*v[i]/(2*H2*C[i][i])
                assert x2.sign() > 0 and (1-x2).sign() > 0
                ends[frozenset(I)-{wall}].append((p, len(parts), T, i, x2))
    for pair in ends.values():
        (p, _, _, _, x2), (q, _, _, _, y2) = pair
        H = dot(rays[p], rays[q])
        t2 = 1-norms[p]*norms[q]/(H*H)
        k = next(k for k, u in enumerate(bins.CUT[1:]) if (t2-u*u).sign() < 0)
        # Squared addition formula with its undivided sign.
        a = t2*(1+x2*y2)-x2-y2
        assert a.sign() >= 0 and a*a == 4*(1-t2)*(1-t2)*x2*y2
        for _, c, T, i, _ in pair:
            low = Q(bins.ears.individual(T, i), bins.ears.SCALE)
            assert (t2-low*low).sign() >= 0
            data[bins.label(c, am.degrees(T)[i], k, "count")] += 1
            for mu in SLOPES:
                price = edge_price(bins.CUT[k], mu)+extra(T, i, mu)
                b = F(price)-mu*(x2+y2)
                if b.sign() > 0:
                    gap = b*b-x2-y2
                    assert gap.sign() <= 0 or (4*x2*y2-gap*gap).sign() >= 0

    counts, area = Counter(), Counter()
    faces = {frozenset(J) for I in vertices for J in series.subset_counts(I)}
    for I in faces:
        A = tuple(sorted(T for T, _ in am.match_components(I, G, types)))
        if len(I) == n-2:
            counts[series.monomial(A)] += 1
        for (r, S), price in series.direct_angles(A).items():
            if r == n-2:
                area[S] += (-1)**(n-len(I)+1)*price
    for S in series.indices(n-2):
        V = area[S]
        assert V >= 0 and bool(V) == bool(counts[S])
        E = min(V/u**2+div.excess(2, u)*counts[S] for u in div.RADII)
        assert 0 <= E <= V
        data[join("div_volume", 2, *S)] = F(V)
        data[join("div_energy", 2, *S)] = F(E)
    tests = list(rows(n))
    assert len({name for _, name, _ in tests}) == len(tests)
    for kind, label, row in tests:
        assert kind == "ge" and am.element_value(row, data, F).sign() >= 0, label
    direct = [row for _, name, row in tests if name.startswith("area_turns_")]
    assert len(direct) == 64 and all(not k.startswith("div_energy") for row in direct for k in row)
    return dict(rows=len(tests), area_only=len(direct), variables=0, vertices=len(vertices), edges=len(ends),
                polygons=sum(counts.values()), center=center, actual_transport=True,
                energy="auxiliary minimum ball ceiling", integrated_at_actual_centre=False)
