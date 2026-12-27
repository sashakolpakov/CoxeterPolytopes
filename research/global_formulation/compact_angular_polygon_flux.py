"""The same radial integral measured by corners and by retaining walls."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_weighted_four as wf
from . import compact_angular_coshes as coshes
from . import compact_angular_walks as walks
from .compact_angular_signs import combine, join

am, div, series = wf.am, wf.div, wf.series
DESCRIPTION = "research/global_formulation/compact_angular_polygon_flux.md"
SUPPLEMENTS = (wf.DESCRIPTION, *wf.SUPPLEMENTS, coshes.DESCRIPTION, walks.DESCRIPTION,
               *("research/global_formulation/compact_angular_"+p for p in
                 ("weighted_four.py", "coshes.py", "walks.py", "sectors.md")))
CONTACTS = ((Q(1), Q(1), Q(1)), (Q(9, 8), Q(1), Q(5, 4)),
            (Q(5, 4), Q(1), Q(3, 2)), (Q(3, 2), Q(9, 8), Q(2)),
            (Q(2), Q(5, 4), Q(3)))


@lru_cache(None)
def potential(T, removed):
    """Unit-height energy of the surviving subdiagram at the smallest labels."""
    keep = tuple(i for i in range(T[1]) if i not in removed)
    if T == am.BIG:
        if removed:
            return (Q(len(keep)),)*2
        return tuple(2/(1-(1+am.root(5, high))/4) for high in (False, True))
    return tuple(sum(map(sum, M), Q()) for M in walks.principal(T, keep))


@lru_cache(None)
def one(T, i):
    return potential(T, ())[0]-potential(T, (i,))[1]


@lru_cache(None)
def both(T, i, j):
    a, b = potential(T, (i,)), potential(T, (j,))
    d = potential(T, (i, j))
    x = a[0]+b[0]-2*d[1]
    y = potential(T, ())[0]-a[1]-b[1]+d[0]
    assert x > 0 and y > 0
    return x, y


def corner_minima(n, counts, costs):
    """Every corner, with its actual retaining incidence in the ordinary series."""
    rho = wf.heights.contact.floor(n)
    terms = defaultdict(Counter)
    for mu in series.indices(n):
        types = wf.retaining(n, mu)
        c = len(types)
        nodes = [(h, i) for h, T in enumerate(types) for i in range(T[1])]
        accum = defaultdict(Counter)
        for (a, i), (b, j) in combinations(nodes, 2):
            T, U = types[a], types[b]
            if a == b:
                key = wf.unequal.sizes.category(c, T, i, j)[0]
                x, y = both(T, i, j)
            else:
                key = wf.unequal.sizes.outside(c, am.degrees(T)[i], am.degrees(U)[j])
                x, y = one(T, i)+one(U, j), Q()
            rest = [series.pool(part) for h, A in enumerate(types)
                    for part in div.deletion(A, tuple(v for k, v in ((a, i), (b, j)) if k == h))]
            assert len(rest) == key[0] and x > 0
            accum[key]["z"] += 1+sum(costs[A] for A in rest)
            accum[key]["b"] += rho*x
            accum[key]["c"] += rho*y
        for key, values in accum.items():
            for field, t in values.items():
                if t:
                    for name, value in counts[n, mu, 0].items():
                        terms[key, field][name] += t*value
    return {k: {m: v for m, v in row.items() if v} for k, row in terms.items()}


def radial_prices(z, u, v):
    assert z >= 1 and v >= u >= 1
    s, t = u+v, u*v
    R = s*s-t
    a, b = 3*z*z-1, 2*z**3
    # Coefficients of 1, V, E, J in the ordinary part, before subtraction.
    p = 3*R-1-a
    return a, b, p-2*s**3+3*t*R-t**3+b, p, -3*t*R, 3*t**3


def rows(n):
    assert n in (8, 9, 10)
    r = n-2
    costs = wf.heights.cost_table(n)
    counts = series.transfers(n, False)
    low = corner_minima(n, counts, costs)
    keys = {key: l for key, l, _ in coshes.intervals(n)}
    assert {k for (k, f) in low if f == "z"} == keys.keys()
    for (key, field), row in sorted(low.items()):
        direct = {join("size", field, j, *key): Q(1) for j in wf.SIZES}
        yield "ge", join("corner_minimum", field, *key), combine((1, direct), (-1, row))
    beta = wf.angles(n)
    assert beta.keys() == keys.keys()
    inv = am.up(1/(2*am.cert.PI0))
    for c in range(1, r+1):
        mass, V, E, J = [], {}, {}, {}
        for S in series.indices(r):
            types = wf.retaining(r, S)
            if len(types) != c:
                continue
            m = 1+sum(costs[T] for T in types)
            mass.append((m, counts[r, S, 2]))
            V[join("div_volume", 2, *S)] = m
            E[join("div_energy", 2, *S)] = m
            J[join("div_second", 2, *S)] = m
        N = combine(*mass)
        hi, lo, turn, flux = [], {}, {}, {}
        for key, l in keys.items():
            if key[0] != c:
                continue
            L, U = beta[key]
            hi.append((-U, low[key, "z"]))
            assert bool(l) == bool(key[2])
            for j in wf.SIZES:
                tag = join(j, *key)
                z = join("size_z", tag)
                turn[join("size_angle", tag)] = Q(1)
                lo[z] = L
                hi.append((U, {z: 1}))
                if l:
                    flux[join("size_c", tag)] = inv*am.up(am.root(1-l*l, True)/l)
                else:
                    flux[join("size_width", tag)] = inv
                    flux[z] = -inv
        residual = combine(*hi)
        yield "ge", join("excess_turn", c), combine((1, turn), (-1, N))
        yield "ge", join("excess_area", c), combine((1, residual), (1, N), (-1, turn))
        for i, contact in enumerate(CONTACTS):
            a, b, h, v, e, j = radial_prices(*contact)
            row = combine((1, flux), (-a, lo), (b, turn), (-h, N),
                          (-v, V), (-e, E), (-j, J))
            yield "ge", join("polygon_radial_flux", c, i), row
