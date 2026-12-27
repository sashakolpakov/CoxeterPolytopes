"""Ordinary normalized moments for both edge transport and polar maxima."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb

from . import compact_angular_model as am, compact_angular_groups as groups
from . import compact_angular_incidence as marks, compact_angular_walks as walks
from . import compact_angular_ordinary_caps as caps
from .compact_angular_links import curv, join, pool
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_transport_moments.md"
SUPPLEMENTS = (caps.DESCRIPTION, groups.DESCRIPTION, marks.DESCRIPTION,
               "research/global_formulation/compact_angular_ordinary_caps.py",
               "research/global_formulation/compact_angular_groups.py",
               "research/global_formulation/compact_angular_incidence.py",
               *caps.SUPPLEMENTS)
THETA = "transport_theta"
POOL = "transport_dihedral"
TANGENTS = (Q(1, 32), Q(1, 16), *(Q(i, 8) for i in range(1, 9)))


def moment(T, i, j):
    return join("transport_wall", T, i, j)


def entries(T):
    return combinations_with_replacement(range(T[1]), 2)


def energy(T, upper=False):
    if T == am.BIG:
        return {POOL: 1}
    C = am.cert.Cpair(T)[upper]
    rnd = am.cert.ceil if upper else am.cert.floor
    return {moment(T, i, j): (1+(i != j))*rnd(C[i][j]) for i, j in entries(T)}


@lru_cache(None)
def templates():
    """Both orientations of every pair of exchanged walls in a minimal core."""
    result = []
    for A in groups.core.cores():
        for h, i in permutations(range(len(A)), 2):
            q, a = groups.contact(A, h, i)
            q2, b = groups.contact(A, i, h)
            ell = q*am.root(a*b)
            assert q == q2 and ell >= 1
            result.append((marks.mandatory(A, h, (i,)), a, ell))
    return result


@lru_cache(None)
def debit(T, i):
    """Separable price, rounded down after minimizing over all possible cores."""
    if T == am.BIG:
        low = 1/(1-((1+am.root(5))/4)**2)
        high = None
    else:
        L, H = am.cert.Cpair(T)
        low, high = L[i][i], H[i][i]
    allowed = marks.allowed(T, (i,))
    u = min(ell*max(1, low/a) for need, a, ell in templates()
            if need <= allowed and (high is None or a <= high))
    assert u >= 1
    g = 4/(u+1) if u <= 2 else u*u/(u*u-1)
    return am.cert.floor(1-g/2, 10**7)


def axis(T, i):
    if T == am.BIG:
        return {POOL: 1}
    v = am.cert.data_at(T)[1][i]
    return {moment(T, a, b): (1+(a != b))*am.cert.ceil(v[a]*v[b]) for a, b in entries(T)}


def edge_rows(n, types, mass):
    """Separate the events that a component of the common edge has rank >= k."""
    axes = {}
    for T in types:
        G = curv.weights(T)
        for i in range(T[1]):
            largest = max((D[1] for D in curv.split(G, set(G)-{i})), default=0)
            axes[T, i] = largest, debit(T, i), axis(T, i)
    tags = curv.schema(n)
    for k in (0, *range((n-1)//2+1, n)):
        terms = []
        for (T, i), (largest, p, x) in axes.items():
            if not k:
                terms.extend(((1, x), (-p, mass[T])))
                continue
            # An external qualifying component is counted with its ordered
            # multiplicity. It cannot coexist with one inside T minus i.
            outside = Counter()
            for U in tags:
                if pool(U) == T:
                    for V in tags:
                        if V[1] >= k and T[1]+V[1] <= n:
                            outside[join("face_twice", n, *sorted((U, V)))] += 1
            own = largest >= k
            assert not (own and outside)
            if own or outside:
                terms.extend(((1, x), (-p, mass[T] if own else outside)))
        yield "ge", join("transport_edge", k), combine(*terms)


@lru_cache(None)
def polar(n, q):
    """Lower weighted sum of projection ratios and exact sum of polar marks."""
    N = comb(n, q)
    ratio, count = Counter({THETA: N}), Counter({"slack": N})
    types, mass = census(n)
    for T in types:
        ks = [k for k in (2, 4) if k <= q and caps.signs.marks(T, k)]
        if T == am.BIG:
            ratio[POOL] += comb(n-2, q)
        else:
            for J, (low, _) in walks.coefficients(T).items():
                weight = sum(caps.mass(n, q, T, k, J) for k in (0, *ks))
                for i, j in combinations_with_replacement(J, 2):
                    ratio[moment(T, i, j)] += (1+(i != j))*low[i][j]*weight
        for k in ks:
            weight = caps.mass(n, q, T, k)
            other = min((caps.retained(n-k, q-k, D) for D in types if T[1]+D[1] <= n),
                        default=Q(1))
            for name in mass[T]:
                count[name] += weight
                ratio[name] += weight*other
            for name, value in energy(T, True).items():
                ratio[name] -= weight*other*value
    return {key: am.cert.floor(v, 10**9) for key, v in ratio.items()}, count


def tangent(n, q):
    if q <= 3:
        return Q(1), Q(0)
    a = min(Q(1, 4), Q(q-3, q+1))
    t = Q(n-q, n)
    value = caps.price(q, t)
    slope = value*Q(q-1, 2)*(1-a)/(t*(1-a+a*t))
    return am.cert.floor(slope, 10**9), am.cert.ceil(t*slope-value, 10**9)


@lru_cache(None)
def census(n):
    mass = defaultdict(dict)
    for T in curv.schema(n):
        mass[pool(T)][join("face_single", n, T)] = 1
    return tuple(sorted(mass)), dict(mass)


def extension(n):
    assert n in (8, 9, 10)
    types, mass = census(n)
    columns = [THETA, POOL]
    rows = []
    schema = am.scope(n, False)
    for T in types:
        rows.append(("ge", join("transport_cap", T), combine((1, mass[T]), (-1, energy(T)))))
        classes = [c for c, ts in schema.items() if T in ts]
        if T == am.BIG:
            rows.append(("ge", "transport_parent_dihedral",
                         {POOL: -1, **{join("energy", c, T): 1 for c in classes}}))
            continue
        for i, j in entries(T):
            key = moment(T, i, j)
            columns.append(key)
            rows.append(("ge", join("transport_parent", T, i, j),
                         {key: -1, **{join("wall", c, T, i, j): 1 for c in classes}}))
            if i != j:
                rows.append(("ge", join("transport_square", T, i, j),
                             {key: -2, moment(T, i, i): 1, moment(T, j, j): 1}))
    for upper in (False, True):
        sign = 1 if upper else -1
        total = {THETA: sign, "slack": -sign}
        for T in types:
            total.update({key: sign*v for key, v in energy(T, upper).items()})
        assert set(total) == set(columns) | {"slack"} and all(total[k]*sign > 0 for k in columns)
        rows.append(("ge", join("transport_budget", int(upper)), total))
    for j, t in enumerate(TANGENTS):
        rows.append(("ge", join("transport_cauchy", j), {THETA: 1, "total": t*t, "slack": -2*t}))
    rows.extend(edge_rows(n, types, mass))
    for q in range(2, n):
        ratio, count = polar(n, q)
        slope, loss = tangent(n, q)
        lhs = {join("face_units", n-q): 2**q}
        rows.append(("ge", join("transport_polar", q),
                     combine((1, lhs), (-slope, ratio), (loss, count))))
    return columns, rows


def control(fixture):
    """Raw H8 sums before the common division by total squared vertex height."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    types, _ = census(n)
    columns, rows = extension(n)
    parts = [am.match_components(I, G, types) for I in vertices]
    edges = defaultdict(list)
    for p, I in enumerate(vertices):
        for i in I:
            edges[frozenset(I)-{i}].append((p, i))
    assert all(len(pair) == 2 for pair in edges.values())
    # Farthest vertices can tie at one centre. Use the interior point
    # and its distinct displacement toward the first vertex.
    interior = next(z for key, z, *_ in actual.values() if key == 0)
    shifted = [x+y for x, y in zip(interior, rays[0], strict=True)]
    assert any(x*shifted[0] != y*interior[0] for x, y in zip(interior, shifted, strict=True))
    centres = (interior, shifted)
    for centre in centres:
        delta = -dot(centre, centre)
        f = [-dot(centre, wall) for wall in walls]
        assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
        assert all(dot(centre, p).sign() < 0 for p in rays)
        H = [dot(centre, p)*dot(centre, p)/a for p, a in zip(rays, norms, strict=True)]
        data = defaultdict(lambda: F(0))
        data["total"] = sum(H, F(0))
        data["slack"] = delta*len(vertices)
        heights, axes = {}, {}
        observed, weights = defaultdict(lambda: F(0)), Counter()
        for p, I in enumerate(vertices):
            c = len(parts[p])
            scale = delta/H[p]
            data[THETA] += delta*scale
            counts = Counter(T for T, _ in parts[p])
            for T, D in combinations_with_replacement(sorted(counts), 2):
                data[join("face_twice", n, T, D)] += delta*counts[T]*(counts[D]-(T == D))
            for T, L in parts[p]:
                data[join("face_single", n, T)] += delta
                C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
                v = [sum((r*f[j] for r, j in zip(row, L, strict=True)), F(0)) for row in C]
                if T == am.BIG:
                    e = sum((x*f[j] for x, j in zip(v, L, strict=True)), F(0))/2
                    data[POOL] += scale*e
                    data[join("energy", c, T)] += e
                else:
                    for i, j in entries(T):
                        z = f[L[i]]*f[L[j]]/2
                        data[moment(T, i, j)] += scale*z
                        data[join("wall", c, T, i, j)] += z
                for i, s in enumerate(L):
                    axes[p, s] = v[i]*v[i]/(2*C[i][i]), debit(T, i)
            for q in range(2, n):
                for J in combinations(I, n-q):
                    S = frozenset(J)
                    if S not in heights:
                        C = fixture.inverse([[G[i][j] for j in J] for i in J], F)
                        heights[S] = delta+sum((C[a][b]*f[i]*f[j] for a, i in enumerate(J)
                                                for b, j in enumerate(J)), F(0))
                        data[join("face_units", n-q)] += delta
                    eta = Q(1)
                    for T, L in parts[p]:
                        avoid = tuple(i for i, s in enumerate(L) if s in S)
                        eta += sum(caps.signs.marks(T, k, avoid) for k in (2, 4) if k <= q)
                    observed[q] += scale*heights[S]*eta
                    weights[q] += eta
        for (p, i), (v, j) in edges.values():
            x, a = axes[p, i]
            y, b = axes[v, j]
            assert H[p]-x == H[v]-y
            assert (x/H[p]+y/H[v]-a-b).sign() >= 0
        for q in range(2, n):
            ratio, count = polar(n, q)
            assert (observed[q]-am.element_value(ratio, data, F)).sign() >= 0
            assert delta*weights[q] == am.element_value(count, data, F)
        assert all(data[key].sign() >= 0 for key in columns)
        for kind, name, row in rows:
            assert kind == "ge" and am.element_value(row, data, F).sign() >= 0, name
    return dict(rows=len(rows), variables=len(columns), centres=len(centres), edges=len(edges),
                faces=len(heights), cauchy_rows=len(TANGENTS))
