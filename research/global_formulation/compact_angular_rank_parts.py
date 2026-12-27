"""Partition the outside ranks once at each vertex, before any edge release."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_face_series as series
from . import compact_angular_perspective as perspective
from . import compact_angular_reversal_costs as rev
from .compact_angular_model import BIG, cert, down, element_value, join, root, scope, types_together

DESCRIPTION = "research/global_formulation/compact_angular_rank_parts.md"
SUPPLEMENTS = (*rev.SUPPLEMENTS, rev.DESCRIPTION, *series.SUPPLEMENTS, series.DESCRIPTION,
               perspective.DESCRIPTION, cert.DESCRIPTION,
               "data/known_examples/bugaenko_compact_h8.json",
               "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
               *("research/global_formulation/compact_angular_"+s for s in (
                   "reversal_costs.py", "face_series.py", "perspective.py", "dual.py",
                   "turn.md", "turn.py", "census.md", "census.py", "inradius.py")))
RHO = Q(1, 232)


def parts(n):
    """Full rank partitions, in nondecreasing order within each tuple."""
    return tuple(tuple(reversed(p)) for p in rev.curv.parts(n, n))


@lru_cache(None)
def types(n, L):
    return tuple(T for T in scope(n, False)[len(L)] if T[1] in L)


def label(L):
    return "x".join(map(str, L))


def name(L, key, *args):
    return join("rp", key, label(L), *args)


@lru_cache(None)
def residue(L, T, i):
    after = list(L)
    after.remove(T[1])
    after.extend(U[1] for U in rev.split(T, i))
    return tuple(sorted(after))


def ordinary(n):
    """Undo the shift in the existing top face-series coefficients at rank n."""
    output = defaultdict(Counter)
    for mu in series.indices(n):
        column = series.column(n, mu)
        factor = series.scale(mu)
        for nu in series.subset_counts(mu):
            v = factor*(-1)**(len(mu)-len(nu))
            m = series.frequencies(n, nu)
            L = tuple(sorted(T[1] for T in m.elements()))
            output[name(L, "ordinary")][column] += v
            for T, a in m.items():
                if a:
                    output[name(L, "count", T)][column] += a*v
    return output


@lru_cache(None)
def floor_energy(T):
    if T == BIG:
        return down(2*RHO/(1-(1+root(5))/4))
    return down(RHO*sum(map(sum, cert.Cpair(T)[0])))


@lru_cache(None)
def lower(T, I):
    """Sum of squared axes >= rate times energy plus offset times count."""
    if T == BIG:
        k = (1+root(5))/4
        if len(I) == 1:
            return down(k*k), down(RHO*(1+2*k))
        assert len(I) == 2
        # The diagonal coefficient at c is 1+c^2. The residual
        # mixed term at this rate is 2c f_1 f_2.
        return down(1+k*k), down(2*k*RHO)
    v = cert.data_at(T)[0]
    upper = cert.Cpair(T)[1]
    pairs = [(sum(v[i][a]*v[i][b] for i in I), upper[a][b])
             for a in range(T[1]) for b in range(T[1])]
    rate = down(min(x/y for x, y in pairs))
    return rate, down(RHO*sum(x-rate*y for x, y in pairs))


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    ranks = parts(n)
    schema = scope(n, False)
    price = {r: min(floor_energy(T) for group in schema.values() for T in group if T[1] == r)
             for r in range(1, n+1)}
    balance = defaultdict(Counter)

    def add(kind, tag, row):
        clean = {key: a for key, a in row.items() if a}
        assert clean
        rows.append((kind, "rp_lift_"+tag, clean))

    for L in ranks:
        M, D = name(L, "mass"), name(L, "ordinary")
        columns.extend((M, D))
        local = types(n, L)
        add("eq", join("energy", label(L)),
            {M: 1, D: -1, **{name(L, "energy", T): -1 for T in local}})
        for r, mult in sorted(Counter(L).items()):
            for key, total in (("copies", M), ("count", D)):
                add("eq", join("size", label(L), key, r),
                    {total: -mult, **{name(L, key, T): 1 for T in local if T[1] == r}})
        for T in local:
            m, e, d = (name(L, key, T) for key in ("copies", "energy", "count"))
            columns.extend((m, e, d))
            rest = 1+sum(price[r] for r in L)-price[T[1]]
            add("ge", join("outside", label(L), T), {m: 1, e: -1, d: -rest})
            add("ge", join("floor", label(L), T), {e: 1, d: -floor_energy(T)})
            I = tuple(range(T[1]))
            X = {}
            for i in I:
                x, y = (name(L, key, T, i) for key in ("axis", "reversed"))
                columns.extend((x, y))
                X[x] = 1
                R = residue(L, T, i)
                assert sum(R) == n-1
                balance[R][x] += 1
                balance[R][y] -= 1
                tag = join(label(L), T, i)
                add("ge", "back_"+tag, {y: 1, d: -RHO})
                if T[1] == 1:
                    add("eq", "singleton_"+tag, {x: 1, e: -1})
                    continue
                rate, b = lower(T, (i,))
                add("ge", "axis_lo_"+tag, {x: 1, e: -rate, d: -b})
                loss = sum(floor_energy(U) for U in rev.split(T, i))
                add("ge", "axis_hi_"+tag, {x: -1, e: 1, d: -loss})
            if len(I) > 1:
                rate, b = lower(T, I)
                hi = perspective.spectral(T, I)[1]
                add("ge", join("sum_lo", label(L), T), {**X, e: -rate, d: -b})
                add("ge", join("sum_hi", label(L), T), {**dict.fromkeys(X, -1), e: hi})

    for R, row in sorted(balance.items()):
        add("eq", join("balance", label(R)), row)
    for key, row in sorted(ordinary(n).items()):
        add("eq", "series_"+key, {key: -1, **row})

    for c, group in schema.items():
        bucket = [L for L in ranks if len(L) == c]
        add("eq", join("population", c),
            {join("population", c): -1, **{name(L, "mass"): 1 for L in bucket}})
        for T in group:
            choices = [L for L in bucket if T[1] in L]
            others = [U for U in group if types_together(n, c, T, U)]
            assert choices
            for key in ("copies", "energy", "count", "axis", "reversed"):
                indexed = key in ("axis", "reversed")
                suffixes = [(i,) for i in range(T[1])] if indexed else [()]
                for suffix in suffixes:
                    row = {name(L, key, T, *suffix): 1 for L in choices}
                    if key == "count":
                        row[join("copies", c, T)] = -1
                        row[join("energy", c, T)] = 1
                        for U in others:
                            row[join("charge", c, U, T)] = 1
                    else:
                        row[join(key, c, T, *suffix)] = -1
                    add("eq", join("sum", key, c, T, *suffix), row)
                parent = {"copies": "pair", "energy": "charge", "count": "ordinary_pair",
                          "axis": "retained_forward", "reversed": "retained_reverse"}[key]
                for r in sorted({U[1] for U in others}):
                    row = {name(L, key, T, *s): L.count(r)-int(T[1] == r)
                           for L in choices for s in suffixes}
                    for U in others:
                        if U[1] == r:
                            pair = sorted((T, U)) if parent in ("pair", "ordinary_pair") else (T, U)
                            row[join(parent, c, *pair)] = -1
                    add("eq", join("partners", key, c, T, r), row)
    assert len(columns) == len(set(columns))
    return columns, rows


def _point(fixture, sample=None):
    if sample is None:
        sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0 and all(t.sign() > 0 for t in f)
    n = 8
    allowed = sorted({T for group in scope(n, False).values() for T in group})
    point = defaultdict(lambda: F(0))
    directed = defaultdict(list)
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        pieces = rev.am.match_components(I, G, allowed)
        c = len(pieces)
        L = tuple(sorted(T[1] for T, _ in pieces))
        H = -dot(z, p)
        assert H.sign() > 0
        H2 = H*H/norm
        point[name(L, "mass")] += H2
        point[name(L, "ordinary")] += delta
        point[join("population", c)] += H2
        for mu in series.subset_counts(series.monomial(tuple(T for T, _ in pieces))):
            point[series.column(n, mu)] += delta/series.scale(mu)
        check = delta
        for a, (T, nodes) in enumerate(pieces):
            assert T in types(n, L)
            outside = tuple(U for h, (U, _) in enumerate(pieces) if h != a)
            C = fixture.inverse([[G[i][j] for j in nodes] for i in nodes], F)
            v = [sum((x*f[j] for x, j in zip(row, nodes, strict=True)), F(0)) for row in C]
            e = sum((x*f[j] for x, j in zip(v, nodes, strict=True)), F(0))
            check += e
            point[name(L, "count", T)] += delta
            for key, amount in (("copies", H2), ("energy", e)):
                point[name(L, key, T)] += amount
                point[join(key, c, T)] += amount
            for U in outside:
                if T <= U:
                    point[join("pair", c, T, U)] += H2
                    point[join("ordinary_pair", c, T, U)] += delta
                point[join("charge", c, T, U)] += e
            for i, node in enumerate(nodes):
                x = v[i]*v[i]/C[i][i]
                point[name(L, "axis", T, i)] += x
                point[join("axis", c, T, i)] += x
                for U in outside:
                    point[join("retained_forward", c, T, U)] += x
                J = tuple(sorted(set(I)-{node}))
                directed[J].append((L, T, i, outside, H2-x, x))
        assert check == H2
    for J, ends in directed.items():
        assert len(ends) == 2 and ends[0][4] == ends[1][4] and ends[0][4].sign() > 0
        R = tuple(sorted(T[1] for T, _ in rev.am.match_components(J, G, allowed)))
        for k, (L, T, i, outside, _, _) in enumerate(ends):
            assert residue(L, T, i) == R
            y = ends[1-k][5]
            point[name(L, "reversed", T, i)] += y
            point[join("reversed", len(L), T, i)] += y
            for U in outside:
                point[join("retained_reverse", len(L), T, U)] += y
    assert len(vertices) == 41 and len(directed) == 164
    return point, F, center


def control_point(fixture, sample=None):
    """The current module's direct measurements at the shared H8 incenter."""
    return _point(fixture, sample)[0]


def control(fixture):
    point, F, center = _point(fixture)
    columns, rows = extension(8)
    assert all(point[key].sign() >= 0 for key in columns)
    for kind, tag, row in rows:
        sign = element_value(row, point, F).sign()
        assert sign == 0 or (kind == "ge" and sign > 0), tag
    return dict(rows=len(rows), variables=len(columns), vertices=41, edges=164, center=center,
                partitions=len(parts(8)), nonzero_columns=sum(bool(point[k].sign()) for k in columns))
