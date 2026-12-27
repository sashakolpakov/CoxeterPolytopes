"""Vertex charges for the ordinary polygon volumes, using the same centre."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_divergence as div
from . import compact_angular_transport_pairs as pairs
from .compact_angular_transport_pairs import am, combine, curv, join, pool, tm

series = div.series
DESCRIPTION = "research/global_formulation/compact_angular_planar.md"
SUPPLEMENTS = (div.DESCRIPTION, pairs.DESCRIPTION, tm.DESCRIPTION,
               "research/global_formulation/compact_angular_divergence.py",
               "research/global_formulation/compact_angular_transport_pairs.py",
               "research/global_formulation/compact_angular_transport_moments.py",
               *div.SUPPLEMENTS)
GRID = 10**9
DIHEDRAL = am.cert.floor(am.cert.root(3)/4, GRID)


def folded(types):
    """The rank fixes the suppressed singleton count."""
    return tuple(sorted(pool(T) for T in types if T != curv.A1))


@lru_cache(None)
def kernel(T, i, j):
    """Lower coefficients for L_ij, with both orders in the off-diagonal."""
    assert i < j and T != am.BIG
    v, V, K, R, _ = am.cert.data_at(T)
    s = am.cert.root(1-K[i][j]**2, True)
    out = {}
    for a, b in tm.entries(T):
        z = (v[i][a]*v[j][b]+v[j][a]*v[i][b]
             - R[i][j]*(V[i][a]*V[i][b]+V[j][a]*V[j][b]))
        out[a, b] = (1+(a != b))*am.cert.floor(max(Q(), z)/s, GRID)
    return out


@lru_cache(None)
def channels(T):
    """Keep the whole quadratic form and a lower price per unit energy."""
    by_type = defaultdict(Counter)
    for i, j in combinations(range(T[1]), 2):
        D = folded(div.deletion(T, (i, j)))
        by_type[D].update(kernel(T, i, j))
    upper = tm.energy(T, True)
    result = []
    for D, values in sorted(by_type.items()):
        row = {tm.moment(T, a, b): x for (a, b), x in values.items()}
        assert row.keys() == upper.keys()
        price = am.cert.floor(min(row[key]/upper[key] for key in row), GRID)
        assert price >= 0
        result.append((D, row, price))
    return tuple(result)


def tail(n, B=None):
    """Price the first dihedral occurrence, losing the infinity tag only."""
    if B is None:
        return {tm.POOL: DIHEDRAL, join("face_single", n, curv.IINF): -DIHEDRAL}
    row = {pairs.pair(am.BIG, B): DIHEDRAL}
    for D in curv.schema(n):
        if pool(D) == B:
            row[join("face_twice", n, *sorted((curv.IINF, D)))] = -DIHEDRAL
    return row


def targets(S):
    """One exact folded type, then all choices of nonsingleton marks."""
    yield "type", S
    for U in series.subset_counts(S):
        yield "marks", U


def charge(n, T, D, form, outside):
    """Outside[B] prices the same internal deletions with one extra mark."""
    r = n-T[1]
    if r <= 1:
        yield ("type", D), form
    if r in (2, 3):
        # At most one nonsingleton is outside T. Select the case with none.
        yield ("type", D), outside[None]
    for B, row in outside.items():
        if B is not None and B[1] >= r-1:
            yield ("type", tuple(sorted(D+(B,)))), row
    for U in series.subset_counts(D):
        yield ("marks", U), form
        for B, row in outside.items():
            if B is not None:
                yield ("marks", tuple(sorted(U+(B,)))), row


def bills(n):
    """Sum charges before choosing whether to include the pooled correction."""
    exact, pooled = defaultdict(Counter), defaultdict(Counter)
    for T in tm.census(n)[0]:
        if T == curv.A1:
            continue
        other = [B for B in pairs.partners(n, T) if B != curv.A1]
        if T == am.BIG:
            assert n-T[1] >= 4
            for key, row in charge(n, T, (), tail(n), {B: tail(n, B) for B in other}):
                pooled[key].update(row)
            continue
        for D, form, price in channels(T):
            outside = {B: {pairs.pair(T, B): price} for B in other}
            if n-T[1] in (2, 3):
                outside[None] = {pairs.active(T): price,
                                 **{pairs.pair(T, B): -price for B in other}}
            for key, row in charge(n, T, D, form, outside):
                exact[key].update(row)
    return exact, pooled


def inequalities(n):
    assert n in (8, 9, 10)
    budgets = defaultdict(Counter)
    for S in series.indices(n-2):
        for key in targets(folded(S)):
            for name in ("div_volume", "div_energy"):
                budgets[key][join(name, 2, *S)] += 2*am.cert.PI1
    exact, pooled = bills(n)
    assert exact.keys() <= budgets.keys() and pooled.keys() <= budgets.keys()
    seen = set()
    for key, budget in sorted(budgets.items()):
        kind, U = key
        for use in ((0, 1) if key in pooled else (0,)):
            cost = combine((1, exact.get(key, {})), (use, pooled.get(key, {})))
            if not cost:
                continue
            row = combine((1, budget), (-1, cost))
            token = tuple(sorted(row.items()))
            if token in seen:
                continue
            seen.add(token)
            yield join("planar", kind, use, *U), row, key, cost


def rows(n):
    for label, row, _, _ in inequalities(n):
        yield "ge", label, row


def control(fixture):
    """Use the actual H8 transport charges and the auxiliary ball ceilings."""
    n = 8
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    types = tm.census(n)[0]
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    parts = {I: am.match_components(I, G, types) for I in faces}
    shapes = {I: tuple(sorted(T for T, _ in L)) for I, L in parts.items()}
    counts, monomials, direct = Counter(), Counter(), Counter()
    for I, A in shapes.items():
        S = series.monomial(A)
        if len(I) == n-2:
            counts[S] += 1
        for mu in series.subset_counts(S):
            monomials[series.column(len(I), mu)] += 1/series.scale(mu)
        for (r, U), a in series.direct_angles(A).items():
            if r == n-2:
                direct[U] += (-1)**(n-len(I)+1)*a
    base, budgets = {}, Counter()
    for m, _, S, tag, signed in div.volume_table(n):
        if m != 2:
            continue
        V = series.value(signed, monomials)
        assert V == direct[S] and V >= 0 and bool(V) == bool(counts[S])
        E = min(V/u**2+div.excess(m, u)*counts[S] for u in div.RADII)
        assert 0 <= E <= V
        base[join("div_volume", tag)] = F(V)
        base[join("div_energy", tag)] = F(E)
        for key in targets(folded(S)):
            budgets[key] += 2*am.cert.PI0*(V+E)
    # Only the first tag is fixed to infinity. The second ranges over
    # all bins, using its ordered diagonal once even for repeated types.
    assert tail(n, am.BIG) == {
        pairs.pair(am.BIG, am.BIG): DIHEDRAL,
        **{join("face_twice", n, D, curv.IINF): -DIHEDRAL
           for D in (curv.I5, curv.I6, curv.IINF)}}
    tests = list(inequalities(n))
    interior = next(z for k, z, *_ in actual.values() if k == 0)
    shifted = [x+y for x, y in zip(interior, rays[0], strict=True)]
    assert any(x*shifted[0] != y*interior[0] for x, y in zip(interior, shifted, strict=True))
    for centre in (interior, shifted):
        f = [-dot(centre, w) for w in walls]
        assert dot(centre, centre).sign() < 0 and all(x.sign() > 0 for x in f)
        assert all(dot(centre, p).sign() < 0 for p in rays)
        data = defaultdict(lambda: F(0), base)
        paid = defaultdict(lambda: F(0))
        corners = 0
        for I, ray, norm in zip(vertices, rays, norms, strict=True):
            H = dot(centre, ray)
            H2 = H*H/norm
            A = parts[tuple(sorted(I))]
            for h, (T, L) in enumerate(A):
                C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
                v = [sum((a*f[j] for a, j in zip(row, L, strict=True)), F(0)) for row in C]
                e = sum((a*f[j] for a, j in zip(v, L, strict=True)), F(0))/(2*H2)
                data[pairs.active(T)] += e
                for g, (D, _) in enumerate(A):
                    if g != h:
                        data[pairs.pair(T, D)] += e
                Q0 = {(i, j): f[L[i]]*f[L[j]]/(2*H2) for i, j in tm.entries(T)}
                if T != am.BIG:
                    for (i, j), z in Q0.items():
                        data[tm.moment(T, i, j)] += z
                for i, j in combinations(range(T[1]), 2):
                    corners += 1
                    if T == am.BIG:
                        value = e*DIHEDRAL
                    else:
                        value = sum((Q0[k]*b for k, b in kernel(T, i, j).items()), F(0))
                    xi = v[i]*v[i]/(2*H2*C[i][i])
                    xj = v[j]*v[j]/(2*H2*C[j][j])
                    numerator = v[i]*v[j]/H2-C[i][j]*(xi+xj)
                    det = C[i][i]*C[j][j]-C[i][j]*C[i][j]
                    assert min(numerator.sign(), value.sign()) >= 0 and det.sign() > 0
                    assert (numerator*numerator-det*value*value).sign() >= 0
                    J = tuple(sorted(set(I)-{L[i], L[j]}))
                    for key in targets(folded(shapes[J])):
                        paid[key] += value
        for label, row, key, cost in tests:
            assert (F(budgets[key])-paid[key]).sign() >= 0, label
            assert (paid[key]-am.element_value(cost, data, F)).sign() >= 0, label
            assert am.element_value(row, data, F).sign() >= 0, label
    return dict(rows=len(tests), variables=0, centres=2, polygons=sum(counts.values()),
                same_component_corners=corners, actual_transport=True,
                polygon_energy="auxiliary minimum ball ceiling", integrated_at_actual_centre=False)
