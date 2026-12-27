"""Condition ordinary energy and edge measurements on a second component."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

from . import compact_angular_transport_moments as tm
from .compact_angular_transport_moments import am, caps, combine, curv, join, pool

DESCRIPTION = "research/global_formulation/compact_angular_transport_pairs.md"
SUPPLEMENTS = (tm.DESCRIPTION, "research/global_formulation/compact_angular_transport_moments.py",
               "research/global_formulation/compact_angular_links.py",
               "research/global_formulation/compact_angular_curvature.py", *tm.SUPPLEMENTS)


def active(T):
    return tm.POOL if T == am.BIG else join("transport_active", T)


def empty(T):
    return join("transport_empty", T)


def pair(D, T):
    return join("transport_pair", D, T)


def axis(T, i, event):
    return join("transport_part", T, i, event)


@lru_cache(None)
def ordinary(n, D, T):
    """Ordered distinct occurrences. The stored face_twice labels are sorted."""
    assert D[1]+T[1] <= n
    row = Counter()
    for A in curv.schema(n):
        if pool(A) == D:
            for B in curv.schema(n):
                if pool(B) == T:
                    row[join("face_twice", n, *sorted((A, B)))] += 1
    assert row
    return dict(row)


def partners(n, D):
    return [T for T in tm.census(n)[0] if D[1]+T[1] <= n]


def large(n, types):
    return [D for D in types if 2*D[1] > n-1]


def marginals(n, columns, rows):
    types, mass = tm.census(n)
    total = {tm.THETA: 1, "slack": -1}
    null_rank = {tm.THETA: -n}
    for T in types:
        e = active(T)
        total[e] = 1
        if T != am.BIG:
            columns.append(e)
            rows.append(("ge", join("transport_trace_low", T),
                         combine((1, {e: 1}), (-1, tm.energy(T)))))
            rows.append(("ge", join("transport_trace_high", T),
                         combine((1, tm.energy(T, True)), (-1, {e: 1}))))
        columns.append(empty(T))
        null_rank[empty(T)] = T[1]
        rows.append(("ge", join("transport_empty_cap", T), {tm.THETA: n//T[1], empty(T): -1}))
        balance = {e: 1, empty(T): 1}
        rank = {e: T[1]-n} if T[1] < n else {}
        for D in partners(n, T):
            columns.append(pair(T, D))
            balance[pair(D, T)] = 1
            rank[pair(T, D)] = D[1]
            rows.append(("ge", join("transport_pair_cap", T, D),
                         {e: (n-T[1])//D[1], pair(T, D): -1}))
            if T <= D:
                rows.append(("ge", join("transport_pair_share", T, D),
                             combine((1, ordinary(n, T, D)), (-1, {pair(T, D): 1}),
                                     (-1, {pair(D, T): 1}))))
        if rank:
            rows.append(("eq", join("transport_active_rank", T), rank))
        rows.append(("eq", join("transport_balance", T), combine((1, mass[T]), (-1, balance))))
    rows.append(("eq", "transport_active_total", total))
    rows.append(("eq", "transport_empty_rank", null_rank))


def floor_rows(n):
    """Pack disjoint blocks of k nodes inside the unmarked components."""
    types, _ = tm.census(n)
    for k in range(2, n+1):
        # Exact rank and nonnegativity already imply the divisible cases.
        if n % k:
            row = {empty(T): -(T[1]//k) for T in types if T[1] >= k}
            row[tm.THETA] = n//k
            yield "ge", join("transport_empty_floor", k), row
        for T in types:
            r = n-T[1]
            if r < k:
                continue
            other = partners(n, T)
            if r % k:
                row = {pair(T, D): -(D[1]//k) for D in other if D[1] >= k}
                row[active(T)] = r//k
                yield "ge", join("transport_active_floor", T, k), row
            # For a mark on U outside the fixed occurrence of T, the
            # remaining rank changes with U, even when k divides r.
            terms = [(r//k, {empty(T): 1})]
            for D in other:
                b = D[1]//k
                terms.extend(((-b, ordinary(n, T, D)), (b, {pair(T, D): 1}),
                              (b+(r-D[1])//k, {pair(D, T): 1})))
            yield "ge", join("transport_unmarked_floor", T, k), combine(*terms)


def internal(n, T, i):
    graph = curv.weights(T)
    found = large(n, curv.split(graph, set(graph)-{i}))
    assert len(found) <= 1
    return found[0] if found else None


def axis_floor(T, i):
    if T == am.BIG:
        return Q(16, 25)
    return am.cert.floor(min(am.cert.data_at(T)[2][i])**2)


def edge_tag(event):
    return join("transport_exact_edge", event)


def edges(n, columns, rows):
    """Split both orientations by the unique large retained type, if present."""
    types, mass = tm.census(n)
    costs = defaultdict(list)
    for T in types:
        external = large(n, partners(n, T))
        rest_energy = {active(T): 1, **{pair(T, D): -1 for D in external}}
        rest_mass = combine((1, mass[T]), *((-1, ordinary(n, T, D)) for D in external))
        for i in range(T[1]):
            own = internal(n, T, i)
            assert not (own and external)
            price, lower = tm.debit(T, i), axis_floor(T, i)
            parts = {}
            # The base cell is the complement of all external events.
            for event in ["base", *external]:
                y = axis(T, i, event)
                columns.append(y)
                parts[y] = 1
                if event == "base":
                    energy, count = rest_energy, rest_mass
                    key = own or "small"
                else:
                    energy, count = {pair(T, event): 1}, ordinary(n, T, event)
                    key = event
                rows.append(("ge", join("transport_axis_high", T, i, event),
                             combine((1, energy), (-1, {y: 1}))))
                rows.append(("ge", join("transport_axis_low", T, i, event),
                             combine((1, {y: 1}), (-lower, energy))))
                costs[key].extend(((1, {y: 1}), (-price, count)))
            if T != am.BIG:
                v = am.cert.data_at(T)[0][i]
                low = {tm.moment(T, j, k): (1+(j != k))*am.cert.floor(v[j]*v[k])
                       for j, k in tm.entries(T)}
                rows.append(("ge", join("transport_axis_sum_low", T, i),
                             combine((1, parts), (-1, low))))
                rows.append(("ge", join("transport_axis_sum_high", T, i),
                             combine((1, tm.axis(T, i)), (-1, parts))))
    for event, terms in costs.items():
        rows.append(("ge", edge_tag(event), combine(*terms)))


@lru_cache(None)
def polar(n, q):
    """Upgrade the parent lower bound by nonnegative outside-type corrections."""
    base, count = tm.polar(n, q)
    terms = [(1, base)]
    for T in tm.census(n)[0]:
        for k in (2, 4):
            if k > q or not caps.signs.marks(T, k):
                continue
            w = caps.mass(n, q, T, k)
            rates = {D: caps.retained(n-k, q-k, D) for D in partners(n, T)}
            c = min(rates.values(), default=Q(1))
            gain = {empty(T): am.cert.floor(w*(1-c), 10**9)}
            for D, a in rates.items():
                gain[pair(D, T)] = am.cert.floor(w*(a-c), 10**9)
            assert all(x >= 0 for x in gain.values())
            # The parent used c times the upper trace in its subtraction.
            correction = am.cert.floor(w*c, 10**9)
            terms.extend(((1, gain), (correction, tm.energy(T, True)),
                          (-correction, {active(T): 1})))
    return combine(*terms), count


def tangents(n, q):
    yield tm.tangent(n, q)
    if q > 3:
        a = min(Q(1, 4), Q(q-3, q+1))
        t = Q(n-q, n)
        for u in (t/2, (1+t)/2):
            value = caps.price(q, u)
            slope = value*Q(q-1, 2)*(1-a)/(u*(1-a+a*u))
            yield am.cert.floor(slope, 10**9), am.cert.ceil(u*slope-value, 10**9)


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    marginals(n, columns, rows)
    rows.extend(floor_rows(n))
    edges(n, columns, rows)
    for q in range(2, n):
        ratio, count = polar(n, q)
        lhs = {join("face_units", n-q): 2**q}
        for j, (slope, loss) in enumerate(tangents(n, q)):
            rows.append(("ge", join("transport_pair_polar", q, j),
                         combine((1, lhs), (-slope, ratio), (loss, count))))
    assert len(set(columns)) == len(columns)
    assert len({tag for _, tag, _ in rows}) == len(rows)
    return columns, rows


def control(fixture):
    """Direct measurements in the stored chamber at the two parent centres."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    types, _ = tm.census(n)
    columns, rows = extension(n)
    parts = [am.match_components(I, G, types) for I in vertices]
    # This separate algebra check includes mixed pooled bins absent in H8.
    bins = (curv.I5, curv.I6, curv.IINF)
    assert ordinary(n, am.BIG, am.BIG) == {
        join("face_twice", n, A, B): 1+(A != B)
        for A, B in combinations_with_replacement(bins, 2)}
    interior = next(z for key, z, *_ in actual.values() if key == 0)
    shifted = [x+y for x, y in zip(interior, rays[0], strict=True)]
    assert any(x*shifted[0] != y*interior[0] for x, y in zip(interior, shifted, strict=True))
    for centre in (interior, shifted):
        delta = -dot(centre, centre)
        f = [-dot(centre, wall) for wall in walls]
        assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
        assert all(dot(centre, p).sign() < 0 for p in rays)
        data = defaultdict(lambda: F(0))
        data["slack"] = delta*len(vertices)
        heights, weights = {}, Counter()
        observed = defaultdict(lambda: F(0))
        actual_cost = defaultdict(lambda: F(0))
        ends = defaultdict(list)
        for p, I in enumerate(vertices):
            height = dot(centre, rays[p])
            H2 = height*height/norms[p]
            scale = delta/H2
            data[tm.THETA] += scale*delta
            counts = Counter(T for T, _ in parts[p])
            for D, T in combinations_with_replacement(sorted(counts), 2):
                data[join("face_twice", n, D, T)] += delta*counts[D]*(counts[T]-(D == T))
            for a, (T, L) in enumerate(parts[p]):
                data[join("face_single", n, T)] += delta
                C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
                v = [sum((c*f[j] for c, j in zip(row, L, strict=True)), F(0)) for row in C]
                e = sum((b*f[j] for b, j in zip(v, L, strict=True)), F(0))/2
                data[active(T)] += scale*e
                data[empty(T)] += scale*delta
                if T != am.BIG:
                    for i, j in tm.entries(T):
                        data[tm.moment(T, i, j)] += scale*f[L[i]]*f[L[j]]/2
                others = [D for b, (D, _) in enumerate(parts[p]) if b != a]
                for D in others:
                    data[pair(T, D)] += scale*e
                external = large(n, others)
                assert len(external) <= 1
                for i, wall in enumerate(L):
                    x = scale*v[i]*v[i]/(2*C[i][i])
                    event = external[0] if external else "base"
                    data[axis(T, i, event)] += x
                    retained = frozenset(I)-{wall}
                    big = large(n, [D for D, _ in am.match_components(retained, G, types)])
                    assert len(big) <= 1
                    which = big[0] if big else "small"
                    assert which == (internal(n, T, i) or (external[0] if external else "small"))
                    cost = x-delta*tm.debit(T, i)
                    ends[retained].append((which, cost))
                    actual_cost[edge_tag(which)] += cost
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
        assert len(ends) == 164
        for (a, x), (b, y) in ends.values():
            assert a == b and (x+y).sign() >= 0
        for q in range(2, n):
            ratio, count = polar(n, q)
            value = am.element_value(ratio, data, F)
            old = am.element_value(tm.polar(n, q)[0], data, F)
            assert (observed[q]-value).sign() >= 0 and (value-old).sign() >= 0
            assert am.element_value(count, data, F) == delta*weights[q]
        assert all(data[key].sign() >= 0 for key in columns)
        for kind, name, row in rows:
            value = am.element_value(row, data, F)
            assert (value.sign() == 0 if kind == "eq" else value.sign() >= 0), name
            if name.startswith("transport_exact_edge_"):
                assert value == actual_cost[name]
    return dict(rows=len(rows), variables=len(columns), centres=2, edges=len(ends),
                faces=len(heights), pooled_bin_pairs=6,
                floor_rows=sum("_floor_" in name for _, name, _ in rows))
