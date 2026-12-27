"""Two singleton exchanges at opposite ends of a common edge."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product

from . import compact_angular_native_mixed as mixed
from .compact_angular_native_mixed import rp, pairs, native, join, combine, element_value, A1

DESCRIPTION = "research/global_formulation/compact_angular_paired_starts.md"
SUPPLEMENTS = (mixed.DESCRIPTION, *mixed.SUPPLEMENTS, pairs.edge.DESCRIPTION, *pairs.edge.SUPPLEMENTS,
               "research/global_formulation/compact_angular_native_mixed.py",
               "research/global_formulation/compact_angular_strip_transfer.py")


SLOPES = tuple(Q(k, 4) for k in range(5))


def budget(L, rate, g=0):
    """Cost of all singleton starts in one partition, before any release."""
    c = 1 + (g if rate == 2 else Q(3, 8)*g)
    return {rp.name(L, "mass"): c*L.count(1), native.var(L, "x"): 2*rate-c,
            native.var(L, "z"): -c}


def partition_rows(n):
    slots = defaultdict(list)
    for L in rp.parts(n):
        for T in rp.types(n, L):
            for i in range(T[1]):
                R = rp.residue(L, T, i)
                if 1 in R:
                    slots[R].append((L, T, i))
    for R, entries in sorted(slots.items()):
        r = R.count(1)
        for rate, h in [(2, i) for i in range(1, r+1)]+[(4, i) for i in range(1, r)]:
            choices = defaultdict(Counter)
            terms = [[] for u in SLOPES]
            for L, T, i in entries:
                s = L.count(1)-int(T == A1)
                E, M = 2*s-r, 2*min(s, h)-h
                price = Q(E+M, 2) if rate == 2 else M
                inc = Q(13*E+3*M, 16) if rate == 2 else Q(3*M, 8)
                axial = 2*s if rate == 2 else Q(3*s, 4)
                for u, group in zip(SLOPES, terms, strict=True):
                    w = price + (2*u-u*u)*inc
                    group.append((1, {rp.name(L, "copies", T): -w,
                                      rp.name(L, "axis", T, i): w+u*u*axial}))
                if s:
                    choices[L][T] += 1
            for L, counts in choices.items():
                cap = sum(k*max((v for T, v in counts.items() if T[1] == a), default=0)
                          for a, k in Counter(L).items())
                for u, group in zip(SLOPES, terms, strict=True):
                    group.append((2*cap, budget(L, rate, 2*u-u*u)))
            if choices:
                for j, group in enumerate(terms):
                    yield "ge", join("paired_rank", rp.label(R), rate, h, j), combine(*group)


def slot_budget(a, rate, g=0):
    _, T, _, outside = a
    L = tuple(sorted(D[1] for D in pairs.edge.parts(a)))
    if T == pairs.edge.E8 and outside == (A1,):
        return {pairs.var(L, "charge", A1, T): 2*rate}
    return {v: c*L.count(T[1]) for v, c in budget(L, rate, g).items()}


def exact_rows(n):
    for k, a, b, z, x, y, _ in pairs.edge.channels(n):
        s, t = a[3].count(A1), b[3].count(A1)
        if not min(s, t):
            continue
        r = s+rp.rev.split(a[1], a[2]).count(A1)
        assert r == t+rp.rev.split(b[1], b[2]).count(A1)
        # Equal descriptors have one Z summing both orientations.
        same, total = max(0, s+t-r), min(s, t)
        offers = [(2, 2, Q(same+total, 2))]
        if total > same:
            offers.append((4, 4, total))
        if a != b:
            if same:
                offers.extend([(1, 4, same), (4, 1, same)])
            if total > same:
                offers.extend([(2, 8, total), (8, 2, total)])
        for left, right, credit in offers:
            alpha = Q(13*same+3*total, 16) if left == 2 else Q(3*total, 8)
            for j, u in enumerate(SLOPES if left == right else (Q(0),)):
                g = 2*u-u*u
                yield "ge", join("paired_slot", k, left, right, j), combine(
                    (1, slot_budget(a, left, g)), (1, slot_budget(b, right, g)),
                    (-credit-g*alpha, {z: 1}), (u*u*alpha, {x: 1}), (u*u*alpha, {y: 1}))


def rows(n):
    assert n in (8, 9, 10)
    yield from partition_rows(n)
    yield from exact_rows(n)


def control(fixture):
    sample = fixture.example()
    F, _, dot, walls, G, V, rays, norms, _ = sample
    point = pairs.control_point(fixture, sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    M = [dot(z, p)*dot(z, p)/v for p, v in zip(rays, norms, strict=True)]
    f = [-dot(z, w) for w in walls]
    types = sorted({T for ts in rp.scope(8, False).values() for T in ts})
    single, ranks, axes, incidence = [], [], {}, defaultdict(list)
    for p, I in enumerate(V):
        parts = rp.rev.am.match_components(I, G, types)
        single.append({nodes[0] for T, nodes in parts if T == A1})
        ranks.append(tuple(sorted(T[1] for T, _ in parts)))
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F)
        for a, i in enumerate(I):
            v = sum((C[a][b]*f[j] for b, j in enumerate(I)), F(0))
            axes[p, i] = v*v/C[a][a]
            incidence[frozenset(I)-{i}].append((p, i))
    ends = {}
    for (p, i), (q, j) in incidence.values():
        ends[p, i], ends[q, j] = (q, j), (p, i)
    eligible = defaultdict(dict)
    for p, S in enumerate(single):
        for i in S:
            q, j = ends[p, i]
            if j in single[q]:
                L = ranks[p]
                assert L == ranks[q]
                point[native.var(L, "x")] += axes[p, i]
                point[native.var(L, "z")] += M[p]-axes[p, i]
                eligible[p][i] = axes[p, i]+axes[q, j]
    observed = Counter()
    for (p, k), (q, h) in incidence.values():
        W = M[p]-axes[p, k]
        assert W == M[q]-axes[q, h]
        for i, j in product(single[p]-{k}, single[q]-{h}):
            rate = 2 if i == j else 4
            for a, b in ((rate, rate), (rate//2, 2*rate), (2*rate, rate//2)):
                left = a*eligible[p][i] if i in eligible[p] else M[p]
                right = b*eligible[q][j] if j in eligible[q] else M[q]
                assert (left+right-W).sign() >= 0
            case = "both" if i in eligible[p] and j in eligible[q] else "mixed"
            if case == "both":
                P = W+axes[p, k]+axes[q, h]
                d = eligible[p][i]+eligible[q][j]
                factor = 1 if i == j else Q(3, 8)
                assert (P*(rate*d-W)-W*W*factor).sign() >= 0
            observed[join(case, rate)] += 1
    tests = list(rows(8))
    for kind, label, row in tests:
        assert kind == "ge" and element_value(row, point, F).sign() >= 0, label
    assert len(V) == 41 and len(ends) == 328 and tests
    return dict(rows=len(tests), vertices=len(V), pairs=dict(observed),
                native_starts=sum(map(len, eligible.values())), variables=0)
