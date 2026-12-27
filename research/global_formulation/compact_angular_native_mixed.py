"""A singleton exchange forces length in every other direction."""
from collections import defaultdict
from fractions import Fraction as Q

from . import compact_angular_native as native
from . import compact_angular_rank_pairs as pairs
from .compact_angular_model import element_value, join
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_native_mixed.md"
SUPPLEMENTS = (native.DESCRIPTION, *native.SUPPLEMENTS, pairs.DESCRIPTION, *pairs.SUPPLEMENTS,
               *("research/global_formulation/compact_angular_"+s for s in
                 ("native.py", "rank_pairs.py", "rank_parts.py", "model.py", "signs.py",
                  "surplus.md", "matching.md", "rank_prices.md")))
rp, A1 = pairs.rp, native.A1
ALL = (44, 100, 260, 644)
NATIVE = (12, 20, 32)


def rows(n):
    assert n in (8, 9, 10)
    for L in rp.parts(n):
        s = L.count(1)
        if not s:
            continue
        tag = rp.label(L)
        x, z = native.var(L, "x"), native.var(L, "z")
        mixed = {rp.name(L, "mass"): s, x: -1, z: -1}
        cost = {rp.name(L, "energy", A1): 1, rp.name(L, "reversed", A1, 0): 1, x: -2}
        yield "ge", join("native_mixed_gap", tag), combine((44, cost), (-1, mixed))

        # At slot j of T count all singleton starts outside that occurrence.
        # Keep separate sums by rank for the price using native starts alone.
        by_rank = defaultdict(list)
        for T in sorted(rp.types(n, L)):
            q = s-int(T == A1)
            if not q:
                continue
            debit = {pairs.var(L, key, A1, T): 1 for key in ("charge", "retained_reverse")}
            for j in range(T[1]):
                w = {rp.name(L, "copies", T): 1, rp.name(L, "axis", T, j): -1}
                y = {rp.name(L, "reversed", T, j): 1}
                by_rank[T[1]].append((w, y))
                for a in ALL:
                    assert a >= 44
                    row = combine((a, debit), (q*Q(8, a-8), y), (-q, w))
                    yield "ge", join("native_mixed_all", tag, T, j, a), row

        for r, terms in sorted(by_rank.items()):
            q, k = s-int(r == 1), r*(L.count(r)-int(r == 1))
            assert q > 0 and k > 0
            w = combine(*((q, W) for W, _ in terms), (-k, mixed))
            y = combine(*((q, Y) for _, Y in terms))
            for a in NATIVE:
                row = combine((2*a*k, {x: 1}), (Q(8, a-8), y), (-1, w))
                yield "ge", join("native_mixed_only", tag, r, a), row


def control(fixture):
    """Recover every singleton and partner from the H8 vertices, using exact squares."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    point = pairs.control_point(fixture, sample)
    z, center = rp.rev.compact_incenter_example.center(sample)
    M = [dot(z, p)*dot(z, p)/v for p, v in zip(rays, norms, strict=True)]
    f = [-dot(z, w) for w in walls]
    allowed = sorted({T for group in rp.scope(8, False).values() for T in group})
    profiles, singles = [], []
    axes, incidence = {}, defaultdict(list)
    for p, I in enumerate(vertices):
        parts = rp.rev.am.match_components(I, G, allowed)
        profiles.append(tuple(sorted(T[1] for T, _ in parts)))
        singles.append({nodes[0] for T, nodes in parts if T == A1})
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F)
        for a, i in enumerate(I):
            u = sum((C[a][b]*f[j] for b, j in enumerate(I)), F(0))
            axes[p, i] = u*u/C[a][a]
            incidence[frozenset(I)-{i}].append((p, i))

    ends, lengths = {}, {}
    for (p, i), (q, h) in incidence.values():
        ends[p, i], ends[q, h] = (q, h), (p, i)
        product = dot(rays[p], rays[q])
        t = product*product/(norms[p]*norms[q])-1
        assert t.sign() > 0 and M[p]-axes[p, i] == M[q]-axes[q, h]
        lengths[p, i] = lengths[q, h] = t
    assert len(ends) == 328
    both = one = comparisons = 0
    for p, I in enumerate(vertices):
        L = profiles[p]
        for i in singles[p]:
            q, h = ends[p, i]
            d = axes[p, i]+axes[q, h]
            is_native = h in singles[q]
            if is_native:
                both += 1
                assert L == profiles[q]
                point[native.var(L, "x")] += axes[p, i]
                point[native.var(L, "z")] += M[p]-axes[p, i]
            else:
                one += 1
                assert (43*lengths[p, i]-2).sign() >= 0 and (44*d-M[p]).sign() >= 0
            for j in I:
                if i == j:
                    continue
                other, g = ends[p, j]
                w, y = M[p]-axes[p, j], axes[other, g]
                if is_native:
                    assert (4*lengths[p, i]*lengths[p, j]-1).sign() >= 0
                    assert (16*d*(w+2*y)-w*w).sign() >= 0
                for a in ((*ALL, *NATIVE) if is_native else ALL):
                    assert ((a-8)*(a*d-w)+8*y).sign() >= 0
                comparisons += 1
    size = positive = 0
    for kind, tag, row in rows(8):
        sign = element_value(row, point, F).sign()
        assert kind == "ge" and sign >= 0, tag
        size += 1
        positive += sign > 0
    assert comparisons == 7*(both+one) and 0 < positive <= size
    return dict(rows=size, positive=positive, variables=0, vertices=len(vertices), center=center,
                native_ends=both, mixed_ends=one, ordered_comparisons=comparisons)
