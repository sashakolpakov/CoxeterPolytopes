"""Four-face Gauss--Bonnet with the same squared projection heights as the turns."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from . import compact_angular_pair_charge as pair
from . import compact_angular_quartet_charge as four
from . import compact_angular_near_walls as near
from . import compact_angular_radial_flux as radial
from . import compact_angular_shared_height as heights
from . import compact_angular_unequal as unequal
from .compact_angular_signs import combine, join

am, div, series = unequal.am, radial.div, radial.series
DESCRIPTION = "research/global_formulation/compact_angular_weighted_four.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    *(p for module in (pair, four, near, radial, heights) for p in
      (module.DESCRIPTION, *module.SUPPLEMENTS)),
    unequal.DESCRIPTION, unequal.sizes.DESCRIPTION,
    *("research/global_formulation/compact_angular_"+s for s in (
        "pair_charge.py", "quartet_charge.py", "near_walls.py", "radial_flux.py",
        "shared_height.py", "unequal.py", "sizes.py", "contact_moments.py",
        "rank_parts.py", "contraction.md", "support_turns.md")))))
SIZES = (3, 4, 5)
# y is the trial mean reciprocal cosh on the three kinds of sector.
SLOPES = ((Q(1),)*3, (Q(3, 4),)*3, (Q(1, 2),)*3,
          (Q(19, 20), Q(7, 8), Q(2, 3)), (Q(7, 8), Q(3, 4), Q(1, 2)))


def retaining(r, S):
    return tuple(map(series.pool, S))+(div.curv.A1,)*(r-series.weight(S))


def budgets(r, c):
    """Upper coefficient of E and subtracted coefficient of J at a polygon."""
    assert 1 <= c <= r
    count = comb(r, 2)
    assert r >= 6
    if c == r:
        # Average L at orthogonal axes is at most 2/r.
        t = Q(2, r)
        B = count*t*(1-t)
        return B, B*t/3
    bonds = r-c
    total = count-bonds*(1-am.root(3, True)/2)
    right = count-comb(r-c+1, 2)
    others = count-right-bonds
    assert others >= 0
    return total/4, Q(5*right+4*others, 128)+bonds*5*am.root(3)/512


def angles(n):
    """One pair of enclosures for every full parent size key."""
    low, _ = unequal.categories(n)
    high = defaultdict(Q)
    for *_, key, _, h in unequal.corners(n):
        high[key] = max(high[key], h)
    return {key: (Q(1, 4)+am.excess(l, False)/2,
                  Q(1, 4)+am.excess(high[key], True)/2) for key, l in low.items()}


def put(row, key, value):
    if value:
        row[key] += value


def rows(n):
    assert n in (8, 9, 10)
    r = n-2
    costs = heights.cost_table(n)
    price = {S: 1+sum(costs[T] for T in retaining(r-2, S)) for S in series.indices(r-2)}
    lower = {S: 1+sum(costs[T] for T in retaining(r, S)) for S in series.indices(r)}
    beta = angles(n)
    # At a polygon the first entry in the angle key is its component count.
    assert all(1 <= key[0] <= r and 0 < l <= h <= Q(1, 2) for key, (l, h) in beta.items())
    base = combine((-16, near.count(n, 4, 4)), (-5, near.count(n, 4, 0)),
                   (4, near.count(n, 4, 2)), (1, four.upper(n)))
    factor = am.up(8/am.cert.PI0)
    losses = {}
    for S in lower:
        targets = tuple(U for U, *_ in div.channels(2, r, S))
        losses[S] = min(price[U] for U in targets)
        assert 1 <= losses[S] <= lower[S]

    for index, ys in enumerate(SLOPES):
        # Compare measured energy/area with the ordinary integrals at each c.
        for c in range(1, r+1):
            out = Counter()
            for key, (_, h) in beta.items():
                if key[0] != c:
                    continue
                for j, y in zip(SIZES, ys, strict=True):
                    put(out, join("size_z", j, *key), y*y*h)
                    put(out, join("size_angle", j, *key), 1-2*y)
            for S, a in lower.items():
                if len(retaining(r, S)) == c:
                    key = "div_volume" if index == 0 else "div_energy"
                    put(out, join(key, 2, *S), -a)
            assert out
            yield "ge", join("four_sector", c, index), dict(out)

    table = {}
    for c in range(1, r+1):
        B, D = budgets(r, c)
        assert B > 2*D >= 0
        table[c] = B, D, pair.lower(r, c)
    for cash in (0, 1, 2):
        common = Counter(base)
        for S, minimum in price.items():
            use = (Q(0), Q(1), minimum)[cash]
            put(common, join("div_volume", 4, *S), 16*use)
            put(common, join("div_energy", 4, *S), -16*(minimum-use))
            put(common, join("div_second", 4, *S), -32*(minimum-use))
        for S in lower:
            components = retaining(r, S)
            B, D, b = table[len(components)]
            R = sum((pair.prices(T)[0] for T in components), Q())
            assert R >= b
            use = (Q(0), Q(1), losses[S])[cash]
            put(common, join("div_volume", 2, *S), -4*(R-b))
            put(common, join("div_energy", 2, *S), -factor*use*B)
            put(common, join("div_second", 2, *S), factor*use*D)
        for index, ys in enumerate(SLOPES):
            out = common.copy()
            for key, (l, h) in beta.items():
                B, D, b = table[key[0]]
                for j, y in zip(SIZES, ys, strict=True):
                    assert 0 < y <= 1
                    # Take a single tangent to the integrated flux at X=1/y.
                    q = factor*(B*y*y-D*y**4)-4*b
                    t = factor*(B*(1-2*y)-D*(1-4*y**3)/3)+4*b
                    put(out, join("size_z", j, *key), q*(h if q >= 0 else l))
                    put(out, join("size_angle", j, *key), t)
            label = join("four_transfer", cash, index)
            yield "ge", label, {k: v for k, v in out.items() if v}


def control(fixture):
    """All H8 incidences, direct angle sums, and worst-case turn errors."""
    n = 8
    sample = fixture.example()
    F, _, dot, walls, G, vertices, _, _, _ = sample
    z, _ = four.compact_incenter_example.center(sample)
    delta, zero = -dot(z, z), F(0)
    f = [-dot(z, w) for w in walls]
    point = defaultdict(lambda: zero)
    # The example constructs a fresh quadratic field class on every call.
    quartet = four.control(fixture, point, sample=sample)
    pairs = pair.control(fixture)
    types = sorted({T for group in am.scope(n, False).values() for T in group})

    def subsets(I):
        return map(frozenset, series.subset_counts(tuple(sorted(I))))

    faces = sorted({J for I in vertices for J in subsets(I)}, key=len)
    volumes, census, vectors = Counter(), Counter(), defaultdict(Counter)
    W, weights, inverses = {}, {}, {}
    for I in faces:
        nodes = sorted(I)
        C = fixture.inverse([[G[i][j] for j in nodes] for i in nodes], F) if nodes else []
        W[I] = delta+sum((f[i]*C[a][b]*f[j] for a, i in enumerate(nodes)
                          for b, j in enumerate(nodes)), zero)
        weights[I] = W[I]-sum((weights[J] for J in subsets(I) if J != I), zero)
        assert weights[I].sign() >= 0
        for J in subsets(I):
            vectors[J][n-len(I)] += 1
        if len(I) == n:
            inverses[I] = {(i, j): C[a][b] for a, i in enumerate(nodes)
                           for b, j in enumerate(nodes)}
        A = tuple(sorted(T for T, _ in am.match_components(nodes, G, types)))
        d = n-len(I)
        census[d, series.monomial(A)] += 1
        for (s, U), coeff in series.direct_angles(A).items():
            if n-s in (2, 4):
                volumes[n-s, U] += (-1)**(d+(n-s)//2)*coeff

    for I in faces:
        d, fv = n-len(I), vectors[I]
        if not I:
            for j in (0, 2, 4):
                point[join("face_units", n-j)] = delta*fv[j]
        elif d >= 4:
            point[join("walk_vertex", d)] += weights[I]*fv[0]
            for j in (2, 4):
                point[join("walks", d, "face", j)] += weights[I]*fv[j]
    for j in (0, 2, 4):
        total = sum((W[I]*vectors[I][j] for I in faces if n-len(I) == 4), zero)
        assert am.element_value(near.count(n, 4, j), point, F) == total

    # Retain an additional check independent of the choice of radial mixture.
    worst = {}
    for d in (2, 4):
        for S in series.indices(n-d):
            V = volumes[d, S]
            E, J = radial.radial_mixture(d, V, census[d, S])
            for key, q in zip(("volume", "energy", "second"), (V, E, J), strict=True):
                name = join("div_"+key, d, *S)
                point[name] = delta*q
                worst[name] = delta*V

    beta, widths, corner_count = angles(n), defaultdict(lambda: zero), 0
    for I, C in inverses.items():
        parts = am.match_components(sorted(I), G, types)
        c = len(parts)
        axes = {i: (h, T, a) for h, (T, nodes) in enumerate(parts)
                for a, i in enumerate(nodes)}
        for i, j in combinations(sorted(I), 2):
            R = I-{i, j}
            h, T, a = axes[i]
            k, U, b = axes[j]
            key = (unequal.sizes.category(c, T, a, b)[0] if h == k else
                   unequal.sizes.outside(c, am.degrees(T)[a], am.degrees(U)[b]))
            assert key in beta and key[0] == len(am.match_components(sorted(R), G, types))
            kk = C[i, j]*C[i, j]/(C[i, i]*C[j, j])
            x, y = W[I]-W[I-{i}], W[I]-W[I-{j}]
            product = (W[I]-x-W[R])*(W[I]-y-W[R])/(W[R]*W[R])
            B = 2*(W[I]-W[R])-x-y
            lo, hi = unequal.turn_interval(kk, product, B/W[R])[:2]
            size = min(5, vectors[R][0])
            assert size in SIZES
            point[join("size_z", size, *key)] += W[R]
            angle = join("size_angle", size, *key)
            point[angle] += W[R]*lo
            widths[angle] += W[R]*(hi-lo)
            corner_count += 1
    assert corner_count == 1148 and pairs["polygons"] == 316
    universal, checked = 0, 0
    for kind, label, row in rows(n):
        assert kind == "ge"
        loss = sum((widths[k]*a for k, a in row.items() if k in widths and a < 0), zero)
        value = am.element_value(row, point, F)+loss
        assert value.sign() >= 0, label
        # The E,J contribution is minimized at E=J=V, since 0 <= eta <= 1
        # and the coefficient of E plus twice the positive part for J is <=0.
        for k, a in row.items():
            if k.startswith("div_second_") and a > 0:
                assert row[k.replace("div_second_", "div_energy_")]+2*a <= 0
        lower = value+sum(((worst[k]-point[k])*a for k, a in row.items() if k in worst), zero)
        assert (value-lower).sign() >= 0
        universal += int(lower.sign() >= 0)
        checked += 1
    return dict(rows=checked, all_radial_moments=universal, direct_faces=len(faces),
                corners=corner_count, quartet=quartet, pair=pairs,
                check="outward turn intervals and volume-matched radial mixtures")
