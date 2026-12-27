"""One H8 control for joint inequalities on weighted and ordinary face volumes."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from .compact_all_vertices import bracket
from .compact_angular_weighted_four import SIZES, am, angles, four, join, near, pair, radial, series, unequal


def polygon_moments(weights, vertices, tags, volumes, unit):
    """Enclose the actual ordinary E,J using both half-edges of every side."""
    @lru_cache(None)
    def leg(I, edge):
        # endpoint at distance l from the foot of the projected center
        x = weights[edge]/weights[I]
        assert x.sign() > 0 and (1-x).sign() > 0
        lo, hi = bracket(weights[I]/weights[edge]-1, True)
        psi = (am.cert.atan(lo)[0], am.cert.atan(hi)[1])
        return psi, bracket(x*(1-x), True)

    @lru_cache(None)
    def side(edge, R):
        x = weights[R]/weights[edge]
        return bracket(x), bracket(1-x, True)

    sums = defaultdict(lambda: [Q(), Q(), Q(), Q()])
    for I in vertices:
        for i in I:
            edge = tuple(k for k in I if k != i)
            angle, product = leg(I, edge)
            for j in edge:
                R = tuple(k for k in edge if k != j)
                A, kappa = side(edge, R)
                entry = sums[tags[R]]
                for k in (0, 1):
                    entry[k] += kappa[k]*angle[k]
                    entry[2+k] += A[k]*kappa[k]*(angle[k]+product[k])/2
    ranges = {}
    for S, p in sums.items():
        V = volumes[2, S]
        lower = p[0]/(2*am.cert.PI1)-V
        upper = p[1]/(2*am.cert.PI0)-V
        j0 = (p[2]/(2*am.cert.PI1)+lower)/3
        j1 = (p[3]/(2*am.cert.PI0)+upper)/3
        assert 0 < j0 <= j1 < lower <= upper < V
        assert j1-j0 < Q(1, 10**8) and upper-lower < Q(1, 10**8)
        ranges[join(2, *S)] = (unit*lower, unit*upper, unit*j0, unit*j1)
    return ranges


def evaluate(fixture, families):
    sample = fixture.example()
    F, _, dot, normals, G, vertices, rays, norms, _ = sample
    n, zero = 8, F(0)
    z = four.compact_incenter_example.center(sample)[0]
    delta = -dot(z, z)
    f = [-dot(z, wall) for wall in normals]
    point = defaultdict(lambda: zero)
    quartet = four.control(fixture, point, sample=sample)
    pairs = pair.control(fixture)
    allowed = sorted({T for group in am.scope(n, False).values() for T in group})
    incident = defaultdict(list)
    for v, nodes in enumerate(vertices):
        for J in series.subset_counts(tuple(sorted(nodes))):
            incident[J].append(v)
    h2 = [dot(z, ray)*dot(z, ray)/norm for ray, norm in zip(rays, norms, strict=True)]
    weights, W, parts, tags, inverses = {}, {}, {}, {}, {}
    volumes, census, fv = Counter(), Counter(), defaultdict(Counter)
    endpoints = {}
    for I in sorted(incident, key=len):
        d = n-len(I)
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F) if I else ()
        W[I] = delta+sum((f[i]*C[a][b]*f[j] for a, i in enumerate(I)
                          for b, j in enumerate(I)), zero)
        mass = W[I]
        for J in series.subset_counts(I):
            fv[J][d] += 1
            if J != I:
                mass -= weights[J]
        assert mass.sign() >= 0
        weights[I] = mass
        if d == 0:
            v, = incident[I]
            assert W[I] == h2[v]
            inverses[I] = C
        parts[I] = am.match_components(I, G, allowed)
        A = tuple(sorted(T for T, _ in parts[I]))
        S = tags[I] = series.monomial(A)
        census[d, S] += 1
        for mu in series.subset_counts(S):
            point[series.column(len(I), mu)] += delta/series.scale(mu)
        for (s, U), value in series.direct_angles(A).items():
            if n-s in (2, 4, 6, 8):
                volumes[n-s, U] += (-1)**(d+(n-s)//2)*value
        if d in (2, 4, 6, 8):
            # H is convex along each geodesic, hence bounded by vertex values.
            edge = min(bracket(W[I]/h2[v], False, 1 << 18)[0] for v in incident[I])
            assert 0 < edge <= 1
            endpoints[d, S] = min(endpoints.get((d, S), Q(1)), edge)

    for I, w in weights.items():
        d = n-len(I)
        if I and d >= 4:
            point[join("walk_vertex", d)] += w*fv[I][0]
            for j in (2, 4, 6):
                if d >= j:
                    point[join("walks", d, "face", j)] += w*fv[I][j]
    for d in (4, 6, 8):
        for j in range(0, d+1, 2):
            check = sum((W[I]*fv[I][j] for I in incident if n-len(I) == d), zero)
            assert am.element_value(near.count(n, d, j), point, F) == check

    radial_tags = []
    for d in (2, 4, 6, 8):
        for S in series.indices(n-d):
            V = volumes[d, S]
            E, J = radial.radial_mixture(d, V, census[d, S])
            tag = join(d, *S)
            if V:
                radial_tags.append((tag, endpoints[d, S]))
            for name, value in (("volume", V), ("energy", E), ("second", J)):
                point[join("div_"+name, tag)] = delta*value

    ranges = polygon_moments(W, inverses, tags, volumes, delta)
    right = {join("size_width", size, *key) for key in angles(n) if not key[2]
             for size in SIZES}
    errors = defaultdict(lambda: zero)
    turns = defaultdict(lambda: [Q(), Q()])
    for I, C in inverses.items():
        axes = {i: (a, T, k) for a, (T, nodes) in enumerate(parts[I]) for k, i in enumerate(nodes)}
        c = len(parts[I])
        def drop(*ids):
            return tuple(t for t in I if t not in ids)
        for a, b in combinations(range(n), 2):
            i, j = I[a], I[b]
            h, T, u = axes[i]
            k, U, v = axes[j]
            key = (unequal.sizes.category(c, T, u, v)[0] if h == k else
                   unequal.sizes.outside(c, am.degrees(T)[u], am.degrees(U)[v]))
            R = drop(i, j)
            assert key[0] == len(parts[R])
            tag = join(min(len(incident[R]), 5), *key)
            kk = C[a][b]*C[a][b]/(C[a][a]*C[b][b])
            base = W[R]
            x, y = W[drop(i)]-base, W[drop(j)]-base
            cross = W[I]-base-x-y
            assert x.sign() > 0 and y.sign() > 0 and cross.sign() >= 0
            lo, hi, _, _ = unequal.turn_interval(kk, x*y/(base*base), (x+y)/base)
            turns[R][0] += lo
            turns[R][1] += hi
            for name, value in (("z", base), ("b", x+y), ("c", cross), ("angle", base*lo)):
                point[join("size_"+name, tag)] += value
            errors[join("size_angle", tag)] += base*(hi-lo)
            if not kk.sign():
                assert not cross.sign()
                assert join("size_width", tag) in right
                p, q = bracket(x*y, True)
                point[join("size_width", tag)] += base+2*p
                errors[join("size_width", tag)] += 2*(q-p)
    assert all(a <= 1 <= b for a, b in turns.values()) and len(turns) == 316
    assert sum(len(incident[I]) for I in turns) == 1148
    counts = series.transfers(n, False)
    for d in (0, 2, 4, 6, 8):
        for S in series.indices(n-d):
            for j in {0, d}:
                direct = sum(fv[I][j] for I in incident if len(I) == n-d and tags[I] == S)
                assert am.element_value(counts[n-d, S, j], point, F) == delta*direct

    def lower(a, b, x):
        # Minimize aη+bη² on [x,1] without floating point.
        ans = min(a+b, a*x+b*x*x)
        if b > 0 and x <= -a/(2*b) <= 1:
            ans = min(ans, -a*a/(4*b))
        return ans

    summary = {}
    for family in families:
        tested, universal, actual, mixtures, integrated = 0, 0, 0, 0, 0
        for kind, label, row in family.rows(n):
            assert kind == "ge"
            assert all(k in right for k in row if k.startswith("size_width_"))
            loss = sum((errors[k]*a for k, a in row.items() if k in errors and a < 0), zero)
            base = am.element_value(row, point, F)+loss
            worst, local, direct = base, base, base
            for tag, minimum in radial_tags:
                en, sq = join("div_energy", tag), join("div_second", tag)
                a, b = Q(row.get(en, 0)), Q(row.get(sq, 0))
                if a or b:
                    v = point[join("div_volume", tag)]
                    contribution = point[en]*a+point[sq]*b
                    worst += v*lower(a, b, Q())-contribution
                    local += v*lower(a, b, minimum)-contribution
                    if tag in ranges:
                        emin, emax, jmin, jmax = ranges[tag]
                        direct += ((emin if a >= 0 else emax)*a+
                                   (jmin if b >= 0 else jmax)*b-contribution)
                    else:
                        direct += v*lower(a, b, minimum)-contribution
            assert (local-worst).sign() >= 0
            assert max(base.sign(), direct.sign()) >= 0, (label, base.encoded(), direct.encoded())
            universal += int(worst.sign() >= 0)
            actual += int(local.sign() >= 0)
            mixtures += int(base.sign() >= 0)
            integrated += int(direct.sign() >= 0)
            tested += 1
        summary[family.__name__.split(".")[-1]] = dict(rows=tested,
            all_radial=universal, vertex_envelope=actual, mixture=mixtures,
            polygon_integrals=integrated)
        print(family.__name__, summary[family.__name__.split(".")[-1]], flush=True)
    assert all(s["polygon_integrals"] == s["rows"] for s in summary.values())
    return dict(rows=sum(t["rows"] for t in summary.values()), checks=summary, faces=len(incident),
                corners=1148, quartet=quartet, pair=pairs)
