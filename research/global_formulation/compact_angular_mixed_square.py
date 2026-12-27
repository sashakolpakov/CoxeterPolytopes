"""Degree prices for mixed component products, with no additional observations."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

from . import compact_angular_model as am
from . import compact_incenter_example
from .compact_all_vertices import bracket
from .compact_angular_model import join

DESCRIPTION = "research/global_formulation/compact_angular_mixed_square.md"
SUPPLEMENTS = (am.DESCRIPTION, am.cert.DESCRIPTION,
               "research/global_formulation/compact_angular_unequal.md",
               "research/global_formulation/compact_inradius_moments.md",
               "research/global_formulation/compact_angular_model.py",
               "research/global_formulation/compact_angular_dual.py",
               "research/global_formulation/compact_distances.py",
               "research/global_formulation/data.py",
               "research/global_formulation/compact_all_vertices.py",
               "research/global_formulation/compact_incenter_example.py",
               "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
               "data/known_examples/bugaenko_compact_h8.json")


def prices(types):
    """Indicators, signed pairs and full contrasts, up to simultaneous sign."""
    degrees = sorted({a for T in types for a in am.degrees(T)})
    assert degrees and set(degrees) <= set(range(4))
    for values in product((0, 1, -1), repeat=len(degrees)):
        support = [v for v in values if v]
        if not support or support[0] < 0:
            continue
        if -1 in support and len(support) not in (2, len(degrees)):
            continue
        w = [0]*4
        for a, v in zip(degrees, values, strict=True):
            w[a] = v
        yield tuple(w)


def square(c, T, w):
    """Upper enclosure of (3) for one type and component count."""
    s = [w[a] for a in am.degrees(T)]
    row = defaultdict(Q)
    # For the pool this already gives 2 w_1^2 per node, by Cauchy.
    for i, v in enumerate(s):
        row[join("axis", c, T, i)] = v*sum(s)
    if T != am.BIG and len(s) >= 2:
        lo, hi = am.cert.data_at(T)[2:4]
        for i, j in combinations(range(len(s)), 2):
            p = s[i]*s[j]
            if p:
                k = (hi if p > 0 else lo)[i][j]
                row[join("copies", c, T)] -= p*(1-k)
                row[join("direction_in", c, T, i, j)] = p*(1+k)
    else:
        assert len(s) == 1 or am.degrees(T) == (1, 1)
    return {name: v for name, v in row.items() if v}


def rows(n):
    """Both sides of (2), using equal shares and shares proportional to rank."""
    assert n in (8, 9, 10)
    count = 0
    for c, types in am.scope(n, False).items():
        if c == 1:
            continue
        pairs = sorted({(a, b) for T, U in product(types, repeat=2)
                        if am.types_together(n, c, T, U)
                        for a in am.freq(T) for b in am.freq(U) if a <= b})
        for w in prices(types):
            tag = "".join(str(1+v) for v in w)
            R = {join("dot_out", c, a, b): (1+(a != b))*w[a]*w[b]
                 for a, b in pairs if w[a]*w[b]}
            families = []
            if any(v < 0 for v in R.values()):
                families.append("lower")
            if any(v > 0 for v in R.values()):
                families.append("count")
                if c != n:
                    families.append("rank")
            if not families:
                continue
            P = {T: square(c, T, w) for T in types}
            for family in families:
                row = {name: (v if family == "lower" else -v) for name, v in R.items()}
                for T, block in P.items():
                    factor = (1 if family == "lower" else c-1 if family == "count"
                              else Q(n-T[1], T[1]))
                    # Each type has its own columns, disjoint also from R.
                    row.update({name: factor*v for name, v in block.items()})
                count += 1
                assert count <= 500
                yield "ge", join("mixed_square", family, c, tag), row


def rational_root(x):
    if x >= 0:
        q = Q(isqrt(x.numerator), isqrt(x.denominator))
        if q*q == x:
            return q
    return None


def field_root(x, F):
    """Return a verified positive square root in Q(sqrt(5)), if available."""
    a, b = x.a, x.b
    norm = rational_root(a*a-5*b*b)
    if norm is None:
        return None
    for d in (norm, -norm):
        r = rational_root((a+d)/2)
        if r:
            t = F(r, b/(2*r))
        elif r == 0 and b == 0:
            s = rational_root(a/5)
            if s is None:
                continue
            t = F(0, s)
        else:
            continue
        if t*t == x:
            return t if t.sign() > 0 else -t
    return None


def control(fixture):
    """Assemble actual H8 measurements, combining like radicals before rounding."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
    scope = am.scope(8, False)
    allowed = sorted({T for group in scope.values() for T in group})
    point = defaultdict(lambda: defaultdict(lambda: F(0)))
    roots = [F(1)]
    classes = {}

    def add_radical(name, coefficient, r):
        assert r.sign() > 0
        key = r.a, r.b
        if key not in classes:
            for j, s in enumerate(roots):
                t = field_root(r/s, F)
                if t is not None:
                    classes[key] = j, t
                    break
            else:
                classes[key] = len(roots), F(1)
                roots.append(r)
        j, t = classes[key]
        assert t.sign() > 0 and t*t*roots[j] == r
        point[name][j] += coefficient*t

    inside = outside = 0
    for I, ray, norm in zip(vertices, rays, norms, strict=True):
        H = -dot(z, ray)
        assert H.sign() > 0
        m = H*H/norm
        parts = am.match_components(I, G, allowed)
        c = len(parts)
        check = delta
        axes = []
        for a, (T, L) in enumerate(parts):
            assert T in scope[c]
            C = fixture.inverse([[G[i][j]/2 for j in L] for i in L], F)
            u = [sum((q*f[j] for q, j in zip(row, L, strict=True)), F(0)) for row in C]
            check += sum((v*f[j] for v, j in zip(u, L, strict=True)), F(0))/2
            point[join("copies", c, T)][0] += m
            x = []
            for i, v in enumerate(u):
                assert v.sign() > 0 and C[i][i].sign() > 0
                x.append(v*v/(2*C[i][i]))
                point[join("axis", c, T, i)][0] += x[i]
                axes.append((a, am.degrees(T)[i], C[i][i], v))
            for i, j in combinations(range(len(L)), 2):
                inside += 1
                r, s = C[i][i]*C[j][j], C[i][j]
                denom = r-s*s
                assert denom.sign() > 0 and s.sign() >= 0
                if T == am.BIG:
                    assert am.degrees(T) == (1, 1) and (25*s*s-16*r).sign() >= 0
                    continue
                lo, hi = am.cert.data_at(T)[2:4]
                assert (s*s-r*lo[i][j]*lo[i][j]).sign() >= 0
                assert (r*hi[i][j]*hi[i][j]-s*s).sign() >= 0
                A, B = m-x[i]-x[j], u[i]*u[j]-s*m
                name = join("direction_in", c, T, i, j)
                point[name][0] += (A*r-B*s)/denom
                add_radical(name, (B-A*s)/denom, r)
        assert check == m and len(axes) == 8
        for (a, h, d, u), (b, k, e, v) in combinations(axes, 2):
            if a == b:
                continue
            outside += 1
            r = d*e
            name = join("dot_out", c, min(h, k), max(h, k))
            add_radical(name, u*v*(1+(h == k))/(2*r), r)
    assert inside+outside == 41*28 and outside > 0
    intervals = [bracket(r, True, 1 << 100) for r in roots]
    tests = list(rows(8))
    assert len({label for _, label, _ in tests}) == len(tests)
    active = 0
    for kind, label, row in tests:
        assert kind == "ge" and row
        values = defaultdict(lambda: F(0))
        for name, price in row.items():
            for j, x in point.get(name, {}).items():
                values[j] += x*price
        active += bool(values)
        lower = sum((x*intervals[j][int(x.sign() < 0)] for j, x in values.items()), F(0))
        assert lower.sign() >= 0, (label, lower.encoded())
    assert active
    return dict(rows=len(tests), variables=0, active_rows=active, center=center,
                vertices=len(vertices), inside_pairs=inside, outside_pairs=outside,
                square_classes=len(roots), actual_products=True, actual_widths=True)
