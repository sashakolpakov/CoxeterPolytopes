"""Area and perimeter prices on the common squared edge speeds of long polygons."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_model as am
from . import compact_angular_sizes as sizes
from . import compact_angular_unequal as unequal
from . import compact_incenter_example
from .compact_angular_model import cert, join, root

DESCRIPTION = "research/global_formulation/compact_angular_isoperimetry.md"
SUPPLEMENTS = (am.DESCRIPTION, sizes.DESCRIPTION, unequal.DESCRIPTION,
               "research/global_formulation/compact_angular_speed.md",
               "research/global_formulation/compact_angular_dual.md",
               "research/global_formulation/compact_inradius_moments.md",
               "research/global_formulation/compact_angular_model.py",
               "research/global_formulation/compact_angular_sizes.py",
               "research/global_formulation/compact_angular_unequal.py",
               "research/global_formulation/compact_angular_speed.py",
               "research/global_formulation/compact_angular_dual.py",
               "research/global_formulation/compact_distances.py",
               "research/global_formulation/compact_incenter_example.py")
GRID = 10**9


@lru_cache(None)
def multipliers():
    """Lower prices on C, C/5-P and the sum of W arcsin(k), respectively."""
    p, P = (1+root(5))/2, (1+root(5, True))/2  # phi
    d, D = 1/root(5, True), 1/root(5)           # D_0 squared
    r, R = root(1+d), root(1+D, True)
    s, S = root((p-1)/2), root((P-1)/2, True)
    t = root((p+1)/2)
    # A has only positive factors. In B the subtracted term needs an upper bound.
    a = root(d)*(p/2)*r*(t*r+1)/S
    b = (1+d)*3/(2*root(P, True))-D*(P/2)*R/s
    assert a > 0 and b > 0
    # L_infty - L_0 = log((3+2 sqrt(2))/(phi+sqrt(phi))).
    x, y = 3+2*root(2), P+root(P, True)
    q = (x-y)/(x+y)
    assert 0 < q < 1
    gap = 2*sum(q**(2*j+1)/(2*j+1) for j in range(10))
    base = cert.floor(1+3*d, GRID)
    surplus = cert.floor(4*cert.PI0*a+10*b*gap, GRID)
    mixture = cert.floor(2*(a+root(2)*b), GRID)
    return base, surplus, mixture


@lru_cache(None)
def angle(k):
    """Lower enclosure of arcsin(k) in radians for a lower cosine k."""
    assert 0 <= k < 1
    return max(Q(), cert.atan(cert.floor(k/root(1-k*k, True)))[0])


def lower_cosines(n):
    lower, _ = unequal.categories(n)
    for key, k in sorted(lower.items()):
        if key[1] > 2:
            k = max(k, Q(1, 2))
        assert 0 <= k < 1
        yield key, k


def rows(n):
    """All size-five keys of the parent table, grouped only by retained components."""
    assert n in (8, 9, 10)
    base, surplus, mixture = multipliers()
    groups = defaultdict(dict)
    for key, k in lower_cosines(n):
        row = groups[key[0]]
        row[join("face_speed", 5, *key)] = 1
        row[join("size_angle", 5, *key)] = surplus
        row[join("size_z", 5, *key)] = -base-surplus/5-cert.floor(mixture*angle(k), GRID)
    for r, row in sorted(groups.items()):
        yield "ge", join("isoperimetry_speed", r), row


def control(fixture):
    """Evaluate each row polygon by polygon, summing the common turn price exactly."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
    n = 8
    allowed = sorted({T for group in am.scope(n, False).values() for T in group})
    lower = dict(lower_cosines(n))
    edges = defaultdict(list)
    polygons = defaultdict(list)
    for p, I in enumerate(vertices):
        for i in I:
            edges[frozenset(I)-{i}].append(p)
    for p, I in enumerate(vertices):
        parts = am.match_components(I, G, allowed)
        info = {node: (a, T, i) for a, (T, L) in enumerate(parts) for i, node in enumerate(L)}
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F)
        H = -dot(z, rays[p])
        assert H.sign() > 0
        M = H*H/norms[p]
        speed = {}
        for i in I:
            q, = set(edges[frozenset(I)-{i}])-{p}
            g = dot(rays[p], rays[q])
            square = 1-norms[p]*norms[q]/(g*g)
            assert square.sign() > 0 and (1-square).sign() > 0
            speed[i] = M*square
        for u, v in combinations(range(n), 2):
            i, j = I[u], I[v]
            a, T, h = info[i]
            b, U, l = info[j]
            if a == b:
                key = sizes.category(len(parts), T, h, l)[0]
            else:
                key = sizes.outside(len(parts), am.degrees(T)[h], am.degrees(U)[l])
            k = lower[key]
            kk = C[u][v]*C[u][v]/(C[u][u]*C[v][v])
            assert C[u][v].sign() >= 0 and (kk-k*k).sign() >= 0 and (1-kk).sign() > 0
            J = tuple(sorted(set(I)-{i, j}))
            polygons[J].append((key, speed[i]+speed[j]))

    tests = list(rows(n))
    assert len({label for _, label, _ in tests}) == len(tests)
    counts = Counter()
    active = set()
    for J, corners in polygons.items():
        m = len(corners)
        counts[min(m, 5)] += 1
        if m < 5:
            continue
        C = fixture.inverse([[G[i][j] for j in J] for i in J], F)
        W = delta+sum((C[a][b]*f[i]*f[j] for a, i in enumerate(J)
                       for b, j in enumerate(J)), F(0))
        assert W.sign() > 0 and len({key[0] for key, _ in corners}) == 1
        used = 0
        for kind, label, row in tests:
            assert kind == "ge" and row
            turns = {row.get(join("size_angle", 5, *key), 0) for key, _ in corners}
            price, = turns
            # The sum of the actual size_angle columns on this polygon is W.
            value = W*price
            for key, speed in corners:
                assert row.get(join("face_speed", 5, *key), 0) == int(price > 0)
                value += speed*row.get(join("face_speed", 5, *key), 0)
                value += W*row.get(join("size_z", 5, *key), 0)
            assert value.sign() >= 0, (label, J, value.encoded())
            if price:
                active.add(label)
                used += 1
        assert used == 1
    assert counts == {3: 132, 4: 168, 5: 16} and active
    return dict(rows=len(tests), variables=0, active_rows=len(active),
                center=center, polygons_by_size=dict(counts),
                corners=sum(map(len, polygons.values())), actual_speeds=True,
                actual_polygon_weights=True, full_turns=True)
