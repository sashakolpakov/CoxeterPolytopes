"""Edge prices from the three connected types, with exact slope checks."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_curvature as curv
from . import compact_incenter_example
from .compact_angular_model import join, scope

DESCRIPTION = "research/global_formulation/compact_angular_connected.md"
SUPPLEMENTS = (
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/data.py",
    "research/global_formulation/compact_incenter_example.py",
    *("research/global_formulation/compact_angular_"+s for s in (
        "model.md", "model.py", "links.md", "curvature.py")))


@lru_cache(None)
def deleted(T, i):
    return curv.split(curv.weights(T), set(range(T[1]))-{i})


def test(T):
    """Return the rational certificate and the price per retaining diagram."""
    f, n = T
    assert n in (8, 9, 10)
    if f == "A":
        N = n+1
        I = [2, 3, 4, N-4, N-3, N-2]
        side = (290, 350, 375) if n == 8 else (300, 363, 397)
        b = [Q(v, 100) for v in side+side[::-1]]
        K = [[10*(min(i, j)-Q(i*j, N)) for j in I] for i in I]
        assert (4*Q(809, 1000)-1)**2 < 5
        C = [1+Q(809, 1000)*Q(2*i*(N-i), N) for i in I]
        scale = 10
    else:
        assert f in ("B", "D")
        k = min(6, n-3) if f == "B" else n-2
        I = [1, 2, k]
        b = [Q(v, 1000) for v in (643, 1189, {5: 2060, 6: 2295, 7: 2475, 8: 2655}[k])]
        K = [[Q(min(i, j)) for j in I] for i in I]
        assert Q(14142, 10000)**2 < 2
        C = [Q(24142, 10000)*i+int(i > 1) for i in I]
        scale = 1
    slopes = [(u-v)/(i-j) for u, v, i, j in zip(b, [Q()]+b[:-1], I, [0]+I[:-1], strict=True)]
    slopes.append(-slopes[0] if f == "A" else Q())
    g = [(a-c)/scale for a, c in zip(slopes[:-1], slopes[1:], strict=True)]
    assert min(g) >= 0
    assert [sum(x*y for x, y in zip(row, g, strict=True)) for row in K] == b
    beta = sum(u*v for u, v in zip(g, b, strict=True))
    assert n == 8 or beta > 1
    charge = {}
    for a, i in enumerate(I):
        assert b[a]**2*(C[a]+1) <= K[a][a]*(C[a]-1)
        price = g[a]*b[a]
        sig = deleted(T, i-1)
        assert charge.setdefault(sig, price) == price
        # An unmatched release cannot share this retaining diagram.
        assert all(j+1 in I for j in range(n) if deleted(T, j) == sig)
    return beta, charge


def rows(n):
    assert n in (8, 9, 10)
    for f in "ABD":
        T = (f, n)
        beta, charges = test(T)
        row = Counter({join("copies", 1, T): -beta, join("energy", 1, T): 1})
        for c, types in scope(n, False).items():
            for E in types:
                if E == T:
                    continue
                for j in range(E[1]):
                    left = deleted(E, j)
                    price = max((p for sig, p in charges.items()
                                 if len(sig) == c-1+len(left) and Counter(left) <= Counter(sig)),
                                default=Q())
                    if price:
                        row[join("copies", c, E)] += price
                        row[join("axis", c, E, j)] -= price
        yield "ge", join("connected_transfer", f), dict(row)
    if n < 9:
        return
    for r in range(2, n-5):
        B = ("B", r)
        row = {join("face_single", r, B): -2}
        for T in curv.schema(n):
            if r <= T[1] < n:
                A = curv.weights(T)
                count = sum(curv.split(A, I) == (B,) for I in combinations(A, r))
                # One terminal subpath in B, either orientation in F4 at rank three.
                expected = {2: 1, 3: 2}.get(r, 0) if T == ("F", 4) else int(T[0] == "B")
                assert count == expected
                if count:
                    row[join("face_single", n, T)] = count
        yield "ge", join("connected_double_tail", r), row


def control(fixture):
    """Recover all receiving directions at all vertices from original H8 roots."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, _ = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    point = defaultdict(lambda: F(0))
    counts = Counter()
    prices = {str(n)+t: str(test((t, n))[0]) for n in (8, 9, 10) for t in "ABD"}
    for p, V in enumerate(vertices):
        hp = dot(z, rays[p])
        H2 = hp*hp/norms[p]
        A = {i: {} for i in V}
        for i, j in combinations(V, 2):
            x = -G[i][j]
            if x.sign():
                label = 3 if x == 1 else 4 if x*x == 2 else 5
                assert label != 5 or x == F(Q(1, 2), Q(1, 2))
                A[i][j] = A[j][i] = label
        c = len(curv.split(A, V))
        remaining, energy = set(V), F(0)
        while remaining:
            U = [remaining.pop()]
            for i in U:
                for j in A[i]:
                    if j in remaining:
                        remaining.remove(j)
                        U.append(j)
            E, = curv.split(A, U)
            C = fixture.inverse([[G[i][j] for j in U] for i in U], F)
            point[join("copies", c, E)] += H2
            for a, i in enumerate(U):
                u = sum((C[a][b]*f[j] for b, j in enumerate(U)), F(0))
                energy += f[i]*u
                point[join("energy", c, E)] += f[i]*u
                X2 = u*u/C[a][a]
                assert (H2-X2).sign() > 0
                sig = curv.split(A, set(U)-{i})
                J = [j for j in range(len(U)) if deleted(E, j) == sig]
                assert J
                for j in J:
                    point[join("axis", c, E, j)] += X2/len(J)
                counts["directions"] += 1
        assert energy+delta == H2
        counts["vertices"] += 1
    for kind, tag, row in rows(8):
        assert kind == "ge" and tag.startswith("connected_transfer_")
        value = sum((point[k]*v for k, v in row.items()), F(0))
        assert value.sign() >= 0, tag
        counts["rows"] += 1
        counts["strict"] += int(value.sign() > 0)
    return dict(beta=prices, **counts)
