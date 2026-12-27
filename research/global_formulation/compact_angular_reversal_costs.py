"""Two-end costs for forks, and a strip along an isolated exterior wall."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_curvature as curv
from . import compact_angular_model as am
from . import compact_incenter_example
from .compact_angular_model import join
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_reversal_costs.md"
SUPPLEMENTS = tuple("research/global_formulation/compact_angular_"+s for s in (
    "affine.md", "sperner.md", "strip.md", "endpoint_prices.md", "model.md",
    "retentions.md", "model.py", "retentions.py", "curvature.py", "signs.py"
)) + ("research/global_formulation/data.py", "research/global_formulation/compact_distances.py",
      "research/global_formulation/compact_incenter_example.py",
      "research/global_formulation/compact_inradius_moments.md")
A1, E8 = ("A", 1), ("E", 8)


def col(*key):
    return {join(*key): 1}


@lru_cache(None)
def split(T, i):
    G = curv.weights(T)
    return curv.split(G, (j for j in G if j != i))


@lru_cache(None)
def reverse(n, R):
    """A rooted component and its required untouched occurrences."""
    result = []
    for c, types in am.scope(n, False).items():
        for T in types:
            for j in range(T[1]):
                inside = Counter(split(T, j))
                if inside <= Counter(R) and len(R) == c-1+sum(inside.values()):
                    outside = tuple(sorted((Counter(R)-inside).elements()))
                    assert sum(D[1] for D in outside)+T[1] == n
                    result.append((c, T, j, outside))
    return tuple(result)


def options(n, c, T):
    if c == 1:
        assert n == T[1]
        return [()]
    if c == 2 and T[1] == n-1:
        return [(A1,)]
    assert n == 10 and T == E8 and c in (2, 3)
    return [(U,) for U in am.scope(n, False)[2] if U[1] == 2] if c == 2 else [(A1, A1)]


def length_square(n, T, i, D, j):
    """Lower M on a mixed reversal, using only the two rooted components."""
    a = am.base.inverse(T)[i][i]
    if T == ("D", n) and i == 1:
        if D == A1:
            return Q(13, 5)
        if D == ("B", 2):
            return Q(29, 5)
        if D == am.BIG:
            return Q(15, 8)
        if D == ("A", 2):
            return Q(24, 5)
        if D == ("D", n-1):
            assert j == 0
            return Q(58, 5)
    if D[0] in "ADE":
        return max(Q(1), a*am.base.inverse(D)[j][j]/2)
    return Q(1)


def credits(n, c, T, i, sets, tau=Q(1), height=False):
    """Upper costs charged to opposite directions outside the matched class."""
    cases = {edge for R in sets for edge in reverse(n, R)}
    same = {j for b, D, j, _ in cases if (b, D) == (c, T)}
    assert same == {i}
    groups = defaultdict(list)
    for b, D, j, other in sorted(cases):
        if (b, D) != (c, T):
            groups[b, D, other].append(j)
    out = []
    for (b, D, other), indices in groups.items():
        mass = col("copies", b, D)
        if other:
            U = max(other, key=lambda d: (d[1], d))
            assert am.types_together(n, b, D, U)
            mult = other.count(U)
            pair = col("pair", b, *sorted((D, U)))
            mass = combine((Q(1, mult), pair))
        if height:
            for j in indices:
                M = length_square(n, T, i, D, j)
                out.append((tau/(1+(1-tau)*(M-1)), mass))
        elif other and len(indices) == D[1]:
            out.extend(((tau*D[1], mass), (-tau/mult, col("retained_forward", b, D, U))))
        else:
            for j in indices:
                out.extend(((tau, col("copies", b, D)), (-tau, col("axis", b, D, j))))
    return combine(*out)


def direction(n, c, T, i, tau):
    sets = [tuple(sorted(split(T, i)+U)) for U in options(n, c, T)]
    core = combine((1, col("axis", c, T, i)), (-tau, col("copies", c, T)))
    for mode in ("projection", "height"):
        cost = credits(n, c, T, i, sets, tau, mode == "height")
        yield "ge", join("rev_cost", c, T, i, mode), combine((1, core), (1, cost))


def spectral(c, T, i, j, alpha):
    C = am.base.inverse(T)
    k2 = C[i][j]**2/(C[i][i]*C[j][j])
    beta = (1-alpha)/(1-alpha+alpha*k2)
    return ("ge", join("rev_spectral", c, T, i, j),
            combine((1, col("energy", c, T)), (-alpha, col("axis", c, T, i)),
                    (-beta, col("axis", c, T, j))))


def strip(n, T):
    """Compare the two tip continuations of an exterior edge."""
    assert n == T[1]+1
    if T == E8:
        tip, centre, alpha = 4, 0, Q(8, 25)
        t, lam, r = Q(4), Q(3), Q(5, 6)
    else:
        tip, centre, alpha = 0, T[1]-3, Q(1, 2)
        t, lam, r = Q(2), Q(12, 5), Q(3, 4)
    yield spectral(2, T, tip, centre, alpha)
    B, = split(T, tip)
    assert B == (T[0], T[1]-1)
    bad = credits(n, 2, T, tip, [tuple(sorted((A1, B)))])
    missing = credits(n, 2, A1, 0, [(T,)])
    h = lam*(1-r/2)
    row = combine((t+h, col("retained_forward", 2, A1, T)),
                  (lam/(2*r), col("axis", 2, T, tip)),
                  (1/t-h, col("copies", 2, T)), (h, missing), (2*h, bad))
    yield "ge", join("rev_strip", T), row


def rows(n):
    assert n in (8, 9, 10)
    D = ("D", n)
    assert split(D, 1) == (A1, ("D", n-2))
    yield from direction(n, 1, D, 1, Q(7, 10))
    yield spectral(1, D, 1, n-3, Q(1, 2))
    for c in (1, 2):
        m = n+1-c
        T, r = ("D", m), m-2
        assert split(T, m-3) == (A1, A1, ("A", m-3))
        tau = Q(6*r, 6*r+5) if c == 1 else Q(19*r, 19*r+20)
        yield from direction(n, c, T, m-3, tau)
    yield from strip(n, ("D", n-1))
    assert split(E8, 0) == (A1, ("A", 2), ("A", 4))
    for c, types in am.scope(n, False).items():
        if E8 in types:
            yield from direction(n, c, E8, 0, Q(24, 25))
    if n == 9:
        yield from strip(n, E8)


def control(fixture):
    """Measure both orientations and the shared projections in the exact H8 field."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    f = [-dot(z, w) for w in walls]
    assert all(v.sign() > 0 for v in f)
    n = 8
    schema = am.scope(n, False)
    types = sorted({T for group in schema.values() for T in group})
    point = defaultdict(lambda: F(0))
    directed = defaultdict(list)
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        H = -dot(z, p)
        assert H.sign() > 0
        H2 = H*H/norm
        pieces = am.match_components(I, G, types)
        c = len(pieces)
        check = -dot(z, z)
        for a, (T, L) in enumerate(pieces):
            assert T in schema[c]
            outside = tuple(sorted(U for h, (U, _) in enumerate(pieces) if h != a))
            C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
            v = [sum((x*f[j] for x, j in zip(row, L, strict=True)), F(0)) for row in C]
            energy = sum((x*f[j] for x, j in zip(v, L, strict=True)), F(0))
            check += energy
            point[join("copies", c, T)] += H2
            point[join("energy", c, T)] += energy
            axes = F(0)
            for i, node in enumerate(L):
                x = v[i]*v[i]/C[i][i]
                axes += x
                point[join("axis", c, T, i)] += x
                J = tuple(sorted(set(I)-{node}))
                R = tuple(sorted(split(T, i)+outside))
                assert (c, T, i, outside) in reverse(n, R)
                directed[J].append((R, H2-x))
            for U in outside:
                if T <= U:
                    point[join("pair", c, T, U)] += H2
                point[join("retained_forward", c, T, U)] += axes
        assert check == H2
    for ends in directed.values():
        assert len(ends) == 2 and ends[0] == ends[1] and ends[0][1].sign() > 0
    tests = list(rows(n))
    assert len({tag for _, tag, _ in tests}) == len(tests)
    for kind, tag, row in tests:
        assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(tests), variables=0, vertices=len(vertices), center=center,
                edges=len(directed), common_projection=True)
