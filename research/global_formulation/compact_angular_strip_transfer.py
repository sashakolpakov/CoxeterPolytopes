"""Distribute the common projection of an edge once across the two rooted ends."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement

from . import compact_angular_reversal_costs as rev
from .compact_angular_model import join, scope, root, base, types_together
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_strip_transfer.md"
SUPPLEMENTS = (*rev.SUPPLEMENTS, rev.DESCRIPTION,
               "research/global_formulation/compact_angular_reversal_costs.py",
               "research/global_formulation/compact_angular_turn.py")
A1, E8 = rev.A1, rev.E8


def parts(a):
    _, T, _, outside = a
    return (T, *outside)


def covered(n, a):
    return any(T[1] >= n-2 for T in parts(a))


def residues(n):
    """Every release at a vertex having a component of corank at most two."""
    found = set()
    types = scope(n, False)
    for T in sorted({T for group in types.values() for T in group if T[1] >= n-2}):
        r = n-T[1]
        complements = [()] if not r else [(A1,)] if r == 1 else [
            (A1, A1), *((U,) for U in types[2] if U[1] == 2)]
        for other in complements:
            for j in range(T[1]):
                found.add(tuple(sorted(rev.split(T, j)+other)))
        if r:
            # An exterior release leaves just the large component and
            # possibly one singleton, whatever the dihedral label.
            found.add(tuple(sorted((T,)+(A1,)*(r-1))))
    return sorted(found)


def vertex_class(n, a):
    if E8 in parts(a):
        return "E"
    if ("D", n) in parts(a):
        return "D"
    if ("D", n-1) in parts(a):
        return "F"
    return "R"


def role(n, a):
    """Releases with a positive demand in (1)."""
    _, T, i, _ = a
    B = vertex_class(n, a)
    if B == "E" and T == E8:
        return {0: "Ef", 4: "El"}.get(i)
    if B == "D":
        return {n-3: "Df", 2: "D3"}.get(i)
    if B == "F":
        return "Fo" if T == A1 else {n-4: "Ff", 0: "Fl"}.get(i)
    return None


@lru_cache(None)
def diagonal(T, i):
    # The pooled dihedral angle has cosine at least cos(pi/5).
    if T == rev.am.BIG:
        return 1/(1-((1+root(5))/4)**2)
    return base.inverse(T)[i][i]


def length(n, a, b, retained):
    """Rational lower bound for cosh L, dropping unknown positive contacts."""
    _, T, i, _ = a
    _, U, j, _ = b
    joint = Counter(rev.split(T, i)) + Counter(rev.split(U, j)) - Counter(retained)
    overlap = sum((Q(k, 2*(D[1]+1)) for D, k in joint.items()), Q())
    mu = root(Q(1, 2)) if T[0] in "ADE" and U[0] in "ADE" else Q()
    lower = max(Q(1), root(diagonal(T, i)*diagonal(U, j))*(mu+overlap))
    if n >= 9 and role(n, a) == role(n, b):
        u, v = n-2, n-3
        tau = {"Ef": Q(24, 25), "D3": Q(18, 23),
               "Df": Q(6*u, 6*u+5), "Ff": Q(19*v, 19*v+20)}.get(role(n, a), Q())
        lower = max(lower, (1+tau)/(1-tau))
    return lower


def channels(n):
    """Use one shared Z. Equal descriptors sum both orientations."""
    k = 0
    for R in residues(n):
        ends = tuple(sorted(rev.reverse(n, R)))
        assert len(set(ends)) == len(ends) and any(covered(n, a) for a in ends)
        for a, b in combinations_with_replacement(ends, 2):
            if not (covered(n, a) or covered(n, b)):
                continue
            z, x, y = (join("two_end", t, k) for t in "zxy")
            yield k, a, b, z, x, x if a == b else y, length(n, a, b, R)
            k += 1


def comparisons(n, mixed):
    """Insert each actually mixed edge once at the source of a demand."""
    u, v = n-2, n-3
    e = Q(85, 109)*Q(24, 25)
    d = Q(u, u+3)*Q(6*u, 6*u+5)
    g = Q(v, v+1)*Q(19*v, 19*v+20)
    margins = dict(E=Q(6, 23)+e-1, D=Q(9, 23)+d-1, F=Q(2, 7)+g-1)
    prices = dict(Ef=e, El=Q(14, 23), Df=d, D3=Q(9, 23),
                  Ff=g, Fl=Q(6, 7), Fo=Q(3, 7))
    assert min(margins.values()) > 0 and set(mixed) <= set(prices)
    masses = {"D": rev.col("copies", 1, ("D", n)),
              "F": rev.col("copies", 2, ("D", n-1)),
              "E": {join("copies", c, E8): 1 for c, types in scope(n, False).items()
                    if E8 in types}}
    for B, m in masses.items():
        gains = [(p, mixed[t]) for t, p in prices.items() if t.startswith(B)]
        yield "ge", join("two_end_margin", B), combine((-margins[B], m), *gains)


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    slots, pairs, mixed = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)

    def record(a, b, z, x, y):
        c, T, i, other = a
        slots[c, T, i, "z"][z] += 1
        slots[c, T, i, "x"][x] += 1
        slots[c, T, i, "y"][y] += 1
        for U in other:
            assert types_together(n, c, T, U)
            pairs[c, T, U, "z"][z] += 1
            pairs[c, T, U, "x"][x] += 1
            pairs[c, T, U, "y"][y] += 1
        t = role(n, a)
        if t and vertex_class(n, b) != t[0] and n >= 9:
            assert vertex_class(n, b) in {"E": "R", "D": "ER", "F": "EDR"}[t[0]]
            mixed[t][z] += 1

    for k, a, b, z, x, y, L in channels(n):
        columns.extend((z, x))
        record(a, b, z, x, y)
        if a != b:
            columns.append(y)
            record(b, a, z, y, x)
        if L == 1:
            continue
        weights = (Q(1),) if a == b else (Q(1, 4), Q(1), Q(4))
        for j, t in enumerate(weights):
            price = (root((t-1)**2 + 4*t*L**2)-1-t)/2
            assert price >= 0
            if price:
                row = combine((t, {x: 1}), (1, {y: 1}), (-price, {z: 1}))
                rows.append(("ge", join("two_end_length", k, j), row))

    for (c, T, i, key), used in sorted(slots.items()):
        axis = rev.col("axis", c, T, i)
        supply = axis if key == "x" else combine((1, rev.col("copies", c, T)), (-1, axis))
        if key == "y":
            supply = rev.col("reversed", c, T, i)
        kind = "eq" if T[1] >= n-2 else "ge"
        rows.append((kind, join("two_end_slot", c, T, i, key), combine((1, supply), (-1, used))))
    for (c, T, U, key), used in sorted(pairs.items()):
        axis = rev.col("retained_forward", c, T, U)
        mass = rev.col("pair", c, *sorted((T, U)))
        supply = axis if key == "x" else combine((T[1], mass), (-1, axis))
        if key == "y":
            supply = rev.col("retained_reverse", c, T, U)
        kind = "eq" if max(T[1], U[1]) >= n-2 else "ge"
        rows.append((kind, join("two_end_pair", c, T, U, key), combine((1, supply), (-1, used))))
    if n >= 9:
        rows.extend(comparisons(n, mixed))
    return columns, rows


def control(fixture):
    """Measure both orientations and the shared projections in the exact H8 field."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = rev.compact_incenter_example.center(sample)
    f = [-dot(z, w) for w in walls]
    assert all(v.sign() > 0 for v in f)
    n = 8
    schema = scope(n, False)
    types = sorted({T for group in schema.values() for T in group})
    point = defaultdict(lambda: F(0))
    directed = defaultdict(list)
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        H = -dot(z, p)
        assert H.sign() > 0
        H2 = H*H/norm
        pieces = rev.am.match_components(I, G, types)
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
                R = tuple(sorted(rev.split(T, i)+outside))
                assert (c, T, i, outside) in rev.reverse(n, R)
                directed[J].append((R, H2-x, x, (c, T, i, outside), p, norm))
            for U in outside:
                if T <= U:
                    point[join("pair", c, T, U)] += H2
                point[join("retained_forward", c, T, U)] += axes
        assert check == H2
    channels_by_pair = {(a, b): (z, x, y) for _, a, b, z, x, y, _ in channels(n)}
    used = 0
    for ends in directed.values():
        assert len(ends) == 2
        (R, Z, X, a, p, N), (S, W, Y, b, q, M) = sorted(ends, key=lambda entry: entry[3])
        assert R == S and Z == W and Z.sign() > 0
        L = length(n, a, b, R)
        product = dot(p, q)
        assert (product*product - N*M*L**2).sign() >= 0
        for (c, T, i, other), opposite in ((a, Y), (b, X)):
            point[join("reversed", c, T, i)] += opposite
            for U in other:
                point[join("retained_reverse", c, T, U)] += opposite
        if not (covered(n, a) or covered(n, b)):
            assert (a, b) not in channels_by_pair
            continue
        z, x, y = channels_by_pair[a, b]
        point[z] += Z + W if a == b else Z
        point[x] += X
        point[y] += Y
        used += 1
    columns, tests = extension(n)
    assert len(vertices) == 41 and len(directed) == 164
    assert len(columns) == len(set(columns))
    for kind, tag, row in tests:
        sign = rev.am.element_value(row, point, F).sign()
        assert sign == 0 or (kind == "ge" and sign > 0), tag
    return dict(rows=len(tests), variables=len(columns), vertices=len(vertices), center=center,
                lengths_checked=len(directed), edges_in_channels=used,
                nonzero_columns=sum(bool(point[t].sign()) for t in columns))
