"""Joint prices on the two ends of a retained edge, without pairing variables."""
from collections import Counter, defaultdict
from fractions import Fraction as Q

from . import compact_angular_contact_balance as parent
from .compact_angular_signs import am, combine, curv, join

DESCRIPTION = "research/global_formulation/compact_angular_paired_balance.md"
SUPPLEMENTS = (*parent.SUPPLEMENTS, parent.DESCRIPTION,
    "research/global_formulation/compact_face_distances.md",
    "research/global_formulation/compact_wall_prices.md",
    "scripts/check_compact_wall_prices.py", "scripts/compact_wall.py",
    "results/compact_wall28_20261223.json", "results/compact_wall30_20261223.json",
    *("research/global_formulation/compact_angular_"+f for f in (
        "diameter_edges.md", "contact_balance.py", "sperner.md", "surplus.md", "corner_lengths.md",
        "signs.py", "links.py", "curvature.py")))
A1 = ("A", 1)
ONE = {parent.UNIT: Q(1)}


def retain(n):
    return (("D", 9),) if n == 10 else tuple((f, n-1) for f in "BDE")


def extensions(n, R):
    """All completions by one wall, together with the unique released node."""
    for T in am.scope(n, False)[1]:
        G = curv.weights(T)
        for i in range(n):
            if curv.split(G, [j for j in G if i != j]) == (R,):
                yield 1, T, i
    yield 2, R, None


def endpoint_counts(n, R):
    return Counter(join("face_single", n, T) for _, T, _ in extensions(n, R))


def shared(n, R, c, T, i):
    """H^2 and W on one endpoint class, and its ordinary count."""
    H = {join("copies", c, T): 1}
    axis = join("axis", c, T, i) if c == 1 else join("charge", 2, A1, R)
    return H, combine((1, H), (-1, {axis: 1})), parent.ordinary(n, c, T)


def terms(n, R, c, T, i):
    H, W, N = shared(n, R, c, T, i)
    rho = Q(1, 70)
    B = (351 if n == 9 else 479)*rho
    F = B-28*rho
    height = combine((1, H), (-B, N))
    common = combine((1, W), (rho-B, N))
    projection = combine((1, H), (-F, N))
    kept = combine((1, W), (rho-F, N))
    if n == 9 and (c == 1 or T[0] == "B"):
        projection = combine((Q(9, 10), H), (-F, N))
    else:
        projection = combine((1, projection), (-1, parent.branch(c, T)))
    if n == 9 and R[0] == "B":
        kept = combine((Q(9, 10), W), (Q(9, 10)*rho-F, N))
    elif n == 9 and R[0] == "D":
        kept = combine((Q(9, 10), W), (-Q(9, 10), parent.branch(c, T)),
                       (-Q(9, 10)*(1+252*rho), N))
    else:
        kept = combine((1, kept), (-1, parent.branch(c, T)))
    return height, common, projection, kept


def rows(n):
    assert n in (8, 9, 10)
    if n == 8:
        for R in retain(8):
            yield "eq", join("control_pair", R), combine(
                (2, {join("face_single", 7, R): 1}), (-1, endpoint_counts(8, R)))
        return
    nine = n == 9
    M = 10 if nine else 20
    d = Q((n+1)*M-1, n)
    B = Q(351 if nine else 479, 70)
    F, b = B-Q(28, 70), (Q(81, 100) if nine else Q(439, 500))
    prices = (548, 505) if nine else (522, 502)
    heights = [(-2*(M-B), ONE)]
    projected = [(-2*(b*M*M/(M-1)-F), ONE)]
    diameter = [(2*B-d-1, ONE)]
    coverage = []
    for R in retain(n):
        for c, T, i in extensions(n, R):
            assert c == 2 or i == 0 and T == (R[0], n)
            coverage.append((c, T))
            H, S, P, Z = terms(n, R, c, T, i)
            change = Q(prices[c-1], 1000)-1
            heights.extend(((1, H), (change, S)))
            projected.extend(((1, P), (change, Z)))
            diameter.extend(((1, H), (-Q(1, 2), S)))
    assert len(coverage) == len(set(coverage)) == (5 if nine else 2)
    if nine:
        T = ("E", 7)
        N, H = parent.ordinary(9, 2, T), {join("copies", 2, T): 1}
        heights.extend(((1, H), (-B, N)))
        projected.extend(((1, H), (-F, N), (-1, parent.branch(2, T))))
    for tag, expressions in (("height", heights), ("projection", projected), ("diameter", diameter)):
        yield "ge", join("paired_balance", tag), combine(*expressions)
    pairs = (("B", 7), ("D", 7)) if nine else (("D", 8),)
    for tag, k, types in (("edges", n-1, retain(n)), ("next", n-1, pairs)):
        yield "ge", join("diameter_count", tag), {
            **{join("face_single", k, T): 1 for T in types}, parent.UNIT: -2}
    for r in (n-2, n-3):
        row = {join("face_single", r, ("D", r)): 1, parent.UNIT: -2}
        if nine:
            row[join("face_single", r, ("B", r))] = 1
            row[join("face_single", r, ("D", r-1))] = Q(1, 2)
        yield "ge", join("diameter_count", "face", r), row


def check_caps():
    """Check both tangent comparisons and the rounded pair prices over Q."""
    for M, a, l, eta, gi, gs in ((10, 5, 550, 318, 548, 505), (20, 6, 577, 161, 522, 502)):
        l, eta, gi, gs = (Q(j, 1000) for j in (l, eta, gi, gs))
        E, target = Q(M-1, M), Q(741 if a == 5 else 753, 1000)
        assert E/a < l < E and 1-l*l > 0 and a*(1-l*l)**2 > 8*l*l
        v, w = l/a, (1-Q(1, a))*(E-l)
        h = 1-(1-eta)*E
        assert target > v+w and (target-v-w)**2 > 4*v*w and target*h < eta*E
        assert Q(l*(a-1), a*a*(E-l)) < (Q(1, 2)+Q(1, a))**2 and eta > 2*h*h
        for t, g in ((eta, gi), (Q(227, 773*(M-1)), gs)):
            assert g >= Q(1, 2) and (1-g)**2 <= (1-t)*g*g


def control(fixture):
    check_caps()
    sample = fixture.example()
    F, _, dot, walls, gram, vertices, rays, norms, _ = sample
    z, _ = parent.contact.rp.rev.compact_incenter_example.center(sample)
    f = [-dot(z, w) for w in walls]
    delta = -dot(z, z)
    point = parent.contact.rp.control_point(fixture, sample)
    allowed = sorted({t for types in am.scope(8, False).values() for t in types})
    edge = defaultdict(list)
    expected = defaultdict(lambda: F(0))
    for I, p, norm in zip(vertices, rays, norms, strict=True):
        for u in I:
            keys = tuple(sorted(set(I)-{u}))
            pieces = am.match_components(keys, gram, allowed)
            if len(pieces) != 1 or pieces[0][0] not in retain(8):
                continue
            R = pieces[0][0]
            edge[R, keys].append(I)
            inv = fixture.inverse([[gram[i][j] for j in keys] for i in keys], F)
            W = delta + sum((f[i]*a*f[j] for i, row in zip(keys, inv, strict=True)
                             for j, a in zip(keys, row, strict=True)), F(0))
            assert (dot(z, p)*dot(z, p)/norm-W).sign() > 0
            expected[R] += W
    assert edge and all(len(v) == 2 for v in edge.values())
    for R, _ in edge:
        point[join("face_single", 7, R)] += delta
    for R in retain(8):
        total = sum((am.element_value(shared(8, R, *entry)[1], point, F)
                     for entry in extensions(8, R)), F(0))
        assert total == expected[R]
    tests = list(rows(8))
    assert all(not am.element_value(row, point, F).sign() for _, _, row in tests)
    return dict(rows=len(tests), edges=len(edge), incidences=2*len(edge),
                families=dict(Counter(join(R) for R, _ in edge)), caps=2)
