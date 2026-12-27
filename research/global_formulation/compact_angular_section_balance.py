"""Transfer the radius estimates simultaneously to all indicated Coxeter faces."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from . import compact_angular_contact_balance as balance
from .compact_angular_signs import am, walks, curv, join, pool

DESCRIPTION = "research/global_formulation/compact_angular_section_balance.md"
SUPPLEMENTS = (*balance.SUPPLEMENTS, balance.DESCRIPTION, walks.DESCRIPTION,
    *("research/global_formulation/compact_angular_"+f for f in (
        "contact_balance.py", "walks.py", "signs.py", "links.py", "curvature.py",
        "dual.py", "face_series.md", "descent.md")),
    *("results/compact_rad"+str(k)+"scope1_20261223.json" for k in (6, 7, 8)))
M = {6: Q(200, 57), 7: Q(5), 8: Q(20, 3)}
TYPES = (("B", 2), am.BIG, ("B", 3), ("H", 3), ("B", 4), ("D", 4), ("F", 4), ("H", 4))


def rows(n):
    assert n in (8, 9, 10)
    rho = balance.contact.floor(n)
    sums = {T: Counter() for T in TYPES if n-T[1] in M}
    for c, types in am.scope(n, False).items():
        for T in types:
            graph = curv.weights(T)
            for J in walks.connected(am.data.graph(*T)):
                if n-len(J) not in M:
                    continue
                A, = curv.split(graph, J)
                if A not in sums:
                    continue
                row = sums[A]
                row[join("copies", c, T)] += 1
                balance.add(row, balance.ordinary(n, c, T), -1-(n-len(J))*rho)
                if len(J) == T[1]:
                    row[join("energy", c, T)] -= 1
                else:
                    L, _ = walks.principal(T, J)
                    for i, j in combinations_with_replacement(J, 2):
                        row[join("wall", c, T, i, j)] -= (1+(i != j))*L[i][j]
    for A, row in sums.items():
        k = A[1]
        d = n-k
        coefficient = 10 if A == am.BIG else sum(map(sum, am.cert.Cpair(A)[0]))
        rhs = 2*((M[d]-1)*(1+rho*coefficient)-d*rho)
        assert rhs > 0
        for U in curv.schema(k):
            if pool(U) == A:
                row[join("face_single", k, U)] -= rhs
        yield "ge", join("section_balance", A), {v: x for v, x in row.items() if x}


def control(fixture):
    """Compare directly measured six-face radii contributions and summed rows."""
    sample = fixture.example()
    F, _, dot, walls, gram, vertices, rays, norms, _ = sample
    rp = balance.contact.rp
    point = rp.control_point(fixture, sample)
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    allowed = sorted({T for group in am.scope(8, False).values() for T in group})
    heights = []
    for I, p, r in zip(vertices, rays, norms, strict=True):
        parts = am.match_components(I, gram, allowed)
        h = -dot(z, p)
        heights.append(h*h/r)
        for T, nodes in parts:
            if T != am.BIG:
                for i, j in combinations_with_replacement(range(T[1]), 2):
                    point[join("wall", len(parts), T, i, j)] += f[nodes[i]]*f[nodes[j]]/2
    rho = balance.contact.floor(8)
    exact = defaultdict(lambda: F(0))
    counts = Counter()
    incidences = 0
    for i, j in combinations(range(len(walls)), 2):
        face = [p for p, I in enumerate(vertices) if i in I and j in I]
        if not face or (gram[i][j]+1).sign() >= 0:
            continue
        ((T, _),) = am.match_components((i, j), gram, allowed)
        assert T in TYPES and T[1] == 2
        point[join("face_single", 2, T)] += delta
        counts[join(T)] += 1
        incidences += len(face)
        W = delta + (2*f[i]*f[i]+2*f[j]*f[j]-2*gram[i][j]*f[i]*f[j])/(4-gram[i][j]*gram[i][j])
        charges = [heights[p]-W-6*rho*delta for p in face]
        assert all(x.sign() >= 0 for x in charges)
        excess = sum(charges, F(0))-2*((M[6]-1)*W-6*rho*delta)
        assert excess.sign() >= 0
        exact[join("section_balance", T)] += excess
    checks = list(rows(8))
    for _, name, row in checks:
        assert (am.element_value(row, point, F)-exact[name]).sign() >= 0, name
    assert incidences > 0
    return dict(rows=len(checks), faces=dict(counts), incidences=incidences, vertices=len(vertices))
