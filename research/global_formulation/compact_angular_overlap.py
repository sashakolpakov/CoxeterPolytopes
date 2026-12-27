"""Count shared isolated retaining walls without guessing the other components."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_extension as ex
from .compact_all_vertices import bracket
from .compact_angular_length import am, gr, join, root, down, up, logs, half_acosh, atanh, correction
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_overlap.md"
SUPPLEMENTS = tuple("research/global_formulation/compact_angular_"+s for s in (
    "model.md", "groups.md", "length.md", "uniform.md", "dual.md", "perspective.md",
    "model.py", "groups.py", "length.py", "extension.py", "signs.py", "dual.py",
    "walks.py")) + ("research/global_formulation/compact_endpoint_reach.py",
                    "research/global_formulation/compact_distances.py")
A1 = ("A", 1)
RATE = Q(93, 500)


@lru_cache(None)
def core_price(A, i, j):
    """Base product, possible shared isolated nodes, and upper log correction."""
    S = [k for k in range(len(A)) if k not in (i, j)]
    count = sum(A[i][k] > 2 and A[j][k] > 2 and
                all(k == l or A[k][l] == 2 for l in S) for k in S)
    s, a = gr.contact(A, i, j)
    _, b = gr.contact(A, j, i)
    q = s-gr.core.weight(A[i][j])
    assert s > 0 and 0 <= q < 1
    gamma = Q(0)
    for m in range(4):
        extra = Q(max(0, m-count), 4)
        if q+extra < 1 and max(a, b)*extra < 1:
            gamma = max(gamma, RATE*m-logs(1+extra/s)[0])
    assert A[i][j] != gr.core.DOT or (not count and not gamma)
    return s, count, up(gamma)


def forms(n):
    """The two base rows, with their finite corrections, and exact signed sums."""
    length, schur = Counter(), Counter()
    signed = defaultdict(Counter)
    for c, types in am.scope(n, False).items():
        for T in types:
            if T == am.BIG:
                diag = [1/(1-down((1+root(5))/4)**2)]*2
            else:
                C = am.cert.Cpair(T)[0]
                diag = [C[i][i] for i in range(T[1])]
            for i, degree in enumerate(am.degrees(T)):
                copies, axis = join("copies", c, T), join("axis", c, T, i)
                price = down(half_acosh(diag[i]))
                length[join("distance", c, T, i)] += 1
                length[copies] -= price
                length[axis] += price
                schur[copies] += up(1/diag[i])
                schur[axis] += up(1/diag[i])
                subtotal = signed[c+degree-1]
                leaves = am.branches(T, i).count(1)
                subtotal[copies] += leaves
                subtotal[axis] -= leaves
        # Degree zero singles out precisely the exterior A1 occurrences.
        for degree in range(4):
            counts = {T: am.freq(T)[degree] for T in types
                      if am.types_together(n, c, T, A1) and am.freq(T)[degree]}
            if counts:
                subtotal = signed[c+degree-1]
                subtotal[join("exposure", c, degree, 0)] += 1
                for T, count in counts.items():
                    subtotal[join("pair", c, A1, T)] -= count
    for g, (a, A) in enumerate(gr.catalog()):
        S = range(a+1)
        for i, j in combinations(S, 2):
            s, count, gamma = core_price(A, i, j)
            kappa = correction(A, i, j)
            for J in gr.walks.subsets(set(S)-{i, j}):
                key = gr.weight_key(g, J)
                length[key] += gamma-kappa
                schur[key] += Q(count, 2)-2*s
    return length, schur, signed


def rows(n):
    assert n in (8, 9, 10)
    length, schur, signed = forms(n)
    for last in range(2, (n+4)//2+1):
        for first in sorted({2, last}):
            price = combine(*((1, signed[t]) for t in range(first, last+1)))
            yield "ge", join("overlap_length", first, last), combine((1, length), (-RATE/2, price))
            yield "ge", join("overlap_schur", first, last), combine((1, schur), (-Q(1, 4), price))


def example_bounds():
    """Verify the two dimension-nine sign examples with outward arithmetic."""
    def angle(constant, terms):
        for upper in (False, True):
            y = constant
            for coeff, num, square in terms:
                high = upper == (coeff > 0)
                y += coeff*am.excess(num/root(square, not high), high)
            ends = (y*am.cert.PI0, y*am.cert.PI1)
            yield max(ends) if upper else min(ends)

    lo, hi = angle(Q(7, 5), [(-14, 1, 64)])
    assert Q(263, 100) < lo <= hi < Q(265, 100)
    lo, hi = angle(Q(9, 40), [(Q(c, 20), k, a) for c, k, a in
                   [(42, 3, 44), (21, 1, 36), (-72, 1, 16), (-64, 1, 11), (-14, 4, 121)]])
    assert -Q(29, 100) < lo <= hi < -Q(27, 100)
    for high in (False, True):
        e = -8*atanh(Q(1, 3), not high)
        assert -Q(278, 100) < e < -Q(277, 100)
        e = Q(11, 5)*(half_acosh(2, high)-atanh(2/root(15, high), not high))
        assert Q(18, 100) < e < Q(20, 100)
        assert hi+Q(7, 5)*e < 0
    assert -Q(29, 100)+(Q(18, 100)+RATE/2*Q(22, 5))/2 > 0


def control(fixture):
    """Test one interior centre and both orientations of every actual H8 edge."""
    example_bounds()
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    z = next(iter(actual.values()))[1]
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    H = [dot(z, p)*dot(z, p)/a for p, a in zip(rays, norms, strict=True)]
    types = sorted({T for group in am.scope(8, False).values() for T in group})
    point = defaultdict(lambda: F(0))
    gr.measured_groups(fixture, F, vertices, G, f, H, delta, point)
    edge = {}
    for p, I in enumerate(vertices):
        parts = am.match_components(I, G, types)
        c = len(parts)
        for a, (T, L) in enumerate(parts):
            point[join("copies", c, T)] += H[p]
            outside = sum(b != a and D == A1 for b, (D, _) in enumerate(parts))
            point[join("pair", c, A1, T)] += outside*H[p]
            C = fixture.inverse([[G[i][j] for j in L] for i in L], F)
            for i, u in enumerate(L):
                v = sum((x*f[j] for x, j in zip(C[i], L, strict=True)), F(0))
                x = v*v/C[i][i]
                edge[p, u] = h = H[p]-x
                assert h.sign() > 0
                point[join("axis", c, T, i)] += x
                point[join("exposure", c, am.degrees(T)[i], 0)] += outside*x
                t = bracket(x/H[p], True)[0]
                if t:
                    point[join("distance", c, T, i)] += h*atanh(t, False)

    direct = defaultdict(lambda: F(0))
    shared = 0
    seen = set()
    for p, i, r, (_, A) in ex.sample_templates(G, vertices):
        assert (p, i) not in seen
        seen.add((p, i))
        R = sorted(set(vertices[p])-{i})
        j, = set(vertices[r])-set(R)
        assert edge[p, i] == edge[r, j]
        isolated = [k for k in R if all(k == l or G[k][l] == 0 for l in R)]
        left = {k for k in isolated if G[i][k].sign() < 0}
        right = {k for k in isolated if G[j][k].sign() < 0}
        m = len(left & right)
        shared += m > 0
        u = 2*len(left)-len(isolated)
        assert u+2*len(right)-len(isolated) <= 2*m <= 6
        t = len(R)-sum(G[k][l].sign() < 0 for k, l in combinations(R, 2))
        direct[t] += edge[p, i]*u
        C = fixture.inverse([[G[k][l] for l in R] for k in R], F)
        # The fixture normals have squared norm two. A[0] enters, A[1] leaves.
        v = [sum((G[i][k]*C[a][b]/2 for a, k in enumerate(R)), F(0))
             for b in range(len(R))]
        q = sum((v[b]*G[l][j] for b, l in enumerate(R)), F(0))
        self_i = sum((v[b]*G[l][i] for b, l in enumerate(R)), F(0))
        s, count, gamma = core_price(A, 0, 1)
        extra = Q(max(0, m-count), 4)
        assert (q-1).sign() < 0 and (q-s+gr.core.weight(A[0][1])-extra).sign() >= 0
        assert (self_i-1).sign() < 0 and (self_i-1+1/gr.contact(A, 0, 1)[1]-extra).sign() >= 0
        assert RATE*m <= gamma+logs(1+extra/s)[0]
    assert seen == set(edge) and len(seen) == 328
    _, _, signed = forms(8)
    for t in range(1, 8):
        assert am.element_value(signed[t], point, F) == direct[t]
    constraints = list(rows(8))
    for kind, tag, row in constraints:
        assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(constraints), centres=1, oriented_edges=len(edge), shared_orientations=shared)
