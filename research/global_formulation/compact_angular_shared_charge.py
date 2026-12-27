"""Charge a common linear form in the retaining duals at both ends of each edge."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

from . import compact_angular_ears as ears
from . import compact_angular_transport_moments as tm
from . import compact_incenter_example
from .compact_all_vertices import bracket
from .compact_angular_links import am, curv, join

DESCRIPTION = "research/global_formulation/compact_angular_shared_charge.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    am.DESCRIPTION, am.cert.DESCRIPTION, tm.DESCRIPTION, ears.DESCRIPTION,
    *ears.SUPPLEMENTS, "research/global_formulation/compact_angular_speed_bins.md",
    "research/global_formulation/compact_all_vertices.py",
    "research/global_formulation/compact_incenter_example.py",
    "research/global_formulation/compact_distances.py",
    "research/global_formulation/data.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "scripts/check_compact_wall_example.py",
    "data/known_examples/bugaenko_compact_h8.json",
    *("research/global_formulation/compact_angular_"+s for s in (
        "model.py", "dual.py", "curvature.py", "links.py", "groups.py",
        "incidence.py", "transport_moments.py", "ears.py", "speed_bins.py")))))
PRICES = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
          (0, 1, 1, 1))


def log_lower(q):
    """Use the odd power series after removing powers of two."""
    assert q >= 1
    def odd(y):
        return 2*sum(y**i/i for i in range(1, 20, 2))
    m = 0
    while q > 2:
        q /= 2
        m += 1
    return odd((q-1)/(q+1))+m*odd(Q(1, 3))


def separable(u):
    """The function of log(u) is concave, including across the join at 2."""
    assert u >= 1
    if u <= 2:
        return am.down(am.root((u-1)/2))
    return am.down((1+log_lower(u/2))*am.root(Q(1, 2)))


@lru_cache(None)
def speed_price(thousandths):
    t = Q(thousandths, 1000)
    return am.down(am.root((1/am.root(1-t*t, True)-1)/2))


@lru_cache(None)
def outside_floor(k):
    """Smallest k prices, clipped at the speed 1/2."""
    assert k >= 1 and ears.order_floor() == (200, 280, 413, 500)
    levels = ears.order_floor()+(500,)*k
    return min((k-1)*speed_price(500), sum(map(speed_price, levels[:k])))


@lru_cache(None)
def endpoint(T, i):
    """Separable log price and independent one-end floor on sinh(L/2)."""
    if T == am.BIG:
        low, high = 1/(1-((1+am.root(5))/4)**2), None
    else:
        L, H = am.cert.Cpair(T)
        low, high = L[i][i], H[i][i]
    allowed = tm.marks.allowed(T, (i,))
    cells = [(ell, max(Q(1), low/a)) for need, a, ell in tm.templates()
             if need <= allowed and (high is None or a <= high)]
    u = min(ell*d for ell, d in cells)
    v = min(ell*ell*d for ell, d in cells)
    assert u >= 1 and v >= 1
    direct = am.down(am.root((am.root(v)-1)/2))
    if T[1] > 1:
        direct = max(direct, speed_price(200))
    return separable(am.down(u)), direct


@lru_cache(None)
def minimum(A, h):
    """Minimum weighted column sum in the normalized inverse Gram."""
    if A == am.BIG:
        return am.down(h[1]*(1+(1+am.root(5))/4))
    K = am.cert.data_at(A)[2]
    return am.down(min(sum(h[a]*K[j][l] for j, a in enumerate(am.degrees(A)))
                       for l in range(A[1])))


@lru_cache(None)
def deletion(T, i):
    """The inverse after deleting i, in the labelling of the original component."""
    G = curv.weights(T)
    left = set(G)-{i}
    pieces = []
    L, H = am.cert.Cpair(T)
    lo, hi = {}, {}
    while left:
        nodes = [min(left)]
        left.remove(nodes[0])
        for j in nodes:
            for k in sorted(G[j]):
                if k in left:
                    left.remove(k)
                    nodes.append(k)
        A, = curv.split(G, nodes)
        pieces.append((A, tuple(sorted(nodes))))
        for j in nodes:
            for k in nodes:
                lo[j, k] = max(Q(j == k), am.cert.floor(L[j][k]-H[j][i]*H[k][i]/L[i][i]))
                hi[j, k] = am.cert.ceil(H[j][k]-L[j][i]*L[k][i]/H[i][i])
                assert lo[j, k] <= hi[j, k]
    assert len(pieces) == am.degrees(T)[i]
    return pieces, lo, hi


@lru_cache(None)
def internal(T, i, h):
    """Upper X_i Phi and lower price times energy on the branches of T-i."""
    if T == am.BIG:
        # Young with t=1/3 on X_i and sqrt(e_T-X_i^2).
        return {("energy",): Q(3, 2)*h[0], ("axis", i): -Q(4, 3)*h[0]}, {
            ("energy",): h[0], ("axis", i): -h[0]}
    pieces, lo, hi = deletion(T, i)
    G = curv.weights(T)
    phi = defaultdict(Q)
    cost = {}
    for A, S in pieces:
        for j in S:
            rate = h[len(G[j])-int(i in G[j])]
            if rate:
                for k in S:
                    phi[k] += rate*am.cert.ceil(hi[j, k]/am.root(lo[j, j]))
        gamma = minimum(A, h)
        for a, b in combinations_with_replacement(S, 2):
            cost["wall", a, b] = (1+(a != b))*gamma*lo[a, b]
    axis = am.cert.data_at(T)[1][i]
    charge = {}
    for a, b in combinations_with_replacement(range(T[1]), 2):
        charge["wall", a, b] = axis[a]*phi[b]+(axis[b]*phi[a] if a != b else 0)
    return charge, cost


def rows(n):
    """Split by the invariant number of retaining components, then use all speeds."""
    assert n in (8, 9, 10)
    for h in PRICES:
        tag = "".join(map(str, h))
        by_r = defaultdict(lambda: defaultdict(Q))
        ordered = defaultdict(Q)
        for c, types in am.scope(n, False).items():
            pairs = set()
            for A in types:
                gamma = minimum(A, h)
                if gamma and c >= 2:
                    ordered[join("energy", c, A)] -= gamma*outside_floor(n-A[1])
                for T in types:
                    if not am.types_together(n, c, A, T):
                        continue
                    pairs.update((a, b) for a in am.freq(T) for b in am.freq(A))
                    if not gamma:
                        continue
                    key = join("charge", c, A, T)
                    for i, a in enumerate(am.degrees(T)):
                        price, floor = endpoint(T, i)
                        by_r[c-1+a][key] -= gamma*price
                        ordered[key] -= gamma*max(Q(0), floor-speed_price(500))
            for a, b in sorted(pairs):
                key = join("dot_out", c, min(a, b), max(a, b))
                by_r[c-1+a][key] += h[b]
                ordered[key] += h[b]
            for T in types:
                for i, a in enumerate(am.degrees(T)):
                    if not a:
                        continue
                    price, floor = endpoint(T, i)
                    upper, lower = internal(T, i, h)
                    for (kind, *args), v in upper.items():
                        key = join(kind, c, T, *args)
                        by_r[c-1+a][key] += v
                        ordered[key] += v
                    for (kind, *args), v in lower.items():
                        key = join(kind, c, T, *args)
                        by_r[c-1+a][key] -= price*v
                        ordered[key] -= floor*v
        assert set(by_r) <= set(range(1, n))
        for r, raw in [*sorted(by_r.items()), ("ordered", ordered)]:
            if h == PRICES[-1] and isinstance(r, int) and n-1-r <= 1:
                continue  # The only possible nonisolated degree is one.
            row = {name: u for name, v in raw.items() if (u := am.up(v))}
            if row:
                yield "ge", join("shared_charge", r, tag), row


def control(fixture):
    """Test all rows and the shared duals at both ends in the original H8 fixture."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    f = [-dot(z, w) for w in walls]
    delta = -dot(z, z)
    assert delta.sign() > 0 and all(t.sign() > 0 for t in f)
    scope = am.scope(8, False)
    types = sorted({T for group in scope.values() for T in group})
    point = defaultdict(lambda: F(0))
    edges = defaultdict(list)
    mixed = 0
    for p, I in enumerate(vertices):
        parts = am.match_components(I, G, types)
        c = len(parts)
        height = -dot(z, rays[p])
        assert height.sign() > 0
        m = height*height/norms[p]
        energies, axes = [], {}
        for t, (T, S) in enumerate(parts):
            assert T in scope[c]
            C = fixture.inverse([[G[j][k]/2 for k in S] for j in S], F)
            u = [sum((v*f[k] for k, v in zip(S, row, strict=True)), F(0)) for row in C]
            e = sum((v*f[k] for k, v in zip(S, u, strict=True)), F(0))/2
            energies.append(e)
            point[join("energy", c, T)] += e
            if T != am.BIG:
                for i, j in combinations_with_replacement(range(len(S)), 2):
                    point[join("wall", c, T, i, j)] += f[S[i]]*f[S[j]]/2
            for i, s in enumerate(S):
                a = am.degrees(T)[i]
                x = u[i]*u[i]/(2*C[i][i])
                assert x.sign() > 0 and (e-x).sign() >= 0
                axes[s] = t, T, i, a, x
                point[join("axis", c, T, i)] += x
        assert m == delta+sum(energies, F(0)) and set(axes) == set(I)
        for t, (T, _) in enumerate(parts):
            for b, (A, _) in enumerate(parts):
                if t != b:
                    point[join("charge", c, A, T)] += energies[b]
        for s, j in combinations(I, 2):
            a, _, _, d, x = axes[s]
            b, _, _, g, y = axes[j]
            if a != b:
                key = join("dot_out", c, min(d, g), max(d, g))
                point[key] += (1+(d == g))*bracket(x*y, True, 1 << 80)[0]
                mixed += 1
        # Recover each retaining unit-dual square by deleting the departing node.
        B = fixture.inverse([[G[j][k]/2 for k in I] for j in I], F)
        v = [sum((w*f[k] for k, w in zip(I, row, strict=True)), F(0)) for row in B]
        for i, s in enumerate(I):
            _, T, a, d, x = axes[s]
            assert 2*x*B[i][i] == v[i]*v[i]
            retained = tuple(sorted(set(I)-{s}))
            duals = {}
            for j, k in enumerate(I):
                if i == j:
                    continue
                t = B[j][i]/B[i][i]
                diag, num = B[j][j]-t*B[i][j], v[j]-t*v[i]
                assert diag.sign() > 0 and num.sign() > 0
                deg = sum(G[k][b].sign() < 0 for b in retained if b != k)
                duals[k] = deg, num*num/(2*diag)
            edges[retained].append((p, c-1+d, m-x, duals, endpoint(T, a)))
    assert mixed and len(edges) == 164
    speeds = defaultdict(list)
    for S, ends in edges.items():
        (p, r, W, D, (b, a)), (q, s, U, E, (d, g)) = ends
        assert W == U and W.sign() > 0 and D == E and r == s == len(am.match_components(S, G, types))
        H = -dot(rays[p], rays[q])
        C2 = H*H/(norms[p]*norms[q])
        for t in (a, g, (b+d)/2):
            assert (C2-(1+2*t*t)**2).sign() >= 0
        for j in (p, q):
            speeds[j].append(1-F(1)/C2)
    for V in speeds.values():
        assert len(V) == 8
        if any((x-Q(1, 25)).sign() < 0 for x in V):
            assert sum((x-Q(81, 100)).sign() <= 0 for x in V) == 1
        else:
            for j, t in enumerate(ears.order_floor()+(500,)*4):
                assert sum((x-Q(t*t, 10**6)).sign() < 0 for x in V) <= j
    tests = list(rows(8))
    assert len(tests) == len({tag for _, tag, _ in tests})
    active = 0
    for kind, tag, row in tests:
        assert kind == "ge" and row
        assert all(v > 0 for name, v in row.items() if name.startswith("dot_out_"))
        value = sum((point[name]*v for name, v in row.items()), F(0))
        active += value.sign() > 0
        assert value.sign() >= 0, (tag, value.encoded())
    assert active
    return dict(rows=len(tests), variables=0, active_rows=active, center=center,
                vertices=len(vertices), edges=len(edges), mixed_products=mixed,
                shared_dual_squares=7*len(edges), checked_both_end_prices=True)
