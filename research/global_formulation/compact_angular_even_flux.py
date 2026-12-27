"""Joint quadratic flux prices for the even-dimensional exterior identities."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_quadratic_flux as quad
from .compact_angular_signs import combine, join

wf, am, cert, series = quad.wf, quad.am, quad.cert, quad.series
four = wf.four
DESCRIPTION = "research/global_formulation/compact_angular_even_flux.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    quad.DESCRIPTION, *quad.SUPPLEMENTS,
    "research/global_formulation/compact_angular_quadratic_flux.py",
    "research/global_formulation/compact_angular_walks.py")))

# Coordinates are tau_4, tau_6, tau_8. Pure four is in quadratic_flux.
MIXES = ((0, 1, 0), (0, 0, 1), (1, 1, 0), (4, 1, 0),
         (0, 1, 1), (1, 1, 1), (6, 3, 1), (24, 6, 1))
EULER = (1, -1, 5, -61, 1385)
MATRIX, GRID = quad.MATRIX, quad.GRID


@lru_cache(None)
def _types(r):
    return {S: tuple(sorted(wf.retaining(r, S))) for S in series.indices(r)}


def _width(T):
    return 1 if T == am.BIG else T[1]


def _entries(T):
    for i in range(_width(T)):
        for j in range(i, _width(T)):
            yield i, j


@lru_cache(None)
def _total(S, q, high):
    """Sum of all q-sign products, with a common endpoint for pooled bonds."""
    if not q:
        return Q(1)
    if q > series.weight(S):
        return Q()
    T = S[0]
    if len(S) > 1:
        return sum((_total((T,), j, high)*_total(S[1:], q-j, high)
                    for j in range(0, min(q, T[1])+1, 2)), Q())
    if T == am.BIG:
        return Q(1) if high else Q(3, 5)
    r = T[1]
    b = sum(x for (s, _), x in four.contraction.exterior(r, S).items() if r-s == q)
    value = 2**q*b-sum(comb(r-j, q-j)*_total(S, j, high) for j in range(0, q, 2))
    assert 0 <= value <= comb(r, q)
    return value


@lru_cache(None)
def _residual(T, q, high):
    """One component's q-sign matrix on the energy after those releases."""
    if q == T[1]:
        return {}
    if T == am.BIG:
        assert not q
        return {(0, 0): Q(1)}
    if not q:
        C = cert.Cpair(T)[high]
        return {(i, j): C[i][j] for i, j in _entries(T)}
    r = T[1]
    if q in (2, 4) and r <= 8:
        boxes = four.intervals(T)[q//2-1]
    else:
        boxes = dict.fromkeys(combinations(range(r), q), (Q(), Q(1)))
    weights = {I: four.walks.principal(T, tuple(a for a in range(r) if a not in I))[high]
               for I in boxes}
    total = _total((T,), q, high)
    sign = 1 if high else -1
    out = {}
    for i, j in _entries(T):
        prices = {I: sign*C[i][j] for I, C in weights.items()}
        value = sign*four._maximum(total, boxes, prices)
        assert value >= 0
        out[i, j] = value
    return out


@lru_cache(None)
def _signs(S, q, high):
    """Scalar delta coefficient and the matrix for EACH occurrence of T."""
    blocks = {}
    round_out = cert.ceil if high else cert.floor
    for T in dict.fromkeys(S):
        h = S.index(T)
        rest = S[:h]+S[h+1:]
        block = Counter()
        for j in range(0, min(T[1], q)+1, 2):
            a = _total(rest, q-j, high)
            if a:
                for ij, x in _residual(T, j, high).items():
                    block[ij] += x*a
        blocks[T] = {ij: round_out(x, MATRIX) for ij, x in block.items()}
    return _total(S, q, high), blocks


def _joint(S, coefficients):
    scalar, blocks = Q(), defaultdict(Counter)
    for q, a in coefficients:
        if not a:
            continue
        b, matrices = _signs(S, q, a > 0)
        scalar += a*b
        for T, block in matrices.items():
            for ij, x in block.items():
                blocks[T][ij] += a*x
    return scalar, blocks


def _vertex(n, t6, t8):
    """Price t8 K08 - t6 K06 before taking maxima at fixed (c,T)."""
    scalar, matrix = {}, {}
    for S in sorted(set(_types(n).values())):
        c = len(S)
        b, blocks = _joint(S, ((6, -t6), (8, t8)))
        scalar[c] = max(scalar.get(c, b), b)
        for T in dict.fromkeys(S):
            for i, j in _entries(T):
                k, a = (c, T, i, j), blocks[T][i, j]
                matrix[k] = max(matrix.get(k, a), a)
    out = Counter()
    for c, types in am.scope(n, False).items():
        for T in types:
            out[join("copies", c, T)] += scalar[c]/c
            out[join("energy", c, T)] -= scalar[c]
            for i, j in _entries(T):
                key = join("energy", c, T) if T == am.BIG else join("wall", c, T, i, j)
                out[key] += (1+(i != j))*matrix[c, T, i, j]
    return out


@lru_cache(None)
def _axes(T):
    if T == am.BIG:
        return ((Q(1),),)*2
    return cert.data_at(T)[1]


@lru_cache(None)
def _internal(T, i, j):
    if T == am.BIG:
        k = (1+am.root(5))/4
        return {(0, 0): am.root(1-k*k, True)}
    v, V, k, K, _ = cert.data_at(T)
    s, h = am.root(1-K[i][j]**2), am.root(1-k[i][j]**2, True)
    assert 0 < s <= h
    out = {}
    for a, b in _entries(T):
        plus = V[i][a]*V[j][b]+V[j][a]*V[i][b]
        minus = v[i][a]*v[i][b]+v[j][a]*v[j][b]
        out[a, b] = cert.ceil(plus/s-k[i][j]*minus/h, MATRIX)
    return out


@lru_cache(None)
def _geometry(S):
    """Upper triangle of the energy and the flux grouped by target type."""
    nodes, offsets = [], []
    m, lo, hi = 0, {}, {}
    for h, T in enumerate(S):
        offsets.append(m)
        nodes.extend((h, i) for i in range(T[1]))
        L, H = (_residual(T, 0, high) for high in (False, True))
        for (i, j), x in L.items():
            lo[m+i, m+j] = quad._floor(x)
            hi[m+i, m+j] = -quad._floor(-H[i, j])
        m += _width(T)
    energy = []
    for bounds in (lo, hi):
        A = [[0]*m for _ in range(m)]
        for (i, j), x in bounds.items():
            A[i][j] = x
        assert quad._positive([row[:] for row in A])
        energy.append(A)
    flux = defaultdict(Counter)
    for a, b in combinations(nodes, 2):
        h, i = a
        k, j = b
        U = tuple(sorted(series.pool(D) for l, T in enumerate(S)
                         for D in wf.div.deletion(T, tuple(u for p, u in (a, b) if l == p))))
        A = flux[U]
        x, y = offsets[h], offsets[k]
        if h == k:
            for (p, q), z in _internal(S[h], i, j).items():
                A[x+p, x+q] += z
        else:
            for p, v in enumerate(_axes(S[h])[i]):
                for q, w in enumerate(_axes(S[k])[j]):
                    A[x+p, y+q] += v*w
    return offsets, energy, flux


def _price(S, d, tau, incoming):
    """Bound the incoming flux and all remaining sign terms at one face."""
    offsets, (L, H), flux = _geometry(S)
    b, blocks = _joint(S, ((j-d, (-1)**((j-d)//2)*2**d*tau[j])
                           for j in (4, 6, 8) if j > d))
    B = Counter()
    for T, k in zip(S, offsets, strict=True):
        for (i, j), x in blocks[T].items():
            B[k+i, k+j] += x
    for U, values in flux.items():
        a = incoming[U]
        if a:
            for ij, x in values.items():
                B[ij] += a*x
    m = len(L)
    A = [[0]*m for _ in range(m)]
    for (i, j), x in B.items():
        A[i][j] = -quad._floor(-x)

    def valid(t):
        C = L if t >= 0 else H
        return quad._positive([[t*C[i][j]-GRID*A[i][j] for j in range(m)]
                               for i in range(m)])

    lo, hi = -GRID, GRID
    while valid(lo):
        lo *= 2
    while not valid(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if valid(mid):
            hi = mid
        else:
            lo = mid
    assert valid(hi)
    return Q(hi, GRID), b


def _incidence(n, d):
    return combine(*((2**j*EULER[(d-j)//2], wf.near.count(n, d, j))
                     for j in range(0, d+1, 2)))


def rows(n):
    """Use all faces and all vertex components, without introducing columns."""
    assert n in (8, 9, 10)
    costs, beta = wf.heights.cost_table(n), wf.angles(n)
    D = {d: _incidence(n, d) for d in (4, 6, 8)}
    K04 = four.upper(n)
    for index, (t4, t6, t8) in enumerate(MIXES):
        tau = {4: t4, 6: t6, 8: t8}
        base = Counter(combine((-t4, D[4]), (t6, D[6]), (-t8, D[8]),
                               (t4, K04), (1, _vertex(n, t6, t8))))
        radial, incoming = {}, {}
        for d in (8, 6, 4, 2):
            types = _types(n-d)
            price, outgoing, best = {}, {}, {}
            for S in sorted(set(types.values())):
                a, b = price[S] = (Q(), Q()) if d == 8 else _price(S, d, tau, incoming)
                if d == 2:
                    best[len(S)] = max(best.get(len(S), a), a)
                else:
                    h = max(Q(), 2**d*tau[d]+a)
                    outgoing[S] = cert.ceil(h/(2*d*cert.PI0), MATRIX)
            for tag, S in types.items():
                a, b = price[S]
                m = 1+sum(costs[T] for T in S)
                if d == 2:
                    value = b-a-(best[len(S)]-a)*m
                else:
                    h = 2**d*tau[d]+a
                    value = b-a+min(Q(), h)*m
                    if h > 0:
                        radial[d, tag] = h*m*Q(d+1, d)
                wf.put(base, join("div_volume", d, *tag), value)
            incoming = outgoing
        for key, (l, h) in beta.items():
            a = best[key[0]]
            for size in wf.SIZES:
                wf.put(base, join("size_z", size, *key), a*(h if a >= 0 else l))
                wf.put(base, join("size_angle", size, *key), -a)
        for i, t in enumerate(quad.RADII):
            out = base.copy()
            if t is not None:
                for (d, tag), a in radial.items():
                    wf.put(out, join("div_volume", d, *tag), -2*a/t)
                    wf.put(out, join("div_energy", d, *tag), a*(2/t+1/t**2))
                    wf.put(out, join("div_second", d, *tag), -a/t**2)
            yield "ge", join("even_flux", index, i), {k: v for k, v in out.items() if v}
