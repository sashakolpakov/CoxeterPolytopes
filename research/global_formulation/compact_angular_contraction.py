"""Alternating tails of exterior-angle weighted volumes on each face."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache

from . import compact_angular_divergence as div
from .compact_angular_face_series import am, combine, curv, join
from . import compact_angular_face_series as series

DESCRIPTION = "research/global_formulation/compact_angular_contraction.md"
SUPPLEMENTS = (div.DESCRIPTION, *div.SUPPLEMENTS, *series.SUPPLEMENTS,
               "research/global_formulation/compact_angular_contact_floor.md",
               "research/global_formulation/compact_angular_polar_cost.md",
               "research/global_formulation/compact_angular_divergence.py",
               "research/global_formulation/compact_angular_curvature.py")


def internal(r, S):
    """Rows of the signed restriction matrix, with singleton rank restored."""
    assert series.weight(S) <= r
    types = tuple(sorted(S+(curv.A1,)*(r-series.weight(S))))
    return {(s, U): (-1)**(r-s)*v for (s, U), v in series.direct_angles(types).items() if v}


@lru_cache(None)
def exterior(r, S):
    terms = internal(r, S)
    assert terms.pop((r, S)) == 1
    out = Counter({(r, S): Q(1)})
    for (s, U), v in terms.items():
        assert s < r
        for key, t in exterior(s, U).items():
            out[key] -= v*t
    assert all(t > 0 for t in out.values())
    assert out[0, ()] <= 1
    # Independently check the right inverse, including the limiting tags.
    check = Counter()
    for (s, U), t in out.items():
        for key, v in internal(s, U).items():
            check[key] += t*v
    assert {k: v for k, v in check.items() if v} == {(r, S): Q(1)}
    return dict(out)


def sums(n):
    """S_d on all target types of rank at most n-d simultaneously."""
    table = defaultdict(dict)
    for d in range(2, n+1, 2):
        r = n-d
        for S in series.indices(r):
            key = join("div_volume", d, *S)
            for (s, U), weight in exterior(r, S).items():
                table[s, U, d][key] = weight
    return table


@lru_cache(None)
def flag_counts(types):
    if not types:
        return {(0, ()): 1}
    result = Counter()
    T = types[-1]
    G = curv.weights(T)
    for J in series.subset_counts(range(T[1])):
        U = series.monomial(curv.split(G, J))
        for (s, V), k in flag_counts(types[:-1]).items():
            result[s+len(J), tuple(sorted(U+V))] += k
    return dict(result)


def minimum_tag(U):
    return tuple(sorted(curv.I6 if T == curv.IINF else T for T in U))


@lru_cache(None)
def integrated(n, r, S, s, U):
    """Rational Jensen coefficient, keeping the linear exterior sum separately."""
    d, m, k = n-r, n-s, r-s
    assert 2 <= d <= m-2 and d % 2 == 0
    S, U = minimum_tag(S), minimum_tag(U)
    B = exterior(r, S)[s, U]
    types = tuple(sorted(S+(curv.A1,)*(r-series.weight(S))))
    count = flag_counts(types)[s, U]
    rhs = (2*B/count)**2
    lo, hi = 2500, 10001
    assert Q(lo, 10000)**(k-1) <= rhs < Q(hi, 10000)**(k-1)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if Q(mid, 10000)**(k-1) <= rhs:
            lo = mid
        else:
            hi = mid
    a = Q(lo, 10000)
    value = term = Q(d, m-1)
    for j in range(8):
        term *= a*Q(k-1+2*j, m+1+2*j)
        value += term
    assert Q(d, m-1) < value < 1
    # Keep the final multiplier on a fixed grid for pricing.
    return max(Q(d, m-1), Q((10**8*value)//1, 10**8))


def rows(n):
    assert n in (8, 9, 10)
    table = sums(n)
    for s in range(n-3):
        m = n-s
        for U in series.indices(s):
            for d in range(2, m-1, 2):
                excess = {}
                r = n-d
                for S in series.indices(r):
                    B = exterior(r, S).get((s, U))
                    if B:
                        excess[join("div_volume", d, *S)] = B*(1-integrated(n, r, S, s, U))
                tail = [(1, excess)]
                for j in range(d+2, m+1, 2):
                    tail.append(((-1)**((j-d)//2), table[s, U, j]))
                row = combine(*tail)
                assert row and min(row.values()) < 0 < max(row.values())
                yield "ge", join("contraction", m, d, *U), row


def control(fixture):
    """Compute volumes on the actual chamber from the unshifted angle sums."""
    n = 8
    _, _, _, _, G, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    faces = {J for I in vertices for J in series.subset_counts(tuple(sorted(I)))}
    census, volumes, data = Counter(), Counter(), Counter()
    for I in faces:
        A = tuple(sorted(T for T, _ in am.match_components(I, G, types)))
        r = len(I)
        census[r, series.monomial(A)] += 1
        for (s, U), price in series.direct_angles(A).items():
            if (n-s) % 2 == 0:
                volumes[s, U] += (-1)**(n-r+(n-s)//2)*price
    identity = Counter()
    for r in range(0, n+1, 2):
        d = n-r
        for S in series.indices(r):
            V = volumes[r, S]
            assert V >= 0 and bool(V) == bool(census[r, S])
            if d:
                data[join("div_volume", d, *S)] = V
            for key, weight in exterior(r, S).items():
                identity[key] += (-1)**(d//2)*weight*V
    assert {key: x for key, x in identity.items() if x} == dict(census)
    tests = list(rows(n))
    strict = 0
    for kind, tag, row in tests:
        assert kind == "ge" and set(row) <= data.keys()
        slack = series.value(row, data)
        assert slack >= 0, tag
        strict += int(slack > 0)
    return dict(rows=len(tests), strict=strict, faces=len(faces),
                distinct_types=len(census), exterior_identity=True)
