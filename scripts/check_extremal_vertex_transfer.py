"""Arithmetic for research/global_formulation/extremal_vertex_transfer.md.

The geometric estimates and corner tables are inputs. No external code,
solver, or geometric classification is run.
"""
from collections import Counter
from fractions import Fraction as Q
from math import comb, isqrt, lcm


def corner_obstruction():
    def ordinary(r):
        if r == 17:
            return Q(227, 2)
        assert r >= 18
        return 8*r - 32 - (r >= 20) - sum(max(0, r-j) for j in (20, 21, 22))

    for n in range(22, 58):
        copies = (n-18)//17
        ranks = [17]*copies + [n-17*copies]
        assert sum(ranks) == n
        total = comb(n, 2)
        same = sum(map(ordinary, ranks))
        budget = Q((n-1)*(n-5) if n % 2 else n*(n-6), 8)
        # Independent evaluation on the simplex link h=(1,...,1).
        budget_from_link = Q(5, 2)*sum(min(j, n-1-j) for j in range(n)) - total
        assert budget_from_link == budget
        excess = same - budget
        assert excess > 0
        x = 1 / excess
        y = same*x/2
        z = total*x - 3*y
        assert z >= 0 and 2*y - budget*x == 1
        # Coordinates 2 through 25 vanish on all three columns.
        assert (3*y + z, 2*y) == (total*x, same*x)
        # Alternative balance with shared f-vector through dimension three.
        triangles = (budget+1)/2
        unit = same - 2*triangles
        zero = total - 3*triangles - unit
        assert min(unit, zero) >= 0
        assert (3*triangles + unit + zero, 2*triangles + unit) == (total, same)
        f2 = triangles + (unit+zero)/5
        assert 5*f2 - total - budget == 1
        f13 = Q(n, 2)*comb(n-1, 2)
        f23 = (n-2)*f2
        f3 = (3*f23-f13)/6
        assert f3 > 0 and 2*f13 == 3*comb(n, 3)
        edges, facets = f13/f3, f23/f3
        cap = 6 + Q(12, n-4+n%2)
        coefficient = Q(2, n-2)*(Q(73, 12)-Q(23, 4*(n-1)))
        assert edges == 3*facets-6 and 6 < facets < cap
        assert 7-facets <= 1 <= coefficient*edges
        if n <= 25 or n == 57:
            print(f"n={n} D ranks={ranks} S={same} budget={budget} excess={excess}")
    print("36 formal corner balances and 36 coupled aggregate balances verified")


def root(q, upper=False):
    scale = 10**10
    b = isqrt(int(q * scale**2))
    assert b*b <= q * scale**2 < (b+1)**2
    return Q(b + int(upper), scale)


def half_angle(q):
    """Lower bound for J(sqrt(q))."""
    assert 0 <= q <= 1
    return root(q)/(1+root(1-q, True))


def cosine_squared(n, i, j):
    a, b = sorted((i, j))
    assert 1 <= a <= b < n
    return Q(a*(n-b), b*(n-a))


def pair_lower(n, i):
    """n here denotes chain rank plus one."""
    j = i+1
    d, e, c = Q(2*i*(n-i), n), Q(2*j*(n-j), n), Q(2*i*(n-j), n)
    k2 = cosine_squared(n, i, j)
    k = root(k2)

    def average(a, b):
        return max(a+b, (1+k)*max(a, b))/2

    polygon = (1+k)*(1+k-root(2-2*k, True))/(4*root(k2, True))
    a0 = (d+e+2*c)/4 - 1
    finite = average(half_angle(4*a0*d/(d+c)**2), half_angle(4*a0*e/(e+c)**2))
    left = average(half_angle(k2) if i <= 2 else k, 1-root(1/e, True))
    right = average(half_angle(k2) if n-j <= 2 else k, 1-root(1/d, True))
    return min(polygon, finite, left, right)


def chain_certificate():
    # Each pair and its reflection have the same multiplier.
    for r, last, i in [(4, 4, 1), (5, 6, 1), (7, 11, 3),
                       (12, 17, 3), (18, 21, 3), (22, None, 3)]:
        n = r+1

        def gram(a, b):
            return sum(root(cosine_squared(n, u, v), True)
                       for u in (a, a+1) for v in (b, b+1, n-b, n-b-1))/4

        indices = (i,) if last else (3, 8)
        bounds = {a: pair_lower(n, a) for a in indices}
        assert min(bounds.values()) > 0
        w = {i: bounds[i]/gram(i, i)} if last else {3: Q(42, 100), 8: Q(26, 100)}
        lower = 4*sum(w[a]*bounds[a] for a in indices) - 2*sum(
            w[a]*w[b]*gram(a, b) for a in indices for b in indices)
        floor = int(lower*10**6)
        print(f"chain {r}..{last or 'infinity'}: energy >= {floor}/1000000")
        assert Q(floor, 10**6) > (Q(last, 25) if last else 1)
    for r, q in enumerate((Q(1, 5), Q(1, 4), Q(1, 3)), start=1):
        single = half_angle(q)**2
        assert 2*r*single/(r+1) > Q(r, 25)
        assert single > Q(r-1, 25)


def affine_terms():
    """One term (rank, variance, cover correction) per affine type."""
    for r in range(1, 25):
        yield r, Q(r*(r+2), 6*(r+1)), Q((r+2)//2, r+1)  # A
        if r >= 2:
            yield r, Q(r, 4), Q(int(r == 2), 2)  # C
        if r >= 3:
            p = {3: Q(9, 16), 4: Q(2, 3)}.get(r, Q(r, 4*(r-1)))
            yield r, Q(r*r, 8*(r-1)), p  # B
        if r >= 4:
            yield r, Q(r+2, 8), Q(3, 4) if r == 4 else Q(1, 2)  # D
    yield 2, Q(1, 3), Q(1, 2)  # G
    yield 4, Q(1, 2), Q(1, 2)  # F
    yield 6, Q(8, 9), 0
    yield 7, Q(3, 4), 0
    yield 8, Q(1, 2), Q(1, 2)


def cusp_seeds():
    terms = list(affine_terms())
    unit = lcm(1000, *(q.denominator for _, v, p in terms for q in (v, p)))
    counts = [Counter() for _ in range(25)]
    counts[0][0, 0] = 1
    for r, v, p in terms:
        dv, dp = int(unit*v), int(unit*p)
        for rank in range(r, 25):
            for (old_v, old_p), count in counts[rank-r].items():
                variance = old_v+dv
                cover = min(unit, old_p+dp)
                if 1000*(variance-3*unit) < 657*(unit-cover):
                    counts[rank][variance, cover] += count
    survivors = [sum(c.values()) for c in counts[21:]]
    print("cusp seed counts n=22..25", survivors)
    assert survivors == [1424, 1056, 747, 548]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    corner_obstruction()
    chain_certificate()
    cusp_seeds()
