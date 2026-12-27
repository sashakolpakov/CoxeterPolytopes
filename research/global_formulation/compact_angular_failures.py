"""Failed exchanges grouped by the sizes of the incident simplices."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod

from .compact_angular_links import partitions, token
from . import compact_angular_long_corners as lc

DESCRIPTION = "research/global_formulation/compact_angular_failures.md"
SUPPLEMENTS = tuple(dict.fromkeys((lc.DESCRIPTION, *lc.SUPPLEMENTS, *(
    "research/global_formulation/compact_angular_"+suffix for suffix in (
        "long_corners.py", "long_sections.md", "weighted.py", "curvature.py")))))


def pattern(sizes):
    return tuple(sorted((a for a in sizes if a), reverse=True))


@lru_cache(None)
def box(B, cap):
    """Guaranteed replacements of a minimum failure on these groups."""
    cost = prod(B)
    for deleted in product(*(range(min(a, 6-len(B))) for a in B)):
        if sum(deleted) > 5-len(B):
            continue
        sizes = sorted(a-k for a, k in zip(B, deleted, strict=True))
        if len(B) == 3:
            sizes[-1] = min(cap, sizes[-1])
        cost = min(cost, prod(sizes))
    return cost


@lru_cache(None)
def no_pairs(A, top, required, cap):
    """Payment at a vertex without a long pair. None means impossible."""
    if A.count(4) >= 2:
        return None
    # Restrict to three whole groups containing a forbidden 4,2,1 subface.
    mandatory = max((box(B, cap) for B in combinations(A, 3)
                     if B[0] == 4 and B[1] >= 2), default=0)
    if not (mandatory or required):
        return 0
    if top < 3 or len(A) < 3:
        return None
    cheap = min(box(B, cap) for t in range(3, min(top, len(A))+1)
                for B in combinations(A, t))
    return max(cheap, mandatory)


@lru_cache(None)
def pairs(A):
    return tuple((i, j, box((a, A[j]), 1)) for i, a in enumerate(A)
                 for j in range(i+1, len(A)))


def send(A, top, whole, required, cap, c):
    """The extra load sent by selected failures of size at least three."""
    if not c:
        z = no_pairs(A, top, required, cap)
        return None if z is None else max(z, 2 if whole else 0)
    edges = [(i, j) for i, j, m in pairs(A) if m <= c]
    if sum(A[i]*A[j] for i, j in edges) < c:
        return None
    if c >= 3:
        return 0
    if c == 2:
        # Two disjoint long pairs have no nontrivial replacement rectangle.
        cheap = [(i, j) for i, j, m in pairs(A) if m == 1]
        if any(all(v <= A[i] for i, v in Counter(e+f).items())
               for e in cheap for f in cheap):
            return 0
    # All c long pairs have a common direction. Retain it.
    def remove(i):
        B = pattern(a-(i == j) for j, a in enumerate(A))
        return no_pairs(B, top, whole, cap)

    costs = []
    if c == 1:
        for i, j in edges:
            x, y = remove(i), remove(j)
            if x is not None and y is not None:
                costs.append(max(x, y))
    else:
        for i in range(len(A)):
            if sum(A[j+k-i] for j, k in edges if i in (j, k)) >= 2:
                x = remove(i)
                if x is not None:
                    costs.append(x)
    return min(costs, default=None)


def side(s, groups, top):
    """One side of a long corner. A contributing subset uses distinct groups."""
    triples = s if top >= 3 and groups >= 1 else 0
    fours = (comb(s, 2) if groups >= 3 else s*s//4 if groups == 2
             else 0) if top >= 4 else 0
    fives = int(s == 3 and groups >= 3 and top >= 5)
    return Q(triples, 6) + Q(fours, 12) + Q(fives, 20)


@lru_cache(None)
def side_max(slots, groups, top):
    return max(side(s, groups, top)+side(t, groups, top)
               for s in range(4) for t in range(4) if s+t <= slots)


@lru_cache(None)
def degree_bound(r, top, cap):
    """Upper load per graph edge, by splitting the triple price between its ends."""
    costs = []
    for k in range(1, r+1):
        # Group the k neighbors by the last missing arrival, at most four per group.
        a, b = divmod(k, 4)
        first = Q(6*a+comb(b, 2), 3)
        other = Q(min(3*k, cap*(r-k)), 6)
        high = Q(4*a+comb(b, 3), 4) if top >= 4 else Q(0)
        if top >= 5:
            high += Q(a, 5)
        costs.append((first, other, high, k))
    return min(max(2*((20-x)*first+x*other+20*high)/(20*k)
                   for first, other, high, k in costs) for x in (0, 5, 10, 15, 18, 19, 20))


@lru_cache(None)
def receive(A, top, cap, c):
    top = min(top, len(A))
    if c <= 1 or top < 3:
        return Q(0)
    d = sum(A)
    # Use at most a_i a_j corners between two groups, even for equal sizes.
    offers = []
    for i, j, minimum in pairs(A):
        if minimum <= c:
            slots = min(6, c-1, d-A[i]-A[j])
            offers.append((side_max(slots, len(A)-2, top), A[i]*A[j]))
    left, bound = c, Q(0)
    for price, count in sorted(offers, reverse=True):
        taken = min(count, left)
        bound += taken*price
        left -= taken
    assert left == 0
    return min(bound, c*degree_bound(min(d-min(A), c), top, cap))


@lru_cache(None)
def balance(A, top, whole, required, cap):
    upper = sum(A[i]*A[j] for i, j, _ in pairs(A))
    out = []
    for c in range(upper+1):
        z = send(A, top, whole, required, cap, c)
        if z is not None:
            out.append((c, z-receive(A, top, cap, c)))
    return tuple(out)


def support(d, b, n):
    """b=d is pooled. Larger b are never truncated in a geometric bound."""
    top = 5 if b == d else min(5, b-1)
    whole = n >= 9 and d == n
    mandatory = d == n or (n >= 9 and d == n-1)
    patterns = [A for A in partitions(d) if 2 <= len(A) <= b]
    choices = []
    for cap in (1, 2, 4):
        bounds = [balance(A, top, whole, mandatory or len(A) < b, cap) for A in patterns]
        for slope in (Q(1), Q(11, 10), Q(13, 10), Q(3, 2), Q(2)):
            # A vacant pattern can receive any price. Use zero in that case.
            prices = tuple(min((c+loss/slope for c, loss in point), default=Q(0))
                           for point in bounds)
            if max(prices) <= 0 or prices in choices:
                continue
            choices.append(prices)
    result = []
    for prices in choices:
        if any(other != prices and all(x <= y for x, y in zip(prices, other, strict=True))
               for other in choices):
            continue
        result.append(tuple(zip(patterns, prices, strict=True)))
    return tuple(result)


def rows(n):
    assert n in (8, 9, 10)
    for d in range(3, n+1):
        for b in range(max(3, (d+3)//4), d+1):
            for serial, prices in enumerate(support(d, b, n)):
                for m in range(d, n+1):
                    prefix = "" if m == n else f"walks_{m}_"
                    tag = f"{d}_{b}"
                    row = {prefix+"link_quads_"+tag: -4}
                    for A, price in prices:
                        z = comb(d, 2)-sum(comb(a, 2) for a in A)-price
                        if z:
                            row[prefix+"face_groups_"+tag+"_"+token(A)] = z
                    yield "ge", f"failures_{m}_{tag}_{serial}", row


def control(fixture):
    """Measure every supporting face before multiplying by its common walk weight."""
    assert [box((3, 3, 3), cap) for cap in (1, 2, 4)] == [3, 6, 9]
    assert box((3, 3), 1) == 2
    # The H8 chamber has only three extra facets. Check the independent
    # upper formula on group sizes and degrees outside that measurement.
    for k in range(1, 10):
        a, b = divmod(k, 4)
        for parts in partitions(k):
            for j in (2, 3, 4):
                assert sum(comb(s, j) for s in parts) <= a*comb(4, j)+comb(b, j)
    for d in (9, 10):
        for c in range(1, comb(d, 2)+1):
            cost = degree_bound(min(d-1, c), 5, 1)
            if c <= 4:
                cost = min(cost, side_max(c-1, 3, 5))
            assert cost*c+min(2, c) <= Q(13*c, 10)
    n = 8
    vertices = tuple(map(frozenset, fixture.example()[5]))
    faces = defaultdict(list)
    for I in vertices:
        for k in range(n+1):
            for J in combinations(I, k):
                faces[frozenset(J)].append(I)
    arrivals = {}
    for I in vertices:
        for i in I:
            K, = (L for L in faces[I-{i}] if L != I)
            arrivals[I, i], = K-I

    def exchange(I, S):
        return (I-S).union(arrivals[I, i] for i in S)

    minimal = defaultdict(list)
    for I in vertices:
        for k in range(2, n+1):
            for B in combinations(I, k):
                S = frozenset(B)
                K = exchange(I, S)
                if len(K) == n and K not in faces and not any(T <= S for T in minimal[I]):
                    assert k <= 5
                    minimal[I].append(S)
    cells, stats = {}, Counter()
    for J, points in faces.items():
        d = n-len(J)
        if d < 3:
            continue
        surplus = len(set().union(*points)-J)-d
        b = min(d, surplus)
        if b < 3:
            continue
        top = 5 if b == d else min(5, b-1)
        tag = f"{d}_{b}"
        data = Counter()
        long = 0
        for I in points:
            groups = defaultdict(set)
            for i in I-J:
                groups[arrivals[I, i]].add(i)
            A = pattern(map(len, groups.values()))
            assert 2 <= len(A) <= b
            data["face_groups_"+tag+"_"+token(A)] += 1
            failures = [S for S in minimal[I] if S.isdisjoint(J)]
            c = sum(len(S) == 2 for S in failures)
            assert c == sum(len(faces[I-{i, j}]) >= 5 for i, j in combinations(I-J, 2))
            long += c
            assert all(len(S) <= surplus-1 for S in failures)
            for S in failures:
                if len(S) != min(map(len, failures)):
                    continue
                K = exchange(I, S)
                F = K
                for x in sorted(K):
                    if F-{x} not in faces:
                        F = F-{x}
                assert K-I <= F and len(F) <= 5
                options = [groups[arrivals[I, i]]-F for i in S]
                assert all(frozenset(B) in failures for B in product(*options))
                stats["boxes"] += 1
            for cap in (1, 2, 4):
                req = d == n or len(A) < b
                price = send(A, top, False, req, cap, c)
                assert price is not None and price <= len(failures)-c
                stats["local_prices"] += 1
        data["link_quads_"+tag] = sum(len(P) == n-2 and J <= P and len(L) == 4
                                      for P, L in faces.items())
        cells[J] = data
        stats["faces"] += 1
        stats["long_corners"] += long
    array = list(rows(n))
    for R in faces:
        m = n-len(R)
        if m < 3:
            continue
        prefix = "" if m == n else f"walks_{m}_"
        point = Counter()
        for J, data in cells.items():
            if R <= J:
                point.update({prefix+key: value for key, value in data.items()})
        for kind, label, row in array:
            if label.startswith(f"failures_{m}_"):
                assert kind == "ge" and sum(k*point[name] for name, k in row.items()) >= 0, (R, label)
                stats["row_checks"] += 1
    assert stats["boxes"] and stats["row_checks"]
    return dict(rows=len(array), **stats)
