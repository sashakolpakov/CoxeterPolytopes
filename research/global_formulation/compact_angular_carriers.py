"""Split the overlap inequalities by the number of retained components."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_matching as mat, compact_angular_overlap as ov
from .compact_angular_length import am, gr, join, down, up, logs, root, half_acosh, atanh, correction
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_carriers.md"
SUPPLEMENTS = ov.SUPPLEMENTS + tuple("research/global_formulation/compact_angular_"+s
    for s in ("overlap.py", "overlap.md", "matching.md", "matching.py", "extension.md",
              "intersection.md", "intersection.py", "incidence.py"))


def eligible(A, h, i):
    """The missing side is h, the starting side is i."""
    return A[h][i] >= 4 or gr.touch(A, h, i)[2]


@lru_cache(None)
def prices(A, leaves, product):
    """Oriented corrections in order length, Schur, signed length, signed Schur."""
    zero = (Q(0),)*4
    if A[0][1] == gr.core.DOT:
        return zero
    left, right = eligible(A, 0, 1), eligible(A, 1, 0)
    assert left or right
    if not left:
        return zero
    share = Q(1, 1+int(right))
    s, count, _ = ov.core_price(A, 0, 1)
    q = s-gr.core.weight(A[0][1])
    a = max(gr.contact(A, 0, 1)[1], gr.contact(A, 1, 0)[1])
    kappa = correction(A, 0, 1)
    bounds = []
    for m in range(leaves+1):
        extra = Q(max(0, m-count), 4)
        if q+extra >= 1 or a*extra >= 1:
            continue
        lower = max(s+extra, product)
        length = kappa+logs(down(lower/s))[0]
        schur = 2*(lower-1)
        bounds.append((length, schur, length-ov.RATE*m, schur-Q(m, 2)))
    return tuple(down(share*min(costs)) for costs in zip(*bounds, strict=True))


@lru_cache(None)
def cells(n):
    """Group matched cells by rooted component and exchange bit."""
    graph = mat.indices(n)
    order = {k: j for j, k in enumerate(mat.ex.template_list())}
    possible = defaultdict(set)
    for c, types in am.scope(n, False).items():
        for T in types:
            for i, degree in enumerate(am.degrees(T)):
                possible[T, i].add(c+degree-1)
    groups = defaultdict(list)
    for k in graph:
        _, A = k
        edges = sum(A[i][j] > 2 for i, j in combinations(range(2, len(A)), 2))
        reverse = set().union(*(possible[d] for d in graph[mat.reverse(k)]))
        for d in graph[k]:
            mask = frozenset(t for t in possible[d] & reverse if t <= n-1-edges)
            tag = "cellz_"+mat.name(order[k], *d)
            cost = prices(A, am.branches(*d).count(1), mat.entry(n, k, d)[4])
            groups[d, A[0][1] >= 4].append((tag, mask, cost))
    return groups


def margins(n):
    """Per-t length and Schur rows before the corrections, and rooted masses."""
    reps = mat.ex.representatives(n)
    base, mass = defaultdict(Counter), defaultdict(Counter)
    for c, types in am.scope(n, False).items():
        for T in types:
            for i, degree in enumerate(am.degrees(T)):
                t = c+degree-1
                d = T, reps[T][i]
                if T == am.BIG:
                    low = 1/(1-down((1+root(5))/4)**2)
                else:
                    low = am.cert.Cpair(T)[0][i][i]
                z, x = join("copies", c, T), join("axis", c, T, i)
                heavy = join("heavy_exchange", c, T, i)
                b = down(half_acosh(low))
                base[t, 0][join("distance", c, T, i)] += 1
                base[t, 0][z] -= b
                base[t, 0][x] += b
                base[t, 1][z] += up(1/low)-1
                base[t, 1][x] += up(1/low)+1
                mass[t, (d, False)][z] += 1
                mass[t, (d, False)][x] -= 1
                mass[t, (d, False)][heavy] -= 1
                mass[t, (d, True)][heavy] += 1
    return base, mass


def transport(groups, mass, selected, j, midpoint):
    """A lower price for the cost paid by the selected ends in each group."""
    terms = Counter()
    for group, entries in groups.items():
        active = [(tag, mask <= selected, p[j]) for tag, mask, p in entries if mask & selected]
        flexible = [v for _, forced, v in active if not forced]
        theta = min(flexible, default=Q(0))
        if midpoint and flexible:
            theta = (theta+max(flexible))/2
        if theta:
            for t in selected:
                for key, val in mass[t, group].items():
                    terms[key] += theta*val
        for tag, forced, v in active:
            if forced or v < theta:
                terms[tag] += v-theta
    return terms


def comparisons(n):
    assert n in (8, 9, 10)
    groups = cells(n)
    base, mass = margins(n)
    signed = ov.forms(n)[2]
    for mark in range(n):
        selected = {mark} if mark else set(range(1, n))
        positive = {t for t in selected if 2 <= t <= (n+4)//2}
        for j in range(4 if positive else 2):
            kind = ("length", "schur")[j % 2]
            rate = (ov.RATE/2 if j == 2 else Q(1, 4)) if j >= 2 else Q(0)
            lhs = combine(*((1, base[t, j % 2]) for t in selected),
                          *((-rate, signed[t]) for t in positive))
            prior = None
            for mid in (False, True):
                payment = transport(groups, mass, selected, j, mid)
                row = combine((1, lhs), (-1, payment))
                if row != prior:
                    tag = join("carrier_split", kind, mark, int(j >= 2), int(mid))
                    yield tag, row, selected, j, payment
                prior = row


def rows(n):
    for tag, row, *_ in comparisons(n):
        yield "ge", tag, row


def local_example():
    """A positive-slack local test of the unsplit flag sums in dimension nine."""
    y = tuple(Q(a, 100)*Q(999, 1000) for a in (24, 32, 15, 10))
    c = (Q(3, 2), Q(2), Q(4, 3), Q(1))
    number = (4, 2, 2, 1)
    # Two A3 paths, an A2 and an A1. The first three pairs lie within components.
    cases = ((0, 1, 4, Q(1, 3), 419), (0, 0, 2, Q(1, 9), 124),
             (2, 2, 1, Q(1, 4), 413), (0, 0, 4, 0, -315), (0, 1, 4, 0, -384),
             (1, 1, 1, 0, -469), (0, 2, 8, 0, -235), (1, 2, 4, 0, -287),
             (0, 3, 4, 0, -186), (1, 3, 2, 0, -227), (2, 3, 2, 0, -139))
    angle = Q(0)
    for i, j, num, k2, cap in cases:
        p = root(k2*y[i]*y[j])
        assert p*p == k2*y[i]*y[j]
        z = 1-(y[i]+y[j]-2*p)/(1-k2)
        assert z > 0
        b = Q(cap, 1000)
        square = (k2+y[i]*y[j]-2*p)/((1-y[i])*(1-y[j]))
        assert (k2 > y[i]*y[j] and b > 0 and square <= b*b or
                k2 < y[i]*y[j] and b < 0 and square >= b*b)
        asin = b+b**3/6+3*b**5/40
        if b > 0:
            asin += 5*b**7/(112*(1-b*b))
        cost = -3*am.cert.PI0/20 if k2 in (Q(1, 3), Q(1, 4)) else am.cert.PI1/20
        angle += num*z*(cost+asin/2)
    length = schur = Q(0)
    for k, x in enumerate(y):
        length += number[k]*(1-x)*(half_acosh(c[k], True)-atanh(root(x), False))
        schur += number[k]*(1-x-(1+x)/c[k])
    u5 = 2*(1-y[1])
    assert angle < -Q(1, 10)
    assert length+ov.RATE*u5/2 < -Q(12, 100)
    assert schur+u5/4 < -Q(1, 10)
    assert 2*(1-y[1]-(1+y[1])/c[1]) > 0


def control(fixture):
    """Verify carrier marginals and both thresholds in the measured chamber."""
    local_example()
    sample = fixture.example()
    F, _, dot, _, gram, vertices, rays, norms, actual = sample
    centre = next(iter(actual.values()))[1]
    types = mat.ex.components(8)
    reps = mat.ex.representatives(8)
    order = {k: j for j, k in enumerate(mat.ex.template_list())}
    point = defaultdict(lambda: F(0))
    starts = {}
    for p, I in enumerate(vertices):
        parts = am.match_components(I, gram, types)
        c = len(parts)
        H = dot(centre, rays[p])
        H2 = H*H/norms[p]
        for a, (T, L) in enumerate(parts):
            outside = sum(b != a and D == ov.A1 for b, (D, _) in enumerate(parts))
            point[join("copies", c, T)] += H2
            point[join("pair", c, ov.A1, T)] += outside*H2
            for i, u in enumerate(L):
                starts[p, u] = c, T, i, H2, outside
    groups = cells(8)
    lookup = {tag: (group, mask, price) for group, entries in groups.items()
              for tag, mask, price in entries}
    ends = {}
    observed = defaultdict(lambda: F(0))
    data = mat.ex.measurement(sample, fixture)
    for (p, u, v, mark), (k, d, h, x, _) in zip(mat.ex.sample_templates(gram, vertices), data, strict=True):
        c, T, i, H2, outside = starts[p, u]
        assert k == mark and d == (T, reps[T][i]) and h+x == H2
        tag = "cellz_"+mat.name(order[k], *d)
        group, mask, price = lookup[tag]
        a = am.degrees(T)[i]
        t = c+a-1
        heavy = k[1][0][1] >= 4
        assert group == (d, heavy) and t in mask
        point[tag] += h
        observed[t, group] += h
        point[join("axis", c, T, i)] += x
        point[join("exposure", c, a, 0)] += outside*x
        if heavy:
            point[join("heavy_exchange", c, T, i)] += h
        lower = ov.bracket(x/H2, True)[0]
        if lower:
            point[join("distance", c, T, i)] += h*atanh(lower, False)
        assert (p, v) not in ends
        ends[p, v] = t, h, price
    assert len(ends) == len(starts) == 328
    for (p, v), (t, h, _) in ends.items():
        assert ends[v, p][:2] == (t, h)
    for key, form in margins(8)[1].items():
        assert am.element_value(form, point, F) == observed[key]
    labels = set()
    for tag, row, selected, j, pay in comparisons(8):
        assert tag not in labels and row
        labels.add(tag)
        direct = sum((h*price[j] for t, h, price in ends.values() if t in selected), F(0))
        assert (direct-am.element_value(pay, point, F)).sign() >= 0, tag
        assert am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(labels), centres=1, oriented_edges=len(ends), local_flag_obstructions=1)
