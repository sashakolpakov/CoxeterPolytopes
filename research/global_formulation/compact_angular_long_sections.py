"""Long corners in Coxeter sections and across a right-angled facet."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_long_corners as lc
from . import compact_angular_rank_parts as rp
from . import compact_angular_walk_capacity as wc
from . import compact_incenter_example
from .compact_angular_signs import am, combine, curv, join, walks

DESCRIPTION = "research/global_formulation/compact_angular_long_sections.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    lc.DESCRIPTION, *lc.SUPPLEMENTS, wc.DESCRIPTION, *wc.SUPPLEMENTS,
    rp.DESCRIPTION, *rp.SUPPLEMENTS,
    "research/global_formulation/data.py", "research/global_formulation/compact_distances.py",
    *("research/global_formulation/compact_angular_"+s for s in (
       "descent.md", "long_corners.py", "walk_capacity.py", "walks.py", "signs.py",
       "curvature.py", "rank_parts.py", "sizes.py", "census.py", "dual.py")))))

B3, H3, E7 = ("B", 3), ("H", 3), ("E", 7)
F4, H4, E8 = ("F", 4), ("H", 4), ("E", 8)
MARKS = {F4: (B3, (0, 3)), H4: (H3, (3,)), E8: (E7, (4,))}


def section(n, T, J):
    """Whether the proof applies to this incidence of an exact walk support."""
    if n == 8 or len(J) not in (2, 3):
        return False
    D, = curv.split(curv.weights(T), J)
    if len(J) == 2:
        return D in (("B", 2), am.BIG)
    return D in (B3, H3) and (n == 10 or T in (F4, H4))


def section_rows(n):
    terms = defaultdict(list)
    marks, others = [], []
    for c, types in am.scope(n, False).items():
        for T in types:
            for J, low, high in wc.supports(c, T):
                if section(n, T, J):
                    terms[len(J)].append(low)
                if len(J) == 3 and curv.split(curv.weights(T), J)[0] in (H3, B3):
                    if T in (F4, H4):
                        marks.append(low)
                    else:
                        others.append(high)
    if n > 8:
        base = next(lc.rows(n))[2]
        # Recover exactly the ordinary triangle and quadrilateral counts.
        corner = combine((Q(1, 13), base), (Q(10, 13), {join("face_units", n): 1}))
        yield "ge", "long_sections_chamber", combine(
            (13, corner), (-20, {join("face_units", n): 1}))
    for k in ((3,) if n == 8 else (1, 2, 3)):
        m = n-k
        corners = {join("walk_vertex", m): comb(m, 2), join("walks", m, "triangle"): -3,
                   join("walks", m, "quad"): -4}
        if n > 8 and m >= 7:
            supply = [{join("walk_vertex", m): 1}] if k == 1 else terms[k]
            assert supply
            yield "ge", join("long_sections_walk", k), combine(
                (11, corners), *((-10, v) for v in supply))
        if k == 3:
            assert marks and others
            total = combine(*((1, v) for v in marks))
            complement = combine(*((1, v) for v in others))
            yield "ge", "long_sections_cut", combine((1, corners), (-3, total), (3, complement))
            if n > 8:
                yield "ge", "long_sections_marked", combine((43, corners), (-60, total))


def grade(c, U, i, j):
    G = am.data.graph(*U)
    return c-2+len(G[i])+len(G[j])-int(j in G[i])


@lru_cache(None)
def cut(c, U, ranks):
    """A nonright angle can arise along any path, including a direct bond."""
    nodes = range(U[1])
    pairs = [(i, j) for i, j in combinations(nodes, 2) if grade(c, U, i, j) in ranks]
    if not pairs:
        return 0
    return max(sum((i in R) != (j in R) for i, j in pairs) for R in walks.subsets(nodes))


@lru_cache(None)
def internal(U, A):
    """When an arriving wall is attached to A, it is the only neighbor outside A."""
    if U[1] < A[1]+2 or U == am.BIG:
        return ()
    G = curv.weights(U)
    output = []
    for J in combinations(range(U[1]), A[1]):
        if curv.split(G, J) != (A,):
            continue
        boundary = {i for j in J for i in G[j]}-set(J)
        if len(boundary) != 1:
            continue
        h, = boundary
        others = tuple(sorted(set(G)-set(J)-{h}))
        output.append((J, h, others))
    return tuple(output)


def right_cost(n, T, ranks):
    """Upper bound on charges to nonright corners of transverse squares."""
    A, _ = MARKS[T]
    price = Q(1) if T == E8 else Q(1, 2)
    terms = []
    for c, types in am.scope(n, False).items():
        for U in types:
            if am.types_together(n, c, A, U):
                d = cut(c, U, ranks)
                if d:
                    terms.append((2*d, {join("charge", c, A, U): 1,
                                        join("ordinary_pair", c, *sorted((A, U))): price}))
            for J, h, others in internal(U, A):
                d = sum(grade(c, U, h, j) in ranks for j in others)
                if not d:
                    continue
                upper = walks.principal(U, J)[1]
                energy = {join("wall", c, U, i, j): (1+(i != j))*upper[i][j]
                          for i in J for j in J if i <= j}
                terms.append((2*d, energy))
                # Each such occurrence contributes exactly one delta.
                for L in rp.parts(n):
                    if len(L) == c and U[1] in L:
                        terms.append((2*d*price, {rp.name(L, "count", U): 1}))
    return combine(*terms)


def arrivals(n, T, ranks):
    """Use the outside rank partition to lower bound the number of marked corners."""
    A, tips = MARKS[T]
    price = Q(1) if T == E8 else Q(1, 2)
    assert all(curv.split(curv.weights(T), set(range(T[1]))-{i}) == (A,) for i in tips)
    out = Counter()
    for L in rp.parts(n):
        if T[1] not in L:
            continue
        outside = list(L)
        outside.remove(T[1])
        c = len(L)
        m = sum(min(sum(c-1+b in ranks for b in am.degrees(U))
                    for U in rp.types(n, L) if U[1] == u) for u in outside)
        if m:
            out[rp.name(L, "count", T)] += m*len(tips)*price
            out[rp.name(L, "energy", T)] += m*len(tips)
            for i in tips:
                out[rp.name(L, "axis", T, i)] -= m
    return dict(out)


def rows(n):
    assert n in (8, 9, 10)
    yield from section_rows(n)
    selected = [T for T in MARKS if T[1] < n]
    # Use singleton grades and the full attainable range. Also use a joint
    # row since at most two marks fit at one right corner.
    seen = set()
    for k in range(1, len(selected)+1):
        for family in combinations(selected, k):
            label = "_".join(join(T) for T in family)
            top = max(n-T[1] for T in family)
            for ranks in [(r,) for r in range(1, top+1)] + [tuple(range(1, top+1))]:
                cost = {join("size_z", 5, r, 2, 0, 0): 1 for r in ranks}
                supply = []
                for T in family:
                    demand = arrivals(n, T, ranks)
                    if demand:
                        supply.extend(((-1, demand), (1, right_cost(n, T, ranks))))
                if not supply:
                    continue
                row = combine((1, cost), *supply)
                signature = tuple(sorted(row.items()))
                if signature not in seen:
                    seen.add(signature)
                    yield "ge", join("long_sections_across", label, *ranks), row


def control(fixture):
    """Direct H8 measurements and an incidence check of the payment at a square."""
    sample = fixture.example()
    F, _, dot, walls, G, V, rays, norms, _ = sample
    z, stats = compact_incenter_example.center(sample)
    n, delta = 8, -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    vertices = tuple(map(frozenset, V))
    parts = [am.match_components(I, G, types) for I in vertices]
    faces = defaultdict(list)
    for p, I in enumerate(vertices):
        for J in walks.subsets(I):
            faces[frozenset(J)].append(p)
    energy, weight = {}, {}
    for J in sorted(faces, key=len):
        I = sorted(J)
        inv = fixture.inverse([[G[i][j] for j in I] for i in I], F) if I else []
        energy[J] = sum((f[i]*v*f[j] for i, row in zip(I, inv, strict=True)
                         for j, v in zip(I, row, strict=True)), F(0))
        weight[J] = delta+energy[J]-sum((weight[frozenset(K)] for K in walks.subsets(I)
                                        if len(K) < len(I)), F(0))
        assert weight[J].sign() >= 0

    def end(p, i):
        q, = set(faces[vertices[p]-{i}])-{p}
        h, = vertices[q]-vertices[p]
        return q, h

    def part(p, i):
        return next((U, B) for U, B in parts[p] if i in B)

    point = defaultdict(lambda: F(0))
    chamber_long = sum(len(VJ) for J, VJ in faces.items() if len(J) == n-2 and len(VJ) >= 5)
    assert 11*chamber_long >= 10*len(vertices)
    # Verify the two counts for all degrees, including the dimension-ten chamber.
    for d in range(6, 11):
        for c in range(1, comb(d, 2)+1):
            if c <= 4:
                rate = (0, Q(1, 6), Q(5, 12), Q(4, 5))[c-1]
            else:
                x = Q(9, 10) if c <= 6 else (Q(19, 20) if c == 7 or d <= 9 else Q(1))
                r = min(d, c+1)
                rate = max(2*(Q(comb(min(3, k-1), 2), 12)+Q(comb(min(3, k-1), 3), 20))
                           +(1-x)*min(1, Q(k-1, 3))+x*min(1, Q(r-1-k, 3*k))
                           for k in range(1, r))
            if d <= 9:
                assert rate+Q(1, c) <= Q(11, 10)
            if d >= 9:
                assert rate+Q(min(2, c), c) <= Q(13, 10)
    for R, vertices_in_face in faces.items():
        if len(R) != 3:
            continue
        m = n-3
        point[join("walk_vertex", m)] += weight[R]*len(vertices_in_face)
        polygons = Counter(len(ends) for J, ends in faces.items() if len(J) == n-2 and R <= J)
        for k, label in ((3, "triangle"), (4, "quad")):
            point[join("walks", m, label)] += weight[R]*polygons[k]
        count = sum(any(T in (F4, H4) and R == frozenset(B)-{B[i]}
                        for T, B in parts[p] if T in (F4, H4) for i in MARKS[T][1])
                    for p in vertices_in_face)
        long = sum(k*h for k, h in polygons.items() if k >= 5)
        assert long >= 6*count-3*len(vertices_in_face)
    marked = Counter()
    squares = Counter()
    measured = 0
    for p, I in enumerate(vertices):
        c = len(parts[p])
        L = tuple(sorted(len(J) for _, J in parts[p]))
        H = dot(z, rays[p])
        assert delta+energy[I] == H*H/norms[p]
        for a, (T, B) in enumerate(parts[p]):
            J = frozenset(B)
            local = {join("energy", c, T): energy[J]}
            point[rp.name(L, "count", T)] += delta
            point[rp.name(L, "energy", T)] += energy[J]
            for i, x in enumerate(B):
                value = energy[J]-energy[J-{x}]
                point[rp.name(L, "axis", T, i)] += value
                local[join("axis", c, T, i)] = value
                if T != am.BIG:
                    for j in range(i, len(B)):
                        local[join("wall", c, T, i, j)] = f[x]*f[B[j]]/2
            for name, value in local.items():
                point[name] += value
            for b, (U, _) in enumerate(parts[p]):
                if a != b:
                    point[join("charge", c, T, U)] += energy[J]
                    if T <= U:
                        point[join("ordinary_pair", c, T, U)] += delta
            # Check the actual support weights against both rational forms,
            # even though the nonproduct conclusions start above dimension 8.
            for K, low, high in wc.supports(c, T):
                if len(K) not in (2, 3):
                    continue
                W = frozenset(B[i] for i in K)
                assert (weight[W]-am.element_value(low, local, F)).sign() >= 0
                assert (am.element_value(high, local, F)-weight[W]).sign() >= 0
                measured += 1
            if T not in MARKS or len(J) == n:
                continue
            A, tips = MARKS[T]
            for t in tips:
                i, R = B[t], J-{B[t]}
                for j in I-J:
                    P = I-{i, j}
                    q, _ = end(p, j)
                    assert J <= vertices[q] and len(faces[P]) >= 4
                    marked[len(faces[P])] += 1
                    if len(faces[P]) != 4:
                        continue
                    chosen = []
                    for v in (p, q):
                        u, h = end(v, i)
                        other, = vertices[v]-P-{i}
                        U, B1 = part(u, h)
                        if other in B1:
                            reverse, y = end(u, other)
                            assert not any(D in MARKS and frozenset(M) == R | {y}
                                           for D, M in parts[reverse])
                            assert grade(len(parts[u]), U, B1.index(h), B1.index(other)) == len(
                                am.match_components(P, G, types))
                            if R.intersection(B1):
                                entry = tuple(k for k, x in enumerate(B1) if x in R)
                                assert any(K == entry and B1[idx] == h and B1.index(other) in rest
                                           for K, idx, rest in internal(U, A))
                            else:
                                assert any(D == A and frozenset(M) == R for D, M in parts[u])
                            chosen.append((u, h, other))
                    assert chosen
                    key = min(chosen), R
                    squares[key] += 1
                    assert squares[key] <= 2
        for i, j in combinations(I, 2):
            P = I-{i, j}
            if len(faces[P]) >= 5 and j not in part(p, i)[1]:
                r = len(am.match_components(P, G, types))
                point[join("size_z", 5, r, 2, 0, 0)] += delta+energy[P]
    array = list(rows(n))
    assert array and measured and marked
    for kind, label, row in array:
        assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, label
    return dict(rows=len(array), center=stats, support_tests=measured, marked_sizes=dict(marked),
                square_payments=len(squares), vertices=len(V))
