"""Charge surviving directions and corners separately at each walk size."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from . import compact_angular_flag_groups as fg
from . import compact_angular_walks as walks
from . import compact_incenter_example
from .compact_angular_flag_groups import am, combine, curv, join, links, poly

DESCRIPTION = "research/global_formulation/compact_angular_walk_capacity.md"
SUPPLEMENTS = (fg.DESCRIPTION, *fg.SUPPLEMENTS, walks.DESCRIPTION,
               "research/global_formulation/compact_incenter_example.py",
               "research/global_formulation/compact_angular_flag_groups.py",
               "research/global_formulation/compact_angular_walks.py",
               "research/global_formulation/compact_angular_weighted.py",
               "research/global_formulation/compact_angular_weighted.md",
               "research/global_formulation/compact_angular_retentions.py",
               "research/global_formulation/compact_angular_retentions.md")


@lru_cache(None)
def capacity(n, T, J):
    """Original vertex component T, with the directions in J unavailable."""
    G = curv.weights(T)
    release = sorted(set(G)-set(J))
    heavy = [frozenset((i, j)) for i in G for j, a in G[i].items() if i < j and a >= 4]
    assert len(heavy) == int(fg.heavy(T))
    direct = sum(b <= set(release) for b in heavy)
    cross = sum(len(b.intersection(release)) == 1 for b in heavy)
    # A connected subset of at most four nodes containing a heavy bond.
    # The connecting nodes may be retained by the supporting face.
    subsets = set(heavy)
    for _ in range(2):
        subsets |= {B | {i} for B in subsets for j in B for i in G[j] if i not in B}
    path = price = witness = 0
    for i, j in combinations(release, 2):
        a, b = poly.prices(n, T, i, j)
        path += a
        price += b
        witness += any({i, j} <= B for B in subsets)
    return dict(near=len(fg.near(G).intersection(release)), four=direct,
                heavy=3*direct+2*cross, path=path, price=price, witness=witness)


def demands(m):
    """Multiply each inequality by a positive integer to clear the fractions."""
    assert m >= 2
    tri = join("walks", m, "triangle")
    quad = join("walks", m, "quad")
    group = [{join("walks", m, "group", links.token(A)): A.count(j)
              for A in links.partitions(m) if j in A} for j in (2, 3, 4)]
    two, three, four = group
    yield "near", 60, combine((40, two), (45, three), (72, four))
    if m >= 3:
        yield "heavy", 10, combine((15, three), (18, four))
    if m >= 4:
        yield "four", 5, combine((3, four))
    yield "path", 1, {tri: 2, quad: 1}
    yield "price", 1, {tri: 4, quad: 2}
    yield "witness", 1, {tri: 1}


def cell(c, T, U, k):
    return join("walk_pair_size", c, T, U, k)


def transport(c, T, U):
    """The only free cells are the sizes strictly between 1 and |T|."""
    t = T[1]
    mass = {join("charge", c, T, U): 1}
    first = {join("retained_forward", c, T, U): 1}
    if t == 1:
        return {1: mass}
    middle = {k: {cell(c, T, U, k): 1} for k in range(2, t)}
    a = Q(1, t-1)
    lo = combine((t*a, mass), (-a, first), *((a*(k-t), p) for k, p in middle.items()))
    hi = combine((a, first), (-a, mass), *((a*(1-k), p) for k, p in middle.items()))
    return {1: lo, **middle, t: hi}


def supports(c, T):
    """Lower and upper forms for each walk weight in this component class."""
    if T == am.BIG:
        # The singleton contributions have identical capacities.
        energy = {join("energy", c, T): 1}
        axes = {join("axis", c, T, i): 1 for i in range(2)}
        one = combine((2, energy), (-1, axes))
        both = combine((1, axes), (-1, energy))
        yield (0,), one, one
        yield (0, 1), both, both
        return
    for J, (L, H) in walks.coefficients(T).items():
        def form(M):
            return {join("wall", c, T, i, j): (1+(i != j))*M[i][j]
                    for i in J for j in J if i <= j and M[i][j]}
        yield J, form(L), form(H)


def extension(n):
    assert n in (8, 9, 10)
    columns, rows = [], []
    prices = defaultdict(list)

    def add(kind, label, *terms):
        row = combine(*terms)
        if row:
            rows.append((kind, "walk_cap_"+label, row))

    def credit(m, T, J, form):
        if m >= 2:
            for key, amount in capacity(n, T, J).items():
                if amount:
                    prices[m, key].append((amount, form))

    for c, types in am.scope(n, False).items():
        for T in types:
            t = T[1]
            bounds = defaultdict(list)
            for J, lo, hi in supports(c, T):
                k = len(J)
                bounds[k].append((lo, hi))
                credit(n-k, T, J, hi)
            if c == 1:
                continue
            outside = {}
            for U in types:
                if not am.types_together(n, c, T, U):
                    continue
                q = transport(c, T, U)
                outside[U] = q
                columns.extend(cell(c, T, U, k) for k in range(2, t))
                if t == 1:
                    add("eq", join("single", c, T, U), (1, q[1]),
                        (-1, {join("retained_forward", c, T, U): 1}))
                else:
                    for k in (1, t):
                        add("ge", join("endpoint", c, T, U, k), (1, q[k]))
                for k, form in q.items():
                    credit(n-k, U, (), form)

            assert outside
            for k in range(1, t+1):
                number = combine(*((1, q[k]) for q in outside.values()))
                lower = combine(*((1, L) for L, _ in bounds[k]))
                upper = combine(*((1, H) for _, H in bounds[k]))
                assert upper
                if lower == upper:
                    add("eq", join("count", c, T, k), (1, number), (1-c, upper))
                else:
                    add("ge", join("lower", c, T, k), (1, number), (1-c, lower))
                    add("ge", join("upper", c, T, k), (-1, number), (c-1, upper))
                add("eq", join("rank", c, T, k), (t-n, number),
                    *((U[1]*(c-1), q[k]) for U, q in outside.items()))
                # At most this many distinct occurrences of type U fit outside T.
                extra = n-t-(c-1)
                for U, q in outside.items():
                    cap = c-1-int(extra > 0) if U[1] == 1 else min(c-1, extra//(U[1]-1))
                    assert cap >= 1
                    if cap < c-1:
                        add("ge", join("copies", c, T, U, k),
                            (cap, number), (1-c, q[k]))
    for m in range(2, n):
        for key, factor, demand in demands(m):
            add("ge", join("need", m, key), (-1, demand),
                *((factor*a, row) for a, row in prices[m, key]))
    return columns, rows


def control(fixture):
    """Invert actual H8 face energies before grouping by labelled components."""
    n = 8
    sample = fixture.example()
    F, _, dot, walls, G, V, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    f = [-dot(z, a) for a in walls]
    delta = -dot(z, z)
    assert delta.sign() > 0 and all(y.sign() > 0 for y in f)
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    parts = [am.match_components(I, G, types) for I in V]
    point = defaultdict(lambda: F(0))
    faces = defaultdict(list)
    for v, I in enumerate(V):
        for J in walks.subsets(I):
            faces[frozenset(J)].append(v)
    entering = {}
    for v, I in enumerate(V):
        for i in I:
            w, = set(faces[frozenset(I)-{i}])-{v}
            entering[v, i], = set(V[w])-set(I)
    short = defaultdict(Counter)
    for I, points in faces.items():
        if len(I) == n-2 and len(points) in (3, 4):
            for J in walks.subsets(I):
                short[frozenset(J)][len(points)] += 1

    energy, weight = {}, {}
    for J in sorted(faces, key=len):
        I = sorted(J)
        # The fixture uses normals of squared norm two.
        C = fixture.inverse([[G[i][j] for j in I] for i in I], F) if I else []
        energy[J] = sum((f[i]*a*f[j] for i, row in zip(I, C, strict=True)
                         for j, a in zip(I, row, strict=True)), F(0))
        weight[J] = delta+energy[J]-sum((weight[frozenset(K)] for K in walks.subsets(I)
                                        if len(K) < len(I)), F(0))
        assert weight[J].sign() >= 0

    measured = defaultdict(lambda: F(0))
    for v, I in enumerate(V):
        H = frozenset(I)
        y = dot(z, rays[v])
        assert y*y/norms[v] == delta+energy[H]
        c = len(parts[v])
        for a, (T, L) in enumerate(parts[v]):
            J = frozenset(L)
            point[join("energy", c, T)] += energy[J]
            axis = F(0)
            for i, x in enumerate(L):
                square = energy[H]-energy[H-{x}]
                assert square.sign() >= 0
                axis += square
                point[join("axis", c, T, i)] += square
                if T != am.BIG:
                    for j in range(i, len(L)):
                        point[join("wall", c, T, i, j)] += f[x]*f[L[j]]/2
            for b, (U, _) in enumerate(parts[v]):
                if a == b:
                    continue
                point[join("charge", c, T, U)] += energy[J]
                point[join("retained_forward", c, T, U)] += axis
                for K in walks.subsets(L):
                    if K:
                        w = weight[frozenset(K)]
                        measured[c, T, U, len(K)] += w
                        if 1 < len(K) < len(L):
                            point[cell(c, T, U, len(K))] += w
    for (c, T, U, k), amount in measured.items():
        assert am.element_value(transport(c, T, U)[k], point, F) == amount

    tested = 0
    for J, points in faces.items():
        m = n-len(J)
        if m < 2 or not J:
            continue
        # Test the geometry even on supports whose weight vanishes.
        supply, count = Counter(), Counter()
        count[join("walks", m, "triangle")] = short[J][3]
        count[join("walks", m, "quad")] = short[J][4]
        for v in points:
            pattern = tuple(sorted(Counter(entering[v, i] for i in set(V[v])-J).values(),
                                   reverse=True))
            count[join("walks", m, "group", links.token(pattern))] += 1
            touched = 0
            for T, L in parts[v]:
                K = tuple(i for i, node in enumerate(L) if node in J)
                touched += bool(K)
                supply.update(capacity(n, T, K))
            assert touched == 1 or weight[J] == 0
        for key, factor, demand in demands(m):
            assert factor*supply[key] >= sum(a*count[x] for x, a in demand.items())
        for x, a in count.items():
            point[x] += a*weight[J]
        tested += 1
    columns, rows = extension(n)
    assert len(columns) == len(set(columns)) and all(point[x].sign() >= 0 for x in columns)
    assert {x for x in point if x.startswith("walk_pair_size_")} <= set(columns)
    assert len(rows) == len({label for _, label, _ in rows})
    for kind, label, row in rows:
        value = am.element_value(row, point, F)
        assert value == 0 if kind == "eq" else value.sign() >= 0, label
    return dict(rows=len(rows), variables=len(columns), checked_faces=tested, center=center,
                positive_weights=sum(w.sign() > 0 for w in weight.values()),
                measured_cells=len(measured), vertices=len(V))
