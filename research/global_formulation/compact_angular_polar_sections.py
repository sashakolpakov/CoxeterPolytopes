"""One polar maximum per connected section, split by all vertex rank partitions."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import prod

from . import compact_angular_face_moments as fm
from . import compact_angular_polar_cost as polar
from . import compact_angular_rank_parts as rp
from . import compact_incenter_example
from .compact_angular_links import am, curv, join, pool
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_polar_sections.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    rp.DESCRIPTION, *rp.SUPPLEMENTS, fm.DESCRIPTION, *fm.SUPPLEMENTS, polar.DESCRIPTION,
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/compact_incenter_example.py",
    *("research/global_formulation/compact_angular_"+s for s in (
        "rank_parts.py", "rank_pairs.py", "rank_pairs.md", "face_moments.py",
        "model.py", "model.md", "higher_signs.py", "higher_signs.md",
        "dual.py", "dual.md", "polar_cost.py", "ordinary_caps.md", "signs.py",
        "links.md", "descent.md", "sections8.md", "prism_rigidity.md",
        "product_counts.md", "small_facets.md", "facet_transfer.md", "nine_links.md",
        "disjoint_child.md", "eleven.md", "surplus.md")))))
GRID = tuple(Q(i, 8) for i in range(2, 9))


def minimum(n, T):
    """A minimum number of vertices in a face retained by connected type T."""
    q = n-T[1]
    if q <= 4:
        return q+1
    if q == 5:
        return 10
    coxeter = T in (("B", 2), am.BIG, ("B", 3), ("H", 3), ("F", 4), ("H", 4))
    if q == 6:
        return 20 if coxeter else 15
    if q == 7:
        return 40 if coxeter else (20 if n == 8 else 32)
    return {8: 41, 9: 96}[q]


@lru_cache(None)
def marks(n, D):
    """All nonempty connected retaining sets in one spherical component."""
    G = curv.weights(D)
    out = defaultdict(list)
    for r in range(1, min(n-3, D[1])+1):
        for S in combinations(range(D[1]), r):
            parts = curv.split(G, S)
            if len(parts) == 1:
                out[pool(parts[0])].append(S)
    return {T: tuple(v) for T, v in out.items()}


def face_bounds(T):
    """Ordinary count and lower/upper sums of squared projection heights."""
    r = T[1]
    count = {join("face_single", r, U): 1 for U in curv.schema(r) if pool(U) == T}
    assert count
    if T == am.BIG:
        B = {**count, fm.name(r, (T, 0, 0)): 1, fm.name(r, fm.BOND): 1}
        return count, B, B
    lo, hi = dict(count), dict(count)
    C, R = am.cert.Cpair(T)
    for key, orbit in fm.orbits(T)[0].items():
        x = fm.name(r, key)
        lo[x] = am.cert.floor(min((1+(i != j))*C[i][j] for i, j in orbit))
        hi[x] = am.cert.ceil(max((1+(i != j))*R[i][j] for i, j in orbit))
    return count, lo, hi


@lru_cache(None)
def wall_prices(n, D, T):
    """Projected energy after at least two deletions, in the original labelling."""
    assert D != am.BIG and D[1] >= T[1]+2
    G = curv.weights(D)
    if T == am.BIG:
        # A proper connected subdiagram in the pool is always the five bond.
        k, u = (1+am.root(5))/4, (1+am.root(5, True))/4
    else:
        C, R = am.cert.Cpair(T)
        orbits, tags = fm.orbits(T)
    lo, hi = Counter(), Counter()
    for S in marks(n, D)[T]:
        for i, j in combinations_with_replacement(S, 2):
            if T == am.BIG:
                assert G[S[0]][S[1]] == 5
                a, b = (k if i != j else 1)/(1-k*k), (u if i != j else 1)/(1-u*u)
            else:
                orbit = orbits[tags[fm.signature(G, S, i, j)]]
                a = min(C[x][y] for x, y in orbit)
                b = max(R[x][y] for x, y in orbit)
            lo[i, j] += am.cert.floor((1+(i != j))*a)
            hi[i, j] += am.cert.ceil((1+(i != j))*b)
    return lo, hi


@lru_cache(None)
def extremes(r):
    types = [T for T in curv.schema(r) if T[1] == r and pool(T) == T]
    return min(map(polar.polar, types)), max(map(top, types))


def top(T):
    return Q(1, 2) if T == am.BIG else polar.polar(T)


def prices(n, L, D, T):
    """Upper sum of (tau-1)H², and a chart probability ceiling on this block."""
    q = n-T[1]
    outside = list(L)
    outside.remove(D[1])
    m = sum(r > 1 for r in outside)
    base = prod(2**r*extremes(r)[0] for r in outside)
    eta = [base*polar.factor(D, tuple(i for i in range(D[1]) if i not in S))
           for S in marks(n, D)[T]]
    total = sum(4*polar.rounded(q, a) for a in eta)
    loss = {rp.name(L, "copies", D): total-len(eta)}
    cap = (2 if D == T else 1)*prod(extremes(r)[1] for r in outside)
    correction = Counter()
    for U in rp.types(n, L):
        r = U[1]
        if r == 1 or r not in outside:
            continue
        smallest, largest = extremes(r)
        uplift = (polar.polar(U)/smallest)**m
        reduced = sum(4*polar.rounded(q, a*uplift) for a in eta)
        pair = sorted((D, U))
        if reduced < total:
            loss[rp.name(L, "pair", *pair)] = (reduced-total)/m
        cut = cap*len(eta)*(1-(top(U)/largest)**m)/m
        if cut:
            fraction = 1 if D == T else 1+rp.floor_energy(T)
            correction[rp.name(L, "pair_count", *pair)] += cut*fraction
            if D == T:
                correction[rp.name(L, "charge", D, U)] += cut
    assert 0 < cap <= 1 and total >= len(eta)
    return loss, cap, correction


def variable(kind, L, D, T):
    return join("polar_section", kind, rp.label(L), D, T)


def extension(n):
    assert n in (8, 9, 10)
    variables, rows = [], []
    partial = defaultdict(dict)
    groups = defaultdict(list)

    def put(tag, *terms, kind="ge"):
        row = combine(*terms)
        assert row
        rows.append((kind, "ps_"+tag, row))

    def sandwich(tag, form, lo, hi):
        if lo == hi:
            put(tag, (1, form), (-1, lo), kind="eq")
        else:
            put(tag+"_lo", (1, form), (-1, lo))
            put(tag+"_hi", (1, hi), (-1, form))

    for L in rp.parts(n):
        for D in rp.types(n, L):
            for T, sets in marks(n, D).items():
                k, j, q = len(sets), D[1]-T[1], n-T[1]
                b = Q(q-1, 2)
                tag = join(rp.label(L), D, T)
                count = {rp.name(L, "count", D): k}
                whole = {rp.name(L, "energy", D): k}
                axes = Counter(rp.name(L, "axis", D, i) for S in sets
                               for i in range(D[1]) if i not in S)
                if j <= 1:
                    projected = combine((1, whole), (-1, axes))
                else:
                    x = variable("energy", L, D, T)
                    variables.append(x)
                    partial[len(L), D, T][x] = 1
                    projected = {x: 1}
                    put("floor_"+tag, (1, projected), (-rp.floor_energy(T), count))
                    put("keep_"+tag, (1, projected), (1, axes), (-1, whole))
                    put("drop_"+tag, (1, whole), (Q(-1, j), axes), (-1, projected))
                B = combine((1, projected), (1, count))
                y = variable("maximum", L, D, T)
                variables.append(y)
                cost = {y: 1}
                groups[T].append((cost, B, count))
                loss, cap, correction = prices(n, L, D, T)
                put("ceiling_"+tag, (cap, B), (-1, correction), (-1, cost))
                for h, t in enumerate(GRID):
                    intercept = b*t**(q+1)
                    slope = (b+1)*t**(q-1)-intercept
                    put(join("cap", tag, h), (1, cost), (-slope, B), (intercept, loss))

    for (c, D, T), form in partial.items():
        bounds = [{join("wall", c, D, i, j): a for (i, j), a in side.items()}
                  for side in wall_prices(n, D, T)]
        sandwich(join("wall", c, D, T), form, *bounds)
    for T, blocks in groups.items():
        count, lower, upper = face_bounds(T)
        # Every face contributes its squared height exactly once.
        maxima = combine(*((Q(1, 2), x) for x, _, _ in blocks))
        sandwich(join("sum", T), maxima, lower, upper)
        incidences = combine(*((1, x) for _, x, _ in blocks))
        v = minimum(n, T)
        surplus = combine(*((1, x) for _, _, x in blocks), (-v, count))
        put(join("vertices", T), (1, surplus))
        put(join("excess", T), (1, incidences), (-v, maxima),
            (-1-rp.floor_energy(T), surplus))
    assert len(set(variables)) == len(variables)
    assert len({tag for _, tag, _ in rows}) == len(rows)
    return variables, rows


def control(fixture):
    """Use the true H8 projection heights and an exact feasible split of their totals."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, center = compact_incenter_example.center(sample)
    delta = -dot(z, z)
    f = [-dot(z, w) for w in walls]
    assert delta.sign() > 0 and all(x.sign() > 0 for x in f)
    point = rp.control_point(fixture, sample=sample)
    n = 8
    allowed = fm.types(n)
    faces = {}
    frequency = Counter()
    total = defaultdict(lambda: F(0))
    for I, ray, norm in zip(vertices, rays, norms, strict=True):
        H = -dot(z, ray)
        assert H.sign() > 0
        mass = H*H/norm
        parts = am.match_components(I, G, allowed)
        L = tuple(sorted(T[1] for T, _ in parts))
        for a, (D, nodes) in enumerate(parts):
            def energy(J):
                A = fixture.inverse([[G[i][j] for j in J] for i in J], F)
                return sum((f[i]*A[x][y]*f[j] for x, i in enumerate(J)
                            for y, j in enumerate(J)), F(0))

            e = energy(nodes)
            for b, (U, _) in enumerate(parts):
                if a != b:
                    if D <= U:
                        point[rp.name(L, "pair", D, U)] += mass
                        point[rp.name(L, "pair_count", D, U)] += delta
                    point[rp.name(L, "charge", D, U)] += e
            if D != am.BIG:
                for i, j in combinations_with_replacement(range(D[1]), 2):
                    point[join("wall", len(L), D, i, j)] += f[nodes[i]]*f[nodes[j]]/2
            for T, sets in marks(n, D).items():
                for S in sets:
                    J = tuple(nodes[i] for i in S)
                    R = frozenset(J)
                    value = energy(J)
                    assert (value-rp.floor_energy(T)*delta).sign() >= 0
                    if D[1] >= T[1]+2:
                        point[variable("energy", L, D, T)] += value
                    frequency[R] += 1
                    if R in faces:
                        assert faces[R] == (T, value)
                        continue
                    faces[R] = T, value
                    (B, order), = am.match_components(J, G, allowed)
                    assert B == T
                    r = len(J)
                    point[join("face_single", r, T)] += delta
                    total[T] += 2*(value+delta)
                    for key, orb in fm.orbits(T)[0].items():
                        for i, j in orb:
                            point[fm.name(r, key)] += f[order[i]]*f[order[j]]/2
                    if T == am.BIG:
                        point[fm.name(r, fm.BOND)] += value-sum((f[i]*f[i]/2 for i in J), F(0))
    assert all(frequency[R] >= minimum(n, T) for R, (T, _) in faces.items())
    variables, rows = extension(n)
    cells = defaultdict(list)
    for L in rp.parts(n):
        for D in rp.types(n, L):
            for T in marks(n, D):
                cells[T].append(variable("maximum", L, D, T))
    lo = {x: F(0) for group in cells.values() for x in group}
    hi = {}
    for _, tag, row in rows:
        if tag.startswith(("ps_ceiling_", "ps_cap_")):
            x, = row.keys() & lo.keys()
            assert point[x] == 0
            value = am.element_value(row, point, F)
            if tag.startswith("ps_ceiling_"):
                assert row[x] == -1
                hi[x] = value
            else:
                assert row[x] == 1
                if (value+lo[x]).sign() < 0:
                    lo[x] = -value
    for T, group in cells.items():
        remainder = total[T]-sum((lo[x] for x in group), F(0))
        assert remainder.sign() >= 0, T
        for x in group:
            width = hi[x]-lo[x]
            assert width.sign() >= 0, x
            extra = width if (width-remainder).sign() <= 0 else remainder
            point[x] = lo[x]+extra
            remainder -= extra
        assert remainder == 0, T
    assert all(point[x].sign() >= 0 for x in variables)
    for kind, tag, row in rows:
        value = am.element_value(row, point, F)
        assert value.sign() >= 0 and (kind == "ge" or value == 0), (tag, value.encoded())
    return dict(rows=len(rows), variables=len(variables), center=center,
                vertices=len(vertices), sections=len(faces), incidences=sum(frequency.values()),
                partitions=len(rp.parts(n)), actual_projection_totals=True,
                auxiliary_polar_split=True, angular_quadrature=False)
