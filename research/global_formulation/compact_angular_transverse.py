"""Long right corners forced by the transverse edges of a group simplex."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

from . import compact_angular_census as census, compact_angular_completion as comp
from . import compact_angular_covariance as cov, compact_angular_extension as ex
from . import compact_angular_groups as gr, compact_angular_images as im
from . import compact_angular_model as am, compact_angular_sizes as sizes
from .compact_angular_model import down, join

DESCRIPTION = "research/global_formulation/compact_angular_transverse.md"


def untouched(n, U):
    """Lower bound on the number of retaining walls orthogonal to the active part."""
    m = len(U)
    counts = [comp.order_of(U[i][i][1])-1 for i in range(m)]

    def overlap(i, j):
        if not U[i][j]:
            return 0
        return counts[i]+counts[j]+2-comp.order_of(U[i][j][1])

    # A maximum-weight spanning tree gives a union upper bound.
    used = {0}
    upper = sum(counts)
    while len(used) < m:
        w, j = max((overlap(i, j), j) for i in used for j in range(m) if j not in used)
        used.add(j)
        upper -= w
    return max(0, n+1-m-upper)


@lru_cache(None)
def accepts_leaf(T, x):
    """The most favorable extension is a single simple bond, with I_2 pooled at 5."""
    A = comp.mark.labels(T)
    arm = tuple(3 if j == x else 2 for j in range(len(A)))
    B = tuple(row+(w,) for row, w in zip(A, arm, strict=True)) + (arm+(1,),)
    return ex.tree(B) in ex.finite_keys(len(B))


def addresses(U, P):
    """An address is a side and a path from it using only retaining nodes."""
    def diagonal(tree, path):
        yield path
        for label, child in tree[1]:
            yield from diagonal(child, path+(min(5, label),))

    def allowed(T, marks, x, parent, path):
        if accepts_leaf(T, x):
            yield path
        for y, label in enumerate(comp.mark.labels(T)[x]):
            if y != parent and y not in marks and label > 2:
                yield from allowed(T, marks, y, x, path+(min(5, label),))

    result = []
    for i, record in enumerate(P):
        # If its anchor is missing, allow every address of that anchor.
        choices = {(i, path) for path in diagonal(U[i][i][1], ())}
        for J, pool in record:
            for T, marks in pool:
                for side, x in zip(J, marks, strict=True):
                    choices.update((side, path) for path in allowed(T, marks, x, -1, ()))
        result.append(frozenset(choices))
    return tuple(result)


def partitions(choices):
    """At most five simplex vertices, with a common possible contact per block."""
    def visit(left, blocks):
        if not left:
            yield blocks
            return
        i, *others = left
        for part in gr.walks.subsets(others):
            if choices[i].intersection(*(choices[j] for j in part)):
                rest = tuple(j for j in others if j not in part)
                yield from visit(rest, blocks+((i, *part),))
    return tuple(visit(tuple(range(len(choices))), ()))


@lru_cache(None)
def prices(m, blocks):
    """Three minima per side support for edge, axis and vertex height."""
    result = {}
    for B in gr.walks.subsets(range(m)):
        if len(B) == m:
            continue
        options = []
        for partition in blocks:
            edge = axis = 0
            for group in partition:
                marked = sum(i in B for i in group)
                free = len(group)-marked
                edge += free*(m-len(B)-free)
                axis += free*(len(B)-marked)
            options.append((edge, axis, edge+axis))
        result[B] = tuple(map(min, zip(*options, strict=True)))
    return result


def right_classes(n):
    """Reconstruct the corner keys and the ordinary count of right corners."""
    keys = set()
    pairs = Counter()
    for c, types in am.scope(n, False).items():
        for T in types:
            for i, j in combinations(range(T[1]), 2):
                keys.add(sizes.category(c, T, i, j)[0])
        for T, D in combinations_with_replacement(types, 2):
            if not am.types_together(n, c, T, D):
                continue
            pairs[join("ordinary_pair", c, T, D)] = (1 if T == D else 2)*T[1]*D[1]
            for a in am.freq(T):
                for b in am.freq(D):
                    keys.add(sizes.outside(c, a, b))
    return keys, pairs


def generate(n, watch=None):
    assert n in (8, 9, 10)
    keys, count = right_classes(n)
    edge, axis, vertex, polygon = (Counter() for _ in range(4))
    for key in sorted(keys):
        if key[2]:
            continue
        assert key[1:] == (2, 0, 0)
        count[join("ordinary_tri", *key)] -= 2
        count[join("ordinary_quad", *key)] -= 2
        z, b = (join("size", name, 5, *key) for name in ("z", "b"))
        edge[z], edge[b] = 2, 1
        axis[b] = 1
        vertex[z], vertex[b] = 2, 2
        polygon[z] = 2
    reps = ex.representatives(n)
    for k, (g, U, P) in enumerate(comp.completions(n)):
        m = len(U)
        t = untouched(n, U)
        observed = watch is not None and (g, U) in watch
        if not t and not observed:
            continue
        choices = addresses(U, P)
        if frozenset.intersection(*choices) and not observed:
            continue
        blocks = partitions(choices)
        if observed:
            watch[g, U] = k, t, blocks
        if not t or (tuple(range(m)),) in blocks:
            continue
        costs = prices(m, blocks)
        first = t*costs[()][0]
        a, A = gr.catalog()[g]
        assert a+1 == m and first > 0
        for q, _ in census.possibilities(n, U, P, A, keys, reps):
            count[join("ordinary", k, q)] -= first
            polygon[join("ordinary", k, q)] -= first
            edge[join("baseheight", k, q)] -= first
            vertex[join("baseheight", k, q)] -= first
        lo, hi = cov.response(cov.entry_tokens(U))
        for B, (e, x, v) in costs.items():
            if not B:
                continue
            for i, j in combinations_with_replacement(B, 2):
                w = t*down((1 if i == j else 2)*lo[B][i][j])
                if w:
                    name = im.qname(k, i, j)
                    for row, cost in ((edge, e), (axis, x), (vertex, v), (polygon, e)):
                        row[name] -= w*cost
            if hi[B] is None:
                name = join("shape_excess", k, *B)
                for row, cost in ((edge, e), (axis, x), (vertex, v), (polygon, e)):
                    row[name] -= t*cost
    for label, row in (("count", count), ("edge", edge), ("axis", axis),
                       ("vertex", vertex), ("polygon", polygon)):
        yield "ge", "transverse_"+label, {key: value for key, value in row.items() if value}


def rows(n):
    yield from generate(n)


def control(fixture):
    """Read the partitions from actual edges and the charges from actual heights."""
    sample = fixture.example()
    F, _, dot, walls, G, V, rays, norms, actual = sample
    z = next(iter(actual.values()))[1]
    delta = -dot(z, z)
    n = 8
    types = sorted({T for pool in am.scope(n, False).values() for T in pool})
    data = defaultdict(lambda: F(0))
    faces = defaultdict(list)
    points = {frozenset(I): v for v, I in enumerate(V)}
    for I in points:
        for i in I:
            faces[I-{i}].append(I)
        for i, j in combinations(I, 2):
            faces[I-{i, j}].append(I)

    def arrives(I, i):
        B, = set(faces[I-{i}]) - {I}
        h, = B-I
        return h

    @lru_cache(None)
    def measure(R):
        q = len(am.match_components(tuple(R), G, types))
        C = fixture.inverse([[G[i][j]/2 for j in R] for i in R], F)
        f = [-dot(z, walls[i]) for i in R]
        return q, delta+sum((C[i][j]*x*y/2 for i, x in enumerate(f)
                             for j, y in enumerate(f)), F(0))

    right = long = 0
    for I, v in points.items():
        height = dot(z, rays[v])
        H = height*height/norms[v]
        components = am.match_components(tuple(I), G, types)
        c = len(components)
        counts = Counter(T for T, _ in components)
        for T, D in combinations_with_replacement(sorted(counts), 2):
            data[join("ordinary_pair", c, T, D)] += delta*counts[T]*(counts[D]-int(T == D))
        owner = {node: a for a, (_, group) in enumerate(components) for node in group}
        for i, j in combinations(I, 2):
            if owner[i] == owner[j]:
                continue
            right += 1
            R = I-{i, j}
            r, Z = measure(R)
            sides = len(faces[R])
            if sides < 5:
                data[join("ordinary_tri" if sides == 3 else "ordinary_quad", r, 2, 0, 0)] += delta
            else:
                long += 1
                data[join("size_z", 5, r, 2, 0, 0)] += Z
                data[join("size_b", 5, r, 2, 0, 0)] += H-Z

    records = list(comp.measured_sides(G, V))
    watch = {(g, U): None for g, U, _, _ in records}
    tests = list(generate(n, watch))
    transverse = forced = 0
    for g, U, S, K in records:
        k, t, blocks = watch[g, U]
        q, Z = measure(frozenset(K))
        data[join("ordinary", k, q)] += delta
        data[join("baseheight", k, q)] += Z
        active = set(S)
        while True:
            extra = {i for i in K if i not in active and any(G[i][j] != 0 for j in active)}
            if not extra:
                break
            active.update(extra)
        outside = set(K)-active
        assert t <= len(outside)
        forced += t*prices(len(S), blocks)[()][0]
        for wall in outside:
            transverse += 1
            classes = defaultdict(list)
            for i, node in enumerate(S):
                I = frozenset((*K, *S))-{node}
                assert I in points
                classes[arrives(I, wall)].append(i)
            observed = tuple(tuple(group) for group in classes.values())
            assert observed in blocks, (k, observed)
            for i, j in combinations(range(len(S)), 2):
                R = frozenset((*K, *S))-{wall, S[i], S[j]}
                assert (len(faces[R]) == 4) == any(i in B and j in B for B in observed)

    class Replay:
        @staticmethod
        def example():
            return sample
        inverse = staticmethod(fixture.inverse)

    for _, g, U, M, _ in cov.samples(Replay):
        k = watch[g, U][0]
        for i, j in combinations_with_replacement(range(len(U)), 2):
            data[im.qname(k, i, j)] += M[i][j]
    for kind, label, row in tests:
        value = am.element_value(row, data, F)
        assert kind == "ge" and row and value.sign() >= 0, (label, value.encoded())
    return dict(rows=len(tests), simplexes=len(records), right_corners=right,
                long_right_corners=long, transverse_directions=transverse,
                forced_oriented_long_corners=forced)
