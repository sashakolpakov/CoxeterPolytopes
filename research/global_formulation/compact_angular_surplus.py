"""Facet surplus, missing pairs and large simplex groups in all walk slices."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_links as links

DESCRIPTION = "research/global_formulation/compact_angular_surplus.md"


def minimum(d):
    assert 2 <= d <= 10
    return 1 + (d >= 5) + (d >= 8) + (d >= 9)


@lru_cache(None)
def missing(d, b):
    """Upper bound on the number of disjoint facet pairs."""
    assert b >= minimum(d)
    if d == 2:
        return (b+2)*(b-1)//2
    if b == 1:
        return 0
    if d >= 4 and b == 2:
        return int(d < 6)
    return max([0] + [min((d+b)*q//2, q*q + missing(d-1, b-q))
                      for q in range(1, b-minimum(d-1)+1)])


def coefficients(d, b):
    """Columns of an exact surplus class, in coordinates g, Y, Q."""
    assert 1 <= b < d
    if b <= 2:
        for P in links.partitions(d):
            if len(P) != b:
                continue
            H = links.product_data(d, P, 1)
            g = [1] + [H[i]-H[i-1] for i in range(1, d//2+1)]
            quad = comb(P[0]+1, 2)*comb(P[1]+1, 2) if b == 2 else 0
            yield f"link_product_{d}_" + links.token(P), g, {P: sum(H)}, quad
        return
    tag = f"{d}_{b}"
    for j in range(d//2+1):
        if j == 1:
            continue
        g = [0]*(d//2+1)
        g[j] = 1
        g[1] = (b-1)*g[0]
        yield f"link_g_{tag}_{j}", g, {}, 0
    for P in links.partitions(d):
        if 2 <= len(P) <= b:
            yield f"face_groups_{tag}_" + links.token(P), [0]*(d//2+1), {P: 1}, 0
    yield f"link_quads_{tag}", [0]*(d//2+1), {}, 1


def incidence(m, prefix):
    """The child counts left over after removing all low-surplus parents."""
    for d in range(4, m+1):
        k = d-1
        for B in range(max(2, minimum(k)), k):
            diff = defaultdict(Counter)
            for dim in (k, d):
                for b in range(minimum(dim), B+1):
                    for name, g, groups, quad in coefficients(dim, b):
                        x = prefix + name
                        if dim == k:
                            h = g
                            Y = groups
                            scale = m-d+1
                        else:
                            g.append(0)  # Central difference in odd dimension.
                            h = [(i+1)*g[i+1] + (d-i+1)*g[i] for i in range(k//2+1)]
                            Y = Counter()
                            for P, v in groups.items():
                                for A, a in links.subsets(P, k).items():
                                    Y[A] += a*v
                            quad *= d-2
                            scale = -1
                        for i, value in enumerate(h):
                            diff[f"g{i}"][x] += scale*value
                        diff["low"][x] += scale*(h[1]-(minimum(k)-1)*h[0])
                        diff["high"][x] += scale*((B-1)*h[0]-h[1])
                        diff["quad"][x] += scale*quad
                        excess = -4*quad
                        for A, v in Y.items():
                            diff["group_"+links.token(A)][x] += scale*v
                            excess += v*(comb(k, 2)-sum(comb(i, 2) for i in A)-4*comb(A.count(4), 2))
                        diff["long"][x] += scale*excess
            # A parent just above the cutoff contributes at least the sum
            # of the disjointness degrees divided by their maximum.
            b = B+1
            gap = b-minimum(k)
            degree = Counter({x: gap*v for x, v in diff["g0"].items()})
            if b >= minimum(d):
                for name, g, _, _ in coefficients(d, b):
                    degree[prefix+name] -= 2*(comb(b, 2)*g[0]-g[2])
                diff["degree"] = degree
            for label, a in diff.items():
                row = {x: v for x, v in a.items() if v}
                if row and min(row.values()) < 0:
                    yield "ge", f"surplus_{prefix}{d}_{B}_{label}", row


def rows(n):
    """Each item gives a row type, a unique label and a linear expression."""
    assert n in (8, 9, 10)
    for m in range(4, n+1):
        yield from incidence(m, "" if m == n else f"walks_{m}_")
    for m in range(5, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        for d in range(5, m+1):
            for b in range(max(minimum(d), 3), d):
                tag = prefix + f"link_g_{d}_{b}_"
                for i in range(2, d//2):
                    yield "ge", "growth_" + tag + str(i), {
                        tag+str(i): b-1+i, tag+str(i+1): -(i+1)}
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        key = prefix + "link_product_8_44"
        yield "eq", "no_" + key, {key: 1}
        for d in range(8, m+1):
            patterns = links.partitions(d)
            for b in range(3, d+1):
                suffix = f"{d}_{b}"
                groups = {prefix + "face_groups_" + suffix + "_" + links.token(P): P
                          for P in patterns if 2 <= len(P) <= b}
                quad = prefix + "link_quads_" + suffix
                def g(j):
                    return prefix + "link_g_" + suffix + "_" + str(j)
                if b < minimum(d):
                    for key in [g(0), *(g(j) for j in range(2, d//2+1)), *groups, quad]:
                        yield "eq", "no_" + key, {key: 1}
                    continue
                if b < d:
                    floor = comb(b, 2) - missing(d, b)
                    if floor > 2:
                        yield "ge", "missing_pairs_" + prefix + suffix, {g(2): 1, g(0): -floor}
                if any(P.count(4) > 1 for P in groups.values()):
                    a = {key: comb(d, 2) - sum(comb(j, 2) for j in P) - 4*comb(P.count(4), 2)
                         for key, P in groups.items()}
                    assert all(v > 0 for v in a.values())
                    a[quad] = -4
                    yield "ge", "long_pairs_" + prefix + suffix, a


def append(model):
    meta = model["metadata"]
    n = meta["threshold"]
    assert n == meta["upper_dimension"] and meta["regime"] == "angle"
    names = set(model["variables"])
    labels = set(meta["equality_labels"]) | {v["name"] for v in model["blocks"]}
    counts = Counter()
    for kind, tag, row in rows(n):
        assert set(row) <= names and tag not in labels and row
        labels.add(tag)
        terms = {k: str(v) for k, v in row.items()}
        if kind == "eq":
            model["equations"].append(terms)
            meta["equality_labels"].append(tag)
        else:
            assert kind == "ge"
            model["blocks"].append(dict(name=tag, entries=[[terms]]))
        counts[kind] += 1
    meta.update(actual_polytope_lift=DESCRIPTION,
                uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    return dict(counts)


def control(fixture):
    """Every face is tested individually, so any nonnegative walk weights work."""
    original = fixture.example()[5]
    n = 8
    vertices = list(map(frozenset, original))
    faces = defaultdict(list)
    for v, I in enumerate(vertices):
        assert len(I) == n
        for r in range(n+1):
            for J in combinations(I, r):
                faces[frozenset(J)].append(v)
    assert len(faces) == 1411
    arrivals = {}
    for v, I in enumerate(vertices):
        for i in I:
            w, = set(faces[I-{i}]) - {v}
            arrivals[v, i], = vertices[w] - I
    size, surplus, tables = Counter(), Counter(), {}
    pairs4 = 0
    for J, points in faces.items():
        d = n - len(J)
        size[d] += 1
        if d < 2:
            continue
        labels = set().union(*(vertices[v] for v in points)) - J
        b = len(labels) - d
        surplus[d, b] += 1
        lost = sum(J | {i, j} not in faces for i, j in combinations(labels, 2))
        assert b >= minimum(d) and lost <= missing(d, b)
        groups = Counter()
        for v in points:
            free = vertices[v] - J
            parts = Counter(arrivals[v,i] for i in free)
            P = tuple(sorted(parts.values(), reverse=True))
            assert max(P) <= 4
            long_count = 0
            for i, j in combinations(free, 2):
                sides = len(faces[vertices[v] - {i,j}])
                assert (sides == 3) == (arrivals[v,i] == arrivals[v,j])
                long_count += sides >= 5
            pairs4 += comb(P.count(4), 2)
            assert long_count >= 4*comb(P.count(4), 2)
            groups[P] += 1
        if d < 3:
            continue
        point = tables[J] = Counter()
        if b <= 2:
            P, = groups
            assert len(P) == b
            point[f"link_product_{d}_" + links.token(P)] = 1
        else:
            f = Counter(n-len(K) for K in faces if J <= K)
            H = [sum((-1)**(i-j)*comb(i, j)*f[i] for i in range(j, d+1)) for j in range(d+1)]
            assert H[0] == 1 and H[1] == b
            tag = f"{d}_{min(b,d)}"
            point["link_g_"+tag+"_0"] = 1
            for i in range(1 if b >= d else 2, d//2+1):
                point[f"link_g_{tag}_{i}"] = H[i]-H[i-1]
            for P, count in groups.items():
                point[f"face_groups_{tag}_" + links.token(P)] = count
            point["link_quads_"+tag] = sum(
                len(K) == n-2 and len(V) == 4 and J <= K for K, V in faces.items())
        if d == n:
            assert b == 3
            full_groups = {links.token(P): v for P,v in groups.items()}
    # Test the complete row array separately on every supporting face. This
    # covers every nonnegative choice of the common weight in a walk slice.
    tests = Counter()
    arrays = list(rows(8))
    for J in tables:
        m = n-len(J)
        prefix = "" if m == n else f"walks_{m}_"
        point = Counter()
        for K, data in tables.items():
            if J <= K:
                point.update({prefix+key: v for key,v in data.items()})
        for kind, tag, a in arrays:
            x = next(iter(a))
            if (x.startswith("walks_") if m == n else not x.startswith(prefix)):
                continue
            v = sum(c*point[key] for key,c in a.items())
            assert (v == 0 if kind == "eq" else v >= 0), (tag, J, v)
            tests[m] += 1
    assert set(tests) == set(range(4, 9))
    table = {d: {b: comb(b, 2)-missing(d, b) for b in range(4, d)} for d in (9, 10)}
    assert [table[9][b] for b in (4, 5, 6)] == [4, 5, 5]
    assert [table[10][b] for b in (4, 5, 6)] == [6, 7, 9]
    return dict(faces=len(faces), sizes=dict(size), pairs_of_fours=pairs4,
                groups=full_groups, g2_lower=table, slice_row_tests=dict(tests))
