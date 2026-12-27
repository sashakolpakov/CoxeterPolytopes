"""Incidence and height costs of marked eight-faces, in the parent columns."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_angular_model as am
from . import compact_angular_surplus as surplus
from .compact_angular_links import HALF, curv, join, partitions, token

DESCRIPTION = "research/global_formulation/compact_angular_disjoint_child.md"
SUPPLEMENTS = ("research/global_formulation/compact_angular_eleven.md",)
E8 = ("E", 8)


@lru_cache(None)
def marked_face():
    """One forced face, not a list of candidate ambient diagrams."""
    a, b, x = 10, 9, 4
    U, V = set(range(4)), set(range(5, 9))
    empty = [{a, b}, U | {b}, U | {x}, V | {x}, V | {a}]
    G = {i: {} for i in range(11)}
    for i, j in [*((i, i+1) for i in range(8)), (a, 5), (b, 3)]:
        G[i][j] = G[j][i] = 5 if (i, j) in ((0, 1), (7, 8)) else 3
    faces = {frozenset(J): curv.split(G, J) for k in range(12)
             for J in combinations(range(11), k) if all(not E.issubset(J) for E in empty)}
    counts = Counter(8-len(J) for J in faces)
    assert counts == dict(enumerate((41, 164, 316, 374, 294, 156, 54, 11, 1)))
    assert sum(D == (E8,) for D in faces.values()) == 2
    return G, faces, counts


@lru_cache(None)
def missing(d, b):
    """Maximum degree drops by one in a nine-face of surplus at most seven."""
    if d == 8:
        return surplus.missing(d, b)
    assert d in (9, 10) and 4 <= b < d
    low = 4 if d == 10 or b <= 7 else 3
    return max([0] + [min((d+b)*q//2, q*q + missing(d-1, b-q))
                      for q in range(1, b-low+1)])


def marked_counts(faces):
    """Read group sizes from edge completions in the forced face lattice."""
    groups = Counter()
    vertices = [I for I in faces if len(I) == 8]
    for I in vertices:
        targets = Counter()
        for i in I:
            j, = [s for s in range(11) if s not in I and (I-{i}) | {s} in faces]
            targets[j] += 1
        groups[tuple(sorted(targets.values(), reverse=True))] += 1
    out = {join("face_groups", 8, 3, token(A)): groups[A]
           for A in partitions(8) if 2 <= len(A) <= 3}
    assert sum(out.values()) == 41
    out["link_quads_8_3"] = sum(sum(I <= J for J in vertices) == 4
                               for I in faces if len(I) == 6)
    out.update({join("link_g", 8, 3, j): 2 for j in (2, 3, 4)})
    return out


def observed(n, faces):
    """Only components from the marked face, ignoring its extra retaining walls."""
    out = Counter()
    for S, D in faces.items():
        r = n-8+len(S)
        freq = Counter(D)
        for A, k in freq.items():
            out[join("face_single", r, A)] += k
        for A, B in combinations_with_replacement(sorted(freq), 2):
            v = freq[A]*(freq[B]-(A == B))
            if v:
                out[join("face_twice", r, A, B)] += v
    return out


def rows(n):
    assert n in (8, 9, 10)
    _, faces, counts = marked_face()
    exact_counts = marked_counts(faces)
    all_marks = {}
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        count = prefix+"link_g_8_3_0"
        marks = {count: 1}
        for name, k in sorted(exact_counts.items()):
            row = {prefix+name: 1}
            if k:
                row[count] = -k
            yield "eq", "marked_count_"+prefix+name, row
        all_marks.update(marks)
        for j, k in sorted(counts.items()):
            if m < n and j == 1:
                continue  # The walk slice has no independent edge count.
            name = join("face_units", n-j) if m == n else (
                join("walk_vertex", m) if j == 0 else join("walks", m, "face", j))
            yield "ge", join("marked_face", m, j), {name: 1, **{s: -k*v for s, v in marks.items()}}
        if m == n:
            for name, k in sorted(observed(n, faces).items()):
                yield "ge", "marked_occurrence_"+name, {name: 1, **{s: -k*v for s, v in marks.items()}}
        if m >= 9:
            yield "ge", join("marked_parents", m), {
                prefix+"link_g_9_8_0": 1, prefix+"link_g_9_9_1": 1, prefix+"link_g_9_9_0": -6,
                **{s: -(m-8)*v for s, v in marks.items()}}
        for d in range(9, m+1):
            for b in range(4, d):
                bound = missing(d, b)
                assert bound <= surplus.missing(d, b)
                if bound < surplus.missing(d, b):
                    tag = prefix+join("link_g", d, b)
                    yield "ge", "marked_degree_"+tag, {
                        tag+"_2": 1, tag+"_0": bound-comb(b, 2)}
    yield "ge", "marked_vertex_mass", {"total": 1, **{s: -87*v for s, v in all_marks.items()}}
    energy = {join("energy", c, E8): 1 for c, types in am.scope(n, False).items() if E8 in types}
    yield "ge", "marked_energy", {**energy, **{s: -33*v for s, v in all_marks.items()}}
    energy.update({join("energy", c, ("H", 4)): 1 for c, types in am.scope(n, False).items()
                   if ("H", 4) in types})
    yield "ge", "marked_joint_energy", {**energy, **{s: -46*v for s, v in all_marks.items()}}
    if n >= 9:
        # These two published pair results apply only to the entire Coxeter chamber.
        for b in range(4, n):
            yield "ge", join("two_disjoint_pairs", n, b), {
                join("link_g", n, b, 0): comb(b, 2)-2, join("link_g", n, b, 2): -1}
        for b in range(4, n-4):
            assert missing(n, b) < 2
            yield "eq", join("exclude_extra", n, b), {join("link_g", n, b, 0): 1}
        yield "ge", join("whole_facets_min", n), {"face_units_1": 1, "face_units_0": -(2*n-4)}


def control(fixture):
    """Independently reconstruct incidences and Gram geometry from the H8 data."""
    F, _, dot, _, gram, vertices, rays, norms, actual = fixture.example()
    graph, faces, counts = marked_face()
    assert len(gram) == 11
    phi = F(HALF, HALF)
    for i, j in combinations(range(11), 2):
        expected = 2*phi if (i, j) == (9, 10) else {2: 0, 3: 1, 5: phi}[graph[i].get(j, 2)]
        assert -gram[i][j] == expected
    actual_faces = {frozenset(J) for I in vertices for r in range(9) for J in combinations(I, r)}
    assert faces.keys() == actual_faces
    poly = {S: curv.split(graph, S) for S in actual_faces}
    assert poly == faces
    h = [sum((-1)**(k-j)*comb(k, j)*counts[k] for k in range(j, 9)) for j in range(9)]
    assert h == [1, 3, 5, 7, 9, 7, 5, 3, 1]
    fixed = dict(observed(8, poly))
    fixed.update({join("face_units", r): counts[8-r] for r in range(9)})
    fixed["link_g_8_3_0"] = 1
    fixed.update({join("link_g", 8, 3, j): h[j]-h[j-1] for j in (2, 3, 4)})
    # Independent incidence calculation using only the example's vertex sets.
    groups = Counter()
    for I in vertices:
        neighbors = [set(J)-set(I) for J in vertices if len(set(J)-set(I)) == 1]
        assert len(neighbors) == 8
        freq = Counter(next(iter(J)) for J in neighbors)
        groups[tuple(sorted(freq.values(), reverse=True))] += 1
    for A in partitions(8):
        if 2 <= len(A) <= 3:
            fixed[join("face_groups", 8, 3, token(A))] = groups[A]
    sizes = Counter(frozenset(J) for I in vertices for J in combinations(I, 6))
    fixed["link_quads_8_3"] = sum(size == 4 for size in sizes.values())
    assert missing(9, 4) == missing(10, 4) == 0 and missing(10, 5) == 1
    idx = {frozenset(I): j for j, I in enumerate(vertices)}
    q = idx[frozenset(range(9))-{4}]
    a, b = [idx[S] for S, T in poly.items() if T == (E8,)]
    t = phi*phi*phi
    t = t*t
    for i, j, c in ((q, a, t), (q, b, t), (a, b, 2*t-1)):
        v = -dot(rays[i], rays[j])
        assert v.sign() > 0 and v*v == c*c*norms[i]*norms[j]
    assert (8*t-143).sign() > 0
    assert (112*t+9-49*41).sign() > 0
    assert poly[frozenset(vertices[q])] == (("H", 4), ("H", 4))
    constraints = list(rows(8))
    for _, centre, *_ in actual.values():
        delta = -dot(centre, centre)
        heights = [dot(centre, p)*dot(centre, p)/r for p, r in zip(rays, norms, strict=True)]
        point = {name: coeff*delta for name, coeff in fixed.items()}
        point["total"] = sum(heights, F(0))
        point[join("energy", 1, E8)] = heights[a]+heights[b]-2*delta
        # Omit all nonnegative H4 terms except the forced pair at Q.
        for c, types in am.scope(8, False).items():
            if ("H", 4) in types:
                point[join("energy", c, ("H", 4))] = heights[q]-delta if c == 2 else F(0)
        for kind, tag, row in constraints:
            assert kind in ("ge", "eq") and row.keys() <= point.keys()
            value = am.element_value(row, point, F)
            assert (value.sign() == 0 if kind == "eq" else value.sign() >= 0), tag
    return dict(rows=len(constraints), faces=len(actual_faces), vertices=len(vertices),
                groups={token(A): k for A, k in groups.items()}, quads=fixed["link_quads_8_3"],
                centres=len(actual), ambient_parent_rows_exercised=False)
