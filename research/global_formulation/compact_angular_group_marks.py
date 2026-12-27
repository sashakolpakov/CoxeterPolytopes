"""Heavy endpoints and pairs of light directions in the same simplex group."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_flag_groups as fg
from .compact_angular_flag_groups import am, combine, curv, join, links, series

DESCRIPTION = "research/global_formulation/compact_angular_group_marks.md"
SUPPLEMENTS = tuple(dict.fromkeys((
    fg.DESCRIPTION, *fg.SUPPLEMENTS,
    "data/known_examples/bugaenko_compact_h8.json",
    "scripts/check_compact_wall_example.py",
    "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
    "research/global_formulation/compact_angular_model.md",
    *("research/global_formulation/"+name+".py" for name in (
        "compact_angular_flag_groups", "compact_angular_model", "compact_angular_groups",
        "compact_angular_signs", "compact_angular_walks", "compact_angular_dual",
        "compact_endpoint_reach", "compact_distances", "data")),
)))

SPECIAL = {("F", 4): ("B", 2), ("H", 4): curv.I5}


def key(kind, j, r, S):
    return join("group_marks", kind, j, r, *S)


def light_corners(n, counts):
    """At a polygon delete exactly the two light nodes of one whole F4 or H4."""
    out = defaultdict(list)
    for V in series.indices(n):
        for T, U in SPECIAL.items():
            if T in V:
                rest = list(V)
                rest.remove(T)
                S = tuple(sorted((*rest, U)))
                out[S].append((V.count(T), counts[n, V, 0]))
    return {S: combine(*terms) for S, terms in out.items()}


def extension(n):
    assert n in (8, 9, 10)
    counts = series.transfers(n, False)
    corners = light_corners(n, counts)
    variables, rows = [], []
    eligible = set()
    for d in range(2, n+1):
        r = n-d
        for S in series.indices(r):
            inc = fg.incoming(r)[S]
            # Every light pair lies in a polygon obtained by keeping its two axes.
            if (d == 2 and S in corners) or any((r+1, R) in eligible for R, *_ in inc):
                eligible.add((r, S))

            def add(rel, name, *terms):
                row = combine(*terms)
                assert row
                rows.append((rel, join("group_marks", name, r, *S), row))

            def block(kind, j, s, U):
                if j > min(4, n-s) or (kind == "pair" and (s, U) not in eligible):
                    return {}
                return {key(kind, j, s, U): 1}

            G = {j: {fg.vertex(r, S, A): A.count(j) for A in links.partitions(d)
                     if j in A} for j in range(1, 5)}
            sizes = range(2, min(4, d)+1)
            E = {j: block("end", j, r, S) for j in sizes}
            W = {j: block("pair", j, r, S) for j in sizes}
            for j in sizes:
                variables.extend(E[j])
                variables.extend(W[j])
                add("ge", "slots_"+str(j), (j, G[j]), (-1, E[j]), (-2, W[j]))
                if j == 3 and W[j]:
                    add("ge", "one_pair", (1, G[j]), (-1, W[j]))

            # Keep the endpoint count for singletons implicit.
            singles = combine((2, fg.block("direct", r, S)),
                              *((a, counts[r+1, R, 0]) for R, _, _, a in inc),
                              *((-1, E[j]) for j in sizes))
            add("ge", "single_lower", (1, singles))
            if d == 2 and W[2]:
                add("ge", "polygon_pair", (1, corners[S]), (-1, W[2]))
                add("ge", "single_upper", (1, G[1]), (-1, singles),
                    (-2, corners[S]), (2, W[2]))
            else:
                add("ge", "single_upper", (1, G[1]), (-1, singles))

            add("ge", "triangle", (1, E[2]), (2, W[2]), (-Q(2, 3), G[2]))
            if d >= 3:
                add("ge", "tetrahedron", (1, E[3]), (1, W[3]), (-1, G[3]))
                if W[3]:
                    add("ge", "tetrahedron_ends", (1, E[3]), (-Q(3, 4), G[3]))
            if d >= 4:
                add("ge", "simplex_ends", (1, E[4]), (-Q(6, 5), G[4]))
                add("ge", "simplex_pair", (1, W[4]), (-Q(1, 5), G[4]))

            # Removing a direction outside a group preserves its size. Removing
            # one inside it preserves the mark only if the deleted axis is unmarked.
            for kind, top, width in (("end", E, 1), ("pair", W, 2)):
                for j in range(2, min(4, d-1)+1):
                    if not top[j]:
                        continue
                    add("eq", "restrict_"+kind+"_"+str(j),
                        (j-d, top[j]), (width-j-1, top.get(j+1, {})),
                        *((m, block(kind, j, r+1, R)) for R, m, _, _ in inc))
    return variables, rows


def control(fixture):
    """Direct H8 flags, including each possible minimal empty support per simplex."""
    n = 8
    _, _, _, _, gram, vertices, *_ = fixture.example()
    types = sorted({T for group in am.scope(n, False).values() for T in group})
    faces = defaultdict(list)
    for I in map(frozenset, vertices):
        for R in series.subset_counts(sorted(I)):
            faces[frozenset(R)].append(I)
    diagrams = {I: am.match_components(I, gram, types) for I in faces}
    threshold = {frozenset((i, j)): (gram[i][j]*gram[i][j]-2).sign()
                 for i, j in combinations(range(len(gram)), 2) if frozenset((i, j)) in faces}
    heavy = {e for e, s in threshold.items() if s >= 0}
    enter, ends, light, bonds = {}, {}, {}, {}
    for I in map(frozenset, vertices):
        bonds[I] = {e for e in heavy if e <= I}
        ends[I] = {i for e in bonds[I] for i in e}
        light[I] = {frozenset(nodes)-ends[I] for T, nodes in diagrams[I] if T in SPECIAL}
        assert all(len(pair) == 2 for pair in light[I])
        for i in I:
            other, = (J for J in faces[I-{i}] if J != I)
            h, = other-I
            enter[I, i] = h

    data, direct, supports = Counter(), Counter(), Counter()
    seen = set()
    for R, points in faces.items():
        r, d = len(R), n-len(R)
        U = series.monomial(T for T, _ in diagrams[R])
        for mu in series.subset_counts(U):
            data[series.column(r, mu)] += 1/series.scale(mu)
        if d < 2:
            continue
        for I in points:
            released = I-R
            groups = defaultdict(set)
            for i in released:
                groups[enter[I, i]].add(i)
            A = tuple(sorted(map(len, groups.values()), reverse=True))
            data[fg.vertex(r, U, A)] += 1
            data[fg.tag("direct", r, U)] += sum(e <= released for e in bonds[I])
            if d == 2:
                direct[U] += int(released in light[I])
            for h, J in groups.items():
                j = len(J)
                if j == 1:
                    continue
                assert 2 <= j <= 4
                data[key("end", j, r, U)] += len(J & ends[I])
                data[key("pair", j, r, U)] += sum(e <= J for e in light[I])
                K, S = I-J, frozenset(J | {h})
                if (K, S) in seen:
                    continue
                seen.add((K, S))
                assert set(faces[K]) == {K | (S-{x}) for x in S}
                total = 0
                for t in range(5-j):
                    for extra in combinations(K, t):
                        L = S.union(extra)
                        if L in faces or not all(L-{x} in faces for x in L):
                            continue
                        total += 1
                        choices = {e for e in heavy if e <= L}
                        larger = {e for e in choices if threshold[e] > 0}
                        assert choices
                        for e in larger or choices:
                            cost = sum(len(e & S) for x in S if x not in e)
                            if j == 4 or (j == 3 and cost < 4) or (j == 2 and cost < 2):
                                assert len(L) == 5
                                assert any((L-{x}-e) in light[K | (S-{x})]
                                           for x in S-e if (L-{x}-e) <= S)
                assert total
                supports[total] += 1
    corners = light_corners(n, series.transfers(n, False))
    assert all(series.value(corners.get(U, {}), data) == direct[U]
               for U in series.indices(n-2))
    columns, rows = extension(n)
    names = set(columns)
    assert len(names) == len(columns) and all(data[k] >= 0 for k in names)
    assert all(k in names for k, v in data.items() if v and k.startswith("group_marks_"))
    for relation, label, row in rows:
        value = series.value(row, data)
        assert (value == 0 if relation == "eq" else value >= 0), (label, value)
    return dict(variables=len(columns), rows=len(rows), faces=len(faces),
                simplices=len(seen), supports=dict(supports), light_corners=sum(direct.values()))
