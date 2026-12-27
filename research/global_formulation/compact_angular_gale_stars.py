"""Charge the ends of length-three paths in every two-omission graph."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json

from .compact_angular_links import partitions, token
from . import compact_angular_long_corners as lc

DESCRIPTION = "research/global_formulation/compact_angular_gale_stars.md"
P6 = "data/known_examples/p6_10_exact_certificate.json"
SUPPLEMENTS = (P6, lc.DESCRIPTION, *lc.SUPPLEMENTS,
               "research/global_formulation/compact_angular_long_corners.py",
               "research/global_formulation/compact_angular_surplus.md")


def endpoints(A, b):
    d = sum(A)
    assert b >= len(A) >= 2 and max(A) <= 4
    cost = Q(0)
    for i, a in enumerate(A):
        t = (a+1)*(d-a)//(b-1)
        cost += (2*t+1)*(d-a)-Q(t*(t+1)*(b-1), a+1)
        cost -= sum(x*x for j, x in enumerate(A) if j != i)
    return cost


def price(A, b, h):
    return sum(a*x*(3+max(0, a+x-h)) for a, x in combinations(A, 2))-endpoints(A, b)


def rows(n):
    assert n in (8, 9, 10)
    for d in range(4, n+1):
        # The final class is pooled and has no fixed number of absent walls.
        for b in range(3, d):
            parts = [A for A in partitions(d) if 2 <= len(A) <= b]
            for h in range(2, 9):
                terms = {A: price(A, b, h) for A in parts}
                # Omit only consequences of nonnegativity and 4Q <= P.
                if all(c+min(h-3, 0)*sum(a*x for a, x in combinations(A, 2)) >= 0
                       for A, c in terms.items()):
                    continue
                for m in range(d, n+1):
                    prefix = "" if m == n else f"walks_{m}_"
                    tag = f"{d}_{b}"
                    row = {prefix+"face_groups_"+tag+"_"+token(A): c for A,c in terms.items() if c}
                    if h != 3:
                        row[prefix+"link_quads_"+tag] = 4*(h-3)
                    yield "ge", f"gale_stars_{m}_{tag}_{h}", row


def p6_vertices(field):
    """Two independent tests on all possible vertices of the stored P6,10.

    Use the signed kernel directly, without dividing by an affine chart
    or assuming general position. Singular complements cannot be vertices.
    """
    record = json.loads((Path(__file__).resolve().parents[2]/P6).read_bytes())
    basis = record["golden_crystallographic_scaling"]
    T = field(5)
    phi = T(Q(1, 2), Q(1, 2))
    labels = frozenset(range(10))
    G = [[T(d*int(i == j)) for j in range(10)] for i, d in enumerate(basis["diagonal"])]
    def put(i, j, ab):
        a, b = ab
        G[i-1][j-1] = G[j-1][i-1] = a+b*phi
    for i, j, m in record["unit_gram"]["ordinary_edges_i_j_m"]:
        put(i, j, basis["ordinary_entry_by_m_as_a_plus_b_phi"][str(m)])
    for e in basis["dotted_entries_as_a_plus_b_phi"]:
        put(*e["facets"], e["entry"])

    # Row reduction yields a homogeneous Gale vector per original wall.
    R, pivots = [list(row) for row in G], []
    for j in range(10):
        t = len(pivots)
        p = next((k for k in range(t, 10) if R[k][j] != 0), None)
        if p is None:
            continue
        R[t], R[p] = R[p], R[t]
        R[t] = [x/R[t][j] for x in R[t]]
        for k in range(10):
            if k != t:
                R[k] = [x-R[k][j]*y for x,y in zip(R[k], R[t], strict=True)]
        pivots.append(j)
    free = sorted(labels-set(pivots))
    assert len(free) == 3
    gale = [[-R[pivots.index(i)][j] if i in pivots else T(int(i == j))
             for j in free] for i in range(10)]
    assert all(sum(row[i]*gale[i][j] for i in labels) == 0 for row in G for j in range(3))

    def det(a, b, c):
        return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
                   for i in range(3))

    def positive(I):
        M = [[G[i][j] for j in I] for i in I]
        for t in range(len(M)):
            if M[t][t].sign() <= 0:
                return False
            for i in range(t+1, len(M)):
                k = M[i][t]/M[t][t]
                for j in range(t+1, len(M)):
                    M[i][j] -= k*M[t][j]
        return True

    vertices = []
    for I in combinations(range(10), 6):
        C = [gale[i] for i in sorted(labels-set(I))]
        signs = {(-1)**i*det(*(C[:i]+C[i+1:])).sign() for i in range(4)}
        strict = len(signs) == 1 and 0 not in signs
        assert strict == positive(I), I
        if strict:
            vertices.append(frozenset(I))
    assert len(vertices) == 31
    return vertices


def measure(vertices, n):
    """Count both the endpoints and the centers, before summing any faces."""
    faces, arrival = defaultdict(list), {}
    for I in vertices:
        for r in range(n+1):
            for J in combinations(I, r):
                faces[frozenset(J)].append(I)
    for I in vertices:
        for i in I:
            K, = (L for L in faces[I-{i}] if L != I)
            arrival[I, i], = K-I
    statistics = Counter()
    cells = {}
    for R, points in faces.items():
        d = n-len(R)
        labels = frozenset().union(*points)-R
        b = len(labels)-d
        if not 3 <= b < d:
            continue
        data, groups = Counter(), Counter()
        tag = f"{d}_{b}"
        graphs = defaultdict(lambda: defaultdict(set))
        for I in points:
            A = tuple(sorted(Counter(arrival[I, i] for i in I-R).values(), reverse=True))
            assert 2 <= len(A) <= b
            groups[A] += 1
            data["face_groups_"+tag+"_"+token(A)] += 1
            for i,j in combinations(labels-I, 2):
                H = graphs[I | {i,j}]
                H[i].add(j)
                H[j].add(i)
        squares = sum(len(P) == n-2 and R <= P and len(L) == 4 for P,L in faces.items())
        data["link_quads_"+tag] = squares
        S, paths, closed, direct = 0, 0, 0, 0
        for J, H in graphs.items():
            for v, N in H.items():
                a = [len(H[i])-1 for i in N]
                direct += sum(a)**2-sum(x*x for x in a)
                for i in N:
                    if i < v:
                        continue
                    for k in N-{i}:
                        for l in H[i]-{v}:
                            assert k != l
                            paths += 1
                            val = len(H[k])+len(H[l])-2
                            S += val
                            if l in H[k]:
                                closed += 1
                            else:
                                assert val <= 3 and not H[k] & H[l]
                                C = J-{k,l}
                                assert C not in faces
                                for u in sorted(C):
                                    if C-{u} not in faces:
                                        C = C-{u}
                                assert H[k] | H[l] <= C and len(C) <= 5
        assert direct == S and closed == 4*squares
        assert paths == sum(y*sum(a*x for a,x in combinations(A, 2)) for A,y in groups.items())
        bound = sum(endpoints(A, b)*y for A,y in groups.items())
        assert S >= bound
        for h in range(2, 9):
            rhs = 4*(h-3)*squares+sum(y*price(A, b, h) for A,y in groups.items())
            assert rhs >= S-bound
        statistics.update(dict(faces=1, graphs=len(graphs), long_paths=paths-closed,
                               quadrilaterals=squares, endpoint_weight=S, price_checks=7))
        cells[R] = data
    if n == 8:
        array = list(rows(n))
        for U in faces:
            m = n-len(U)
            if m < 4:
                continue
            prefix = "" if m == n else f"walks_{m}_"
            point = Counter()
            for R, data in cells.items():
                if U <= R:
                    point.update({prefix+k:v for k,v in data.items()})
            for kind, label, row in array:
                if label.startswith(f"gale_stars_{m}_"):
                    assert kind == "ge" and sum(x*point[k] for k,x in row.items()) >= 0
                    statistics["support_checks"] += 1
    assert statistics["long_paths"] and statistics["quadrilaterals"]
    return dict(statistics)


def control(fixture):
    return dict(rows=len(list(rows(8))), variables=0,
                h8=measure(tuple(map(frozenset, fixture.example()[5])), 8),
                p6_10=measure(p6_vertices(fixture.field), 6), gale_complements=210)
