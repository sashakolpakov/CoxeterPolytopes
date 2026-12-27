"""Linear endpoint comparisons on the common angular matching table."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import isqrt

from . import compact_angular_matching as mat
from .compact_distances import O, root

DESCRIPTION = "research/global_formulation/compact_angular_endpoint_prices.md"
GRID = 10**7


def pair_floor(left, right):
    """Lower bound for cosh(L)^2 from the two orientations of the edge."""
    l, _, a, b, q = left
    r, _, c, d, p = right
    return max(O, l*l, r*r, max(a, d)*max(b, c)*max(q, p)**2)


def splits(left, right, M):
    """Assign C_i>=1 with C_i*C_j<=M_ij for every possible pair."""
    # One choice starts from the direct lower bounds on cosh(L). Another
    # uses the relative costs of the two inverse diagonals multiplied by q.
    def cost(v):
        return v[2]*v[4]

    ratio = root(min(map(cost, right.values())) / min(map(cost, left.values())))
    direct = {i: v[0] for i, v in left.items()}
    scaled = {i: min(min(M[i].values()), max(O, ratio*cost(v))) for i, v in left.items()}
    seen = set()
    for mode, start in (("direct", direct), ("scaled", scaled)):
        B = {j: min(M[i][j]/start[i] for i in left) for j in right}
        A = {i: min(M[i][j]/B[j] for j in right) for i in left}
        assert min(A.values()) >= 1 and min(B.values()) >= 1
        assert all(A[i]*B[j] <= M[i][j] for i in left for j in right)
        key = tuple(A.values()), tuple(B.values())
        if key not in seen:
            seen.add(key)
            yield mode, A, B


def tangent(C, kind, target):
    """Return integer coefficients (a,d) for (a*x-d*z)/GRID."""
    beta = root((C-1)/(C+1))
    s = max(beta, Q(1, 10)) if target == "balance" else (
        (beta + Q(1, 3))/2 if target == "middle" else Q(1, 3))
    assert 0 <= beta < 1 and 0 < s < 1
    t = (s-beta)/(1-beta*s)
    if kind == "tanh":
        value, slope = t, 1-t*t
    else:
        assert kind == "exp"
        value, slope = t/(1+abs(t)), (1-abs(t))/(1+abs(t))
    a = slope*(1-s*s)/(2*s)
    d = slope*s/2 - value
    return -((-a*GRID)//1), (d*GRID)//1


def charge_floor(m, a, b):
    """Floor of the sharp two-end cost at integer rates a,b."""
    assert m >= 1 and a > 0 and b > 0
    square = (a+b)**2 + 4*a*b*(m-1)
    return (isqrt(square//1)-a-b)//2


def cell_rows(tag, l, m):
    """Keep both endpoint measurements in the same oriented cell."""
    assert m >= l*l >= 1
    for a, b in ((1, 4), (4, 1), (1, 1)):
        d = Q(charge_floor(m, GRID*a, GRID*b), GRID)
        if a == b and d <= l-1:
            continue
        row = {"cellx_"+tag: Q(a), "celly_"+tag: Q(b)}
        if d:
            row["cellz_"+tag] = -d
        yield "ge", f"endpoint_cell_{tag}_{a}_{b}", row


def tighten(M, L, R):
    """Improve charges with the sharp two-end cost and check all pairs."""
    bound = {}
    for i, (a, d) in L.items():
        bound[i] = {}
        for j, (b, f) in R.items():
            k = charge_floor(M[i][j], a, b)
            assert d+f <= k
            bound[i][j] = k
    D = {i: min(bound[i][j]-R[j][1] for j in R) for i in L}
    F = {j: min(bound[i][j]-D[i] for i in L) for j in R}
    assert all(D[i] >= L[i][1] for i in L) and all(F[j] >= R[j][1] for j in R)
    assert all(D[i]+F[j] <= bound[i][j] for i in L for j in R)
    terms = Counter()
    # A self-reverse marking uses the same columns on both sides.
    for part, charge in ((L, D), (R, F)):
        for tag, (a, _) in part.items():
            terms["cellx_"+tag] += a
            terms["cellz_"+tag] -= charge[tag]
    return {tag: Q(v, GRID) for tag, v in terms.items() if v}


def rows(n):
    """Compare both ends within a cell and across each matched template pair."""
    assert n in (8, 9, 10)
    graph = mat.indices(n)
    order = {k: i for i, k in enumerate(mat.ex.template_list())}

    def entries(k):
        return {mat.name(order[k], *t): mat.entry(n, k, t) for t in graph[k]}

    for k in graph:
        r = mat.reverse(k)
        assert r in graph and mat.reverse(r) == k
        if order[k] > order[r]:
            continue
        left, right = entries(k), entries(r)
        assert left and right
        M = {i: {j: pair_floor(v, w) for j, w in right.items()} for i, v in left.items()}
        for i, v in left.items():
            yield from cell_rows(i, v[0], min(M[i].values()))
        if k != r:
            for j, w in right.items():
                yield from cell_rows(j, w[0], min(M[i][j] for i in left))
        seen = set()
        for mode, A, B in splits(left, right, M):
            for target in ("balance", "middle", "third"):
                for kind in ("tanh", "exp"):
                    L = {i: tangent(c, kind, target) for i, c in A.items()}
                    R = {j: tangent(c, kind, target) for j, c in B.items()}
                    row = tighten(M, L, R)
                    key = tuple(sorted(row.items()))
                    if key in seen or min(row.values()) >= 0:
                        continue
                    seen.add(key)
                    label = f"endpoint_price_{order[k]}_{mode}_{target}_{kind}"
                    yield "ge", label, row


def control(fixture):
    """Compare both orientations and check the generated rows in Q(sqrt(5))."""
    sample = fixture.example()
    F, _, dot, _, gram, vertices, rays, norms, _ = sample
    order = {k: i for i, k in enumerate(mat.ex.template_list())}
    graph = mat.indices(8)
    point = defaultdict(lambda: F(0))
    directed = {}
    cells = set()
    marks = mat.ex.sample_templates(gram, vertices)
    for (p, _, q, mark), (k, t, z, x, y) in zip(
            marks, mat.ex.measurement(sample, fixture), strict=True):
        assert k == mark and t in graph[k] and (p, q) not in directed
        directed[p, q] = k, t, z, x, y
        tag = mat.name(order[k], *t)
        cells.add(tag)
        point["cellz_"+tag] += z
        point["cellx_"+tag] += x
        point["celly_"+tag] += y
    assert len(directed) == 328
    for (p, q), (k, t, z, x, y) in directed.items():
        r, u, w, a, b = directed[q, p]
        assert mat.reverse(k) == r and (z, x, y) == (w, b, a)
        M = pair_floor(mat.entry(8, k, t), mat.entry(8, r, u))
        product = dot(rays[p], rays[q])
        assert (product*product - norms[p]*norms[q]*M).sign() >= 0
    labels = set()
    active = nnz = single = active_single = 0
    for kind, label, row in rows(8):
        assert kind == "ge" and label not in labels and row and all(row.values())
        labels.add(label)
        nnz += len(row)
        used = [x for x in row if x in point]
        active += bool(used)
        if label.startswith("endpoint_cell_"):
            single += 1
            active_single += bool(used)
        assert sum((point[x]*row[x] for x in used), F(0)).sign() >= 0, label
    assert single >= 2*sum(map(len, graph.values()))
    assert active > active_single >= 2*len(cells)
    return dict(oriented_edges=len(directed), edges=len(directed)//2,
                active_cells=len(cells), rows=len(labels), active_rows=active, nonzeros=nnz,
                single_cell_rows=single, active_single_cell_rows=active_single)
