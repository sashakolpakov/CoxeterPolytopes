"""Weighted contacts with a remote diameter frame, in the original moment coordinates."""

from collections import deque
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import conic
from .compact_diameter_pair import TYPES, metric
from .compact_nine_traces import trace_forms

DESCRIPTION = "research/global_formulation/compact_diameter_contacts.md"
FLOOR = Q(4, 5)


def factors(n, axis, facet, remote, inverse_row_sums):
    """Pairs of linear factors in the original parent layout (1,r,f,g,Z)."""
    assert 0 <= axis < n and 0 <= facet < n and remote in ("left", "right")
    reverse = remote == "left"
    h = 2 + (n if reverse else 0) + facet
    z = [2 + 2*n + (n*j+facet if reverse else n*facet+j) for j in range(n)]
    gap = {1: -FLOOR, **{idx: FLOOR if j == axis else Q(1) for j, idx in enumerate(z)}}
    exposure = {1: Q(1), **dict(zip(z, inverse_row_sums, strict=True))}
    yield "", {h: Q(1)}, gap
    yield "_exposure", exposure, gap
    for j, idx in enumerate(z):
        yield f"_exposure_axis_{j}", exposure, {idx: Q(1)}


def positive_sums(gram, inverse):
    b = [sum(row) for row in inverse]
    assert len(b) == len(gram) and all(x > 0 for x in b)
    assert all(sum(w*x for w, x in zip(row, b, strict=True)) == 1 for row in gram)
    return b


def forms(parent):
    names = {block["name"]: block["entries"] for block in parent["blocks"]
             if block["name"].startswith("diameter_") and block["name"].endswith("_moment")}
    rows = {}
    inverses = trace_forms()[2]
    row_sums = {k: positive_sums(metric(k), inverses[k]) for k in TYPES}
    for left, right in combinations_with_replacement(TYPES, 2):
        pair = (left + "_" + right).replace(":", "_")
        matrix = names["diameter_" + pair + "_moment"]
        assert len(matrix) == 101 and all(len(row) == 101 for row in matrix)
        for side, frame in (("right", right), ("left", left)):
            axis = {"D9": 0, "E8:1": 8}[frame]
            for i in range(9):
                label = f"diameter_contact_{pair}_remote_{side}_{i}"
                for suffix, u, v in factors(9, axis, i, side, row_sums[frame]):
                    rows[label + suffix] = conic.plus(*(conic.times(x*y, matrix[a][b])
                        for a, x in u.items() for b, y in v.items()))
    assert len(rows) == 594 and all(rows.values())
    return rows


def build(parent):
    rows = forms(parent)
    assert set(rows).isdisjoint(block["name"] for block in parent["blocks"])
    meta = deepcopy(parent["metadata"])
    assert meta["threshold"] == meta["upper_dimension"] == 9
    meta["actual_polytope_lift"] = DESCRIPTION
    meta["uniform_strengthening_level"] += 1
    blocks = [dict(name=name, entries=[[row]]) for name, row in rows.items()]
    model = conic.model(parent["variables"], parent["blocks"] + blocks, parent["equations"], meta)
    assert model["variables"] == parent["variables"] and model["equations"] == parent["equations"]
    assert model["blocks"][:-len(rows)] == parent["blocks"]
    assert model["metadata"]["moment_coordinates"] == parent["metadata"]["moment_coordinates"]
    return model, rows


def affine_forks(fixture):
    """Check the induced positive-null four-bond forks at every retained D8/E8 node."""
    F = fixture.field(2)
    root = F(0, 1)
    checks = {}
    for frame in TYPES:
        A = metric(frame)
        axis = 0 if frame == "D9" else 8
        S = [j for j in range(9) if j != axis]
        adj = {i: [j for j in S if A[i][j] == Q(-1, 2)] for i in S}
        hub, = (j for j in S if len(adj[j]) == 3)
        for start in S:
            queue = deque([[start]])
            while queue:
                path = queue.popleft()
                if path[-1] == hub:
                    break
                queue.extend(path + [j] for j in adj[path[-1]] if j not in path)
            assert path[-1] == hub
            leaves = [j for j in adj[hub] if j not in path][:2]
            assert len(leaves) == 2
            nodes = path + leaves
            positive = [F(1)] * len(path) + [F(Q(1, 2))] * 2
            outside = root/2
            for i in nodes:
                v = sum((F(A[i][j])*x for j, x in zip(nodes, positive, strict=True)), F(0))
                assert v == (outside*root/2 if i == start else F(0))
            assert outside == positive[0]*root/2
        checks[frame] = len(S)
    return checks


def controls(fixture):
    F, _, dot, walls, gram, vertices, rays, norms, _ = fixture.example()
    p, q = 32, 33
    assert norms[p] == norms[q] and norms[q].sign() > 0
    cosine = -dot(rays[p], rays[q])/norms[p]
    for j in range(len(rays)):
        for i in range(j):
            v = dot(rays[i], rays[j])
            assert (cosine*cosine*norms[i]*norms[j] - v*v).sign() >= 0
    r = F(1)/cosine
    P, T = vertices[p], vertices[q]
    n = len(P)
    assert n == len(T) == 8 and len(set(P) & set(T)) == 7
    f = [-r*dot(rays[q], walls[i]) for i in P]
    g = [-r*dot(rays[p], walls[j]) for j in T]
    z = [-r*gram[i][j]/2 for i in P for j in T]
    # f,g here are scaled by sqrt(2*norms[q]), a common positive
    # factor for every term in the row. z and r retain their exact units.
    values = [F(1), r, *f, *g, *z]
    checked = []
    for side, own, remote, hs in (("right", P, T, f), ("left", T, P, g)):
        assert all(gram[a][b].b == 0 for a in remote for b in remote)
        B = [[gram[a][b].a/2 for b in remote] for a in remote]
        b = positive_sums(B, fixture.inverse(B,Q))
        external, = set(own) - set(remote)
        opposite, = set(remote) - set(own)
        assert (-gram[external][opposite]/2 - 1).sign() > 0
        # Try the discounted coefficient at every H8 axis. This only
        # asserts these comparisons on the measured 32/33 diameter.
        for axis in range(n):
            strict = []
            positive_axis = 0
            for i, wall in enumerate(own):
                cross = [-r*gram[wall][j]/2 for j in remote]
                gap = sum((v*(FLOOR if k == axis else 1) for k, v in enumerate(cross)), F(0))-r*FLOOR
                exposure = r + sum((v*w for v, w in zip(cross, b, strict=True)), F(0))
                assert exposure.sign() == (0 if wall in remote else 1)
                direct = {"": hs[i]*gap, "_exposure": exposure*gap,
                          **{f"_exposure_axis_{j}": exposure*v for j, v in enumerate(cross)}}
                for suffix, u, v in factors(n, axis, i, side, b):
                    obs = sum((values[a]*values[k]*(s*t) for a, s in u.items() for k, t in v.items()), F(0))
                    assert obs == direct[suffix] and obs.sign() >= 0
                    if suffix in ("", "_exposure"):
                        assert obs.sign() == (0 if wall in remote else 1)
                        if obs.sign():
                            strict.append(obs.encoded())
                    else:
                        positive_axis += obs.sign() > 0
            assert len(strict) == 2 and positive_axis > 0
            checked.append(dict(remote=side, discounted_axis=axis, strict_height_scaled_value=strict[0],
                                strict_exposure_contact=strict[1], strict_axis_products=positive_axis))
    return dict(diameter_cosine=cosine.encoded(), diameter_vertices=[p,q], all_pairs=820,
                actual_rows=n*(n+2)*len(checked),
                strict_rows=sum(2+x["strict_axis_products"] for x in checked), orientations=checked,
                exact_label_four_forks=affine_forks(fixture))


def evaluate_saved_point(rows, point):
    values = {k: conic.value(row, point) for k, row in rows.items()}
    key = "diameter_contact_D9_D9_remote_right_6"
    assert point["flow_D9_mass"] == 1 and point["flow_E8_1_mass"] == 0
    h = [point[f"flow_D9_height_{j}"] for j in range(9)]
    weighted = FLOOR*h[0] + sum(h[1:])
    E = point["flow_D9_energy"]
    a = point["diameter_D9_D9_0_1"]
    A = metric("D9")
    b = positive_sums(A, trace_forms()[2]["D9"])
    H = [[point[f"flow_D9_square_{min(j,k)}_{max(j,k)}"] for k in range(9)] for j in range(9)]
    L = [[A[j][k]-H[j][k]/E for k in range(9)] for j in range(9)]
    weights = [FLOOR] + [Q(1)]*8
    d = 1-E
    for i in range(9):
        # Independent evaluation from the original completion's closed form.
        square = H[i][i]
        expected = square*weighted/E - FLOOR*a*h[i]
        rz = [a*h[i]*h[j]/E for j in range(9)]
        pz = [rz[j] + sum(b[k]*(square*H[k][j]/(E*E) + d*L[i][i]*L[k][j]/8)
                          for k in range(9)) for j in range(9)]
        pr = d + sum(x*y for x, y in zip(b, rz, strict=True))
        pgap = sum(x*y for x, y in zip(weights, pz, strict=True)) - FLOOR*pr
        for side in ("left", "right"):
            label = f"diameter_contact_D9_D9_remote_{side}_{i}"
            assert expected == values[label] and pgap == values[label+"_exposure"]
            assert all(x == values[label+f"_exposure_axis_{j}"] for j, x in enumerate(pz))
    assert values[key] < 0
    assert all(not v for k, v in values.items() if not k.startswith("diameter_contact_D9_D9_"))
    return dict(cut_label=key, exact_cut_value=values[key], all_row_values=values,
                violated=[k for k, v in values.items() if v < 0])
