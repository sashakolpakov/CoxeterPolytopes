"""Restricted projection of one diameter vector in the original endpoint moments."""
from fractions import Fraction as Q

from . import compact_axis_residual_budget as budget, compact_nine_traces as traces
from . import compact_wall_flow as flow, conic, data
from .compact_nine_strict import prefix, RADIUS


K = Q(2, 375)


def inverse(a):
    n = len(a)
    rows = [r[:] + [Q(i == j) for j in range(n)] for i, r in enumerate(a)]
    for i in range(n):
        assert rows[i][i] > 0
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [v - rows[j][i]*u for u, v in zip(rows[i], rows[j], strict=True)]
    assert all(r[j] == (i == j) for i, r in enumerate(rows) for j in range(n))
    return [r[n:] for r in rows]


def product(a, b):
    return [[sum(u*v for u, v in zip(r, c, strict=True)) for c in zip(*b)] for r in a]


def projections():
    """Use component order for Gram calculations, then map to flow coordinates."""
    metrics = traces.trace_forms()[2]
    for kind, n in budget.TYPES:
        label = kind + str(n)
        frame = "E8:1" if kind == "E" else "D9"
        slots = {i: k for k, i in dict(flow.components(frame))[label]}
        C = budget.diagram_metric(kind, n)
        graph = data.graph(kind, n)
        G = [[Q(i == j) - Q(j in graph[i], 2) for j in range(n)] for i in range(n)]
        assert all(C[i][j] == metrics[frame][slots[i]][slots[j]] for i in range(n) for j in range(n))
        if kind == "E":
            assert C[6][6] == 8 and C[5][5] == 28 and set(graph[6]) == {5}
        for i in range(n):
            if label == "D9" and i == 0:  # Identically zero in the parent.
                continue
            D = [[C[j][k] - C[j][i]*C[i][k]/C[i][i] for k in range(n)] for j in range(n)]
            J = [j for j in range(n) if j != i and D[j][j] < 4]
            if label == "D9" and i == 1:
                assert 2 in J
                J = [2]
            if label == "E8" and i == 4:
                assert 3 in J
                J = [3]
            assert J
            A = [[r[j] for j in J] for r in D]
            W = inverse([A[j] for j in J])
            P = product(product(A, W), [D[j] for j in J])
            PG = product(P, G)
            assert product(PG, P) == P and product(PG, A) == A
            assert all(P[j][i] == 0 for j in range(n))
            conic.psd_pivots(P)
            conic.psd_pivots([[C[j][k]-P[j][k] for k in range(n)] for j in range(n)])
            def square(a, b):
                return prefix(frame) + f"square_{min(a,b)}_{max(a,b)}"
            form = {square(slots[j], slots[k]): (1 if j == k else 2)*P[j][k]
                    for j in range(n) for k in range(j, n) if P[j][k]}
            if kind == "E":
                form[square(8, 8)] = Q(1)
            tag = f"{label}_{i}"
            z = {"centre_transverse_" + tag: Q(1)}
            v = {f"normal_product_{tag}_{i}": Q(1)}
            # A test at every permissible retained column including its sign.
            for j in J:
                f = [Q(k == j) for k in range(n)]
                point = {square(slots[a], slots[b]): f[a]*f[b] for a in range(n) for b in range(a,n)}
                point[square(8, 8)] = Q(kind == "E") if kind == "E" else f[8]**2
                length = D[j][j] + int(kind == "E")
                assert conic.value(form, point) == length
                conic.psd_pivots([[length, length], [length, length]])
            yield dict(name="projected_residual_" + tag, entries=[[form,z],[z,v]]), J


def build(variables, fixture):
    B = [f"law_D9_1_3_left_{j}_0" for j in range(5)]
    v, w = "normal_product_D9_1_1", "transverse_D9_1_6"
    eq = {"second_residual_square": {v: Q(1), B[0]: -Q(1), B[3]: Q(1)}}
    for j, d in ((3, 2), (7, 3), (8, 3)):
        eq[f"second_residual_axis_{j}"] = {f"transverse_D9_1_{j}": Q(d), B[2]: -Q(1)}
    rows = {
        "D9_hub": {w: Q(1), v: -Q(1)},
        "D9_next": {"normal_product_D9_1_2": -Q(1)},
        "E8_long": {"N_E8": -Q(309,500), "time_product_E8_4_4": Q(1),
                    "normal_product_E8_4_4": -Q(1), "transverse_E8_4_3": -Q(71,40)},
        "E8_middle": {"N_E8": -Q(3,4), "time_product_E8_6_6": Q(1),
                      "normal_product_E8_6_6": -Q(1), "transverse_E8_6_5": -Q(187,100)},
        "radius": {RADIUS: Q(1), "": -1/K},
    }
    for frame in ("D9", "E8:1"):
        a = prefix(frame)
        rows[a+"support"] = {a+"energy": Q(1), a+"mass": K-1}
    blocks = [dict(name="projection_"+name, entries=[[r]]) for name,r in rows.items()]
    columns = {}
    for b,J in projections():
        blocks.append(b)
        columns[b["name"]] = J
    assert len(columns) == 16
    allowed = set(variables) | {""}
    assert all(r.keys() <= allowed for r in eq.values())
    assert all(f.keys() <= allowed for b in blocks for row in b["entries"] for f in row)
    # Exact directed bounds for both branches of the long tip and the middle tip.
    assert Q("2.236")**2 < 5 and (3-Q("2.236"))/2 == Q(191,500)
    assert Q("1.4142")**2 < 2 and 3-2*Q("1.4142") == Q(".1716")
    assert Q("1.733")**2 > 3 and 4*Q(".1716")**2 + Q(71,80)*Q("1.733")*Q(".1716") < Q(191,500)
    assert Q("1.87")**2 < Q(7,2) and Q(1,4)**2 < Q(1,14) and Q(7,12)**2 < Q(25,56)
    # On a tilted second edge the axial height h and h^2 have known marginals.
    for h in (Q(0), Q(1,7), Q(1,4)):
        x = dict.fromkeys(variables, Q(0))
        x[B[0]],x[B[2]],x[B[3]],x[v] = Q(bool(h)),h,Q(bool(h))-h*h,h*h
        x[w] = Q(3,8)*h  # lower enclosure of h/sqrt(7)
        assert Q(3,8)**2 < Q(1,7)
        x["transverse_D9_1_3"] = h/2
        x["transverse_D9_1_7"] = x["transverse_D9_1_8"] = h/3
        assert all(conic.value(row,x) == 0 for row in eq.values())
        assert conic.value(rows["D9_hub"],x) >= 0
    for mass in (Q(0), Q(1,2), Q(1)):
        for deficit in (Q(1,1000), K):
            x = {RADIUS: 1/deficit}
            for tag,m in (("D9",mass), ("E8_1",1-mass)):
                p = f"flow_{tag}_"
                x[p+"mass"], x[p+"energy"] = m, m*(1-deficit)
                assert conic.value(rows[p+"support"],x) == m*(K-deficit)
            assert conic.value(rows["radius"],x) >= 0
    return eq, blocks, dict(allowed_columns=columns, projected_columns_tested=sum(map(len,columns.values())),
                             h8_normalization=budget.h8_control(fixture))
