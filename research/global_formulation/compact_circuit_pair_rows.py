"""Eleven scalar inequalities in the original compact dimension-nine coordinates."""
from fractions import Fraction as Q

from . import compact_axis_residual_budget as budget, conic


NOTE = "research/global_formulation/compact_circuit_pair_rows.md"
KAPPA = Q(2, 375)
ETA = Q(10000, 1212201)
RADIUS = "strict_cosh_squared_radius"


def _axis_rows():
    result = {}
    for name, original, _ in budget.row_data():
        if budget.SINGLETON_SQUARE not in original:
            continue
        i = name.rsplit("_", 1)[1]
        form = original.copy()
        assert form[budget.SINGLETON_SQUARE] == 1
        del form[budget.SINGLETON_SQUARE]
        form[f"centre_transverse_E8_{i}"] = Q(2)
        result[f"singleton_{i}"] = form
    assert set(result) == {f"singleton_{i}" for i in range(8)}
    result["long"] = {"normal_product_E8_4_4": Q(-1),
                      "centre_transverse_E8_4": Q(2), "transverse_E8_4_3": Q(3, 5)}
    return result


def rows(variables):
    """Return nonnegative affine forms. The empty key is the constant."""
    names = set(variables)
    energies = sorted(k for k in names if k.startswith("E_"))
    assert {"E_A1", "E_D9", "E_E8"} <= set(energies)
    assert 0 < KAPPA < ETA
    result = _axis_rows()
    result["deficit"] = {"": KAPPA - 1, "N_D9": ETA - KAPPA,
                         **dict.fromkeys(energies, Q(1))}
    result["radius"] = {"": -1 / KAPPA, "N_D9": 1 / KAPPA - 1 / ETA, RADIUS: Q(1)}
    assert len(result) == 11
    for form in result.values():
        assert form.keys() <= names | {""}
        assert all(isinstance(v, Q) and v for v in form.values())
    return result


def _axis_controls(forms):
    """Use rational lower bounds for nonnegative terms that involve roots."""
    C = budget.diagram_metric("E", 8)
    assert Q(3, 5)**2 > 12 * Q(5, 29)**2
    checks = []
    for i in range(8):
        D = [[C[j][k] - C[j][i]*C[i][k]/C[i][i] for k in range(8)] for j in range(8)]
        columns = [j for j in range(8) if j != i and D[j][j] < 4]
        row = forms[f"singleton_{i}"]
        normal = f"normal_product_E8_{i}_{i}"
        centre = f"centre_transverse_E8_{i}"
        assert set(row) == {normal, centre} | {f"transverse_E8_{i}_{j}" for j in columns}
        assert row[normal] == -1 and row[centre] == 2
        for active in [None, *columns]:
            beta = [Q(0)] * 8
            beta[i] = Q(3, 2)
            if active is not None:
                beta[active] = Q(1, 2)
            slope = sum(c*b for c, b in zip(C[i], beta))
            ell2 = C[i][i] / slope**2
            u = [sum(c*b for c, b in zip(r, beta)) for r in D]
            B = sum(b*z for b, z in zip(beta, u))
            assert 0 <= B < 1 and min(u) >= 0
            point = {}
            for j in columns:
                name = f"transverse_E8_{i}_{j}"
                # R_i.U_j = ell*u_j/sqrt(C_jj). Divide its exact ratio to
                # the dual cosine by the upward-rounded reciprocal cosine.
                ratio = C[i][i]*u[j] / (slope*C[i][j])
                point[name] = ratio / row[name]
                assert point[name] >= 0 and point[name]**2*C[j][j] <= ell2*u[j]**2
            for b in (Q(0), Q(1, 2)):
                if B + b*b >= 1:
                    continue
                t2 = 1 - (1-B-b*b)*ell2
                d2 = ell2*b*b
                s2 = d2/t2 if b else ell2/(4*t2+ell2)
                assert 0 < t2 < 1 and 0 < s2 < 1 and d2 <= s2*t2
                point[normal] = B*ell2 + d2
                point[centre] = d2 / 2
                slack = conic.value(row, point)
                assert slack >= 0
                check = dict(axis=i, retained=active, singleton=b, residual=point[normal],
                             centre_lower=point[centre], slack_lower=slack)
                if i == 4:
                    check["long_lower"] = conic.value(forms["long"], point)
                    assert check["long_lower"] >= 0
                checks.append(check)
    assert {r["axis"] for r in checks if r["singleton"]} == set(range(8))
    assert any(r["axis"] == 4 and r["retained"] == 3 and r["long_lower"] > 0 for r in checks)
    return checks


def _pair_controls(forms):
    """Check the endpoint average, the two thresholds and a mixture of pairs."""
    pair_rows = {name: forms[name] for name in ("deficit", "radius")}
    points = {}
    slacks = {}
    for ends in ("EE", "ED", "DE", "DD"):
        m = Q(ends.count("D"), 2)
        cap = ETA if ends == "DD" else KAPPA
        for factor in (Q(1), Q(1, 2)):
            deficit = cap*factor
            energy = 1 - deficit
            point = {"N_D9": m, RADIUS: 1/deficit, "E_D9": m*energy,
                     "E_E8": (1-m)*energy*Q(15, 16), "E_A1": (1-m)*energy/16}
            observed = {name: conic.value(row, point) for name, row in pair_rows.items()}
            extra = m - int(ends == "DD")
            assert observed["deficit"] == cap-deficit + extra*(ETA-KAPPA)
            assert observed["radius"] == 1/deficit-1/cap + extra*(1/KAPPA-1/ETA)
            assert min(observed.values()) >= 0
            tag = ends + ("_boundary" if factor == 1 else "_interior")
            points[tag], slacks[tag] = point, observed
    mean = {k: sum(p[k] for p in points.values()) / len(points) for k in point}
    mixture = {name: conic.value(row, mean) for name, row in pair_rows.items()}
    assert all(v == sum(s[k] for s in slacks.values()) / len(slacks) for k, v in mixture.items())
    return dict(by_pair=slacks, mean_slacks=mixture)


def controls(fixture=None):
    """Exact local regressions, serializable by conic.write_json."""
    names = {"N_D9", RADIUS, "E_A1", "E_E8", "E_D9"}
    for form in _axis_rows().values():
        names.update(form)
    forms = rows(names)
    result = dict(axes=_axis_controls(forms), pairs=_pair_controls(forms))
    if fixture is not None:
        actual = budget.h8_control(fixture)
        longs = [r for r in actual if r["axis"] == 4]
        assert len(longs) >= 2
        assert all(r["residual_square"] == ["0", "0"] for r in longs)
        result["actual_h8"] = actual
    return result
