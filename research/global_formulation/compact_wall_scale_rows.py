"""Scale difference bounds on the original two endpoint measures."""
from fractions import Fraction as Q

from . import compact_axis_residual_budget as budget, conic


def rows(variables):
    def axis(kind, i, c):
        return {f"wall_scale_{kind}_{i}": c, f"N_{kind}": -c,
                f"Y_{kind}_{i}": 2*c, f"normal_product_{kind}_{i}_{i}": Q(-1)}
    forms = {f"E8_{i}": axis("E8", i, Q(5, 4)) for i in range(8)}
    forms["D9_1"] = axis("D9", 1, Q(1))
    forms["long_refined"] = conic.plus(forms["E8_4"], {"transverse_E8_4_3": -Q(4, 5)})
    names = set(variables)
    assert all(form.keys() <= names for form in forms.values())
    return forms


def controls(fixture):
    names = {"transverse_E8_4_3"}
    for kind, axes in (("D9", [1]), ("E8", range(8))):
        names.add("N_" + kind)
        for i in axes:
            names.update((f"wall_scale_{kind}_{i}", f"Y_{kind}_{i}", f"normal_product_{kind}_{i}_{i}"))
    forms = rows(names)
    # With ell fixed, rounding h and R.U3 upward and |R|^2 exactly
    # gives a lower bound on the original slack. Check the two types
    # separately, then check the two orientations with equal mass.
    def sample(kind, ell, k2, k_upper, tip=Q(0)):
        assert 0 < k2 <= k_upper**2 <= 1 and ell > 0
        x = dict.fromkeys(names, Q(0))
        x["N_" + kind] = Q(1)
        for i in (range(8) if kind == "E8" else [1]):
            x[f"wall_scale_{kind}_{i}"] = ell
            x[f"Y_{kind}_{i}"] = (1-ell*k_upper)/2
            x[f"normal_product_{kind}_{i}_{i}"] = ell**2*(1-k2)
        x["transverse_E8_4_3"] = tip
        return x

    # Synthetic local vectors exercise moment units, without assuming
    # simultaneous realization of the selected lengths in a chamber.
    assert Q(7, 8)**2 > Q(3, 4)
    cases = {
        "E8_pure": sample("E8", Q(1, 2), Q(1), Q(1)),
        "E8_singleton": sample("E8", Q(1, 2), Q(3, 4), Q(7, 8)),
        "E8_tip": sample("E8", Q(2, 7), Q(1, 4), Q(1, 2), Q(1, 8)),
        "D9_pure": sample("D9", Q(1, 3), Q(1), Q(1)),
        "D9_long": sample("D9", Q(1, 3), Q(1, 2), Q(3, 4)),
        "D9_leaf": sample("D9", Q(2, 5), Q(1, 8), Q(3, 8)),
    }
    cases["mixed"] = {k: (cases["E8_tip"][k]+cases["D9_leaf"][k])/2 for k in names}
    tests = {}
    for tag, point in cases.items():
        tests[tag] = {k: conic.value(form, point) for k, form in forms.items()}
        assert min(tests[tag].values()) >= 0
        if tag.endswith("_pure"):
            assert max(tests[tag].values()) == 0
    for k in forms:
        assert tests["mixed"][k] == (tests["E8_tip"][k]+tests["D9_leaf"][k])/2
    return dict(local_slack_lower_bounds=tests, inherited_normalization_h8=budget.h8_control(fixture))
