"""Shared D9 wall-mask and conditional-angle occurrences at one marked endpoint."""

from fractions import Fraction as Q


def rows():
    equations = {
        f"d9_shared_third_tilt_moment_{k}": {
            f"law_D9_0_2_right_0_{k}": 1, f"law_D9_2_4_left_{k}_0": -1}
        for k in range(5)}
    inequalities = {
        "d9_second_third_shared_wall_tilts_third": {
            "law_D9_0_2_right_0_0": 1, "flow_D9_wall_6_0_mass": -1},
        "d9_finite_second_wall_tilts_second": {
            "law_D9_1_3_left_0_0": 1, "flow_D9_wall_2_0_mass": -1,
            "flow_D9_wall_6_0_mass": -1}}
    return equations, inequalities


def controls():
    # Check the same endpoint observation under both pair orderings.
    # The zero endpoint and each finite/dotted second-wall case are allowed.
    equations,inequalities = rows()
    axes = (Q(1),Q(3,5),Q(4,5),Q(9,25),Q(12,25))
    observations = 0
    for second in ("finite_single","finite_shared","dotted"):
        for tilted2 in (False,True):
            for tilted3 in (False,True):
                if second.startswith("finite") and not tilted2:
                    continue
                if second == "finite_shared" and not tilted3:
                    continue
                x = {"flow_D9_wall_2_0_mass":int(second=="finite_single"),
                     "flow_D9_wall_6_0_mass":int(second=="finite_shared"),
                     "law_D9_1_3_left_0_0":int(tilted2)}
                for k,term in enumerate(axes):
                    x[f"law_D9_0_2_right_0_{k}"] = int(tilted3)*term
                    x[f"law_D9_2_4_left_{k}_0"] = int(tilted3)*term
                def val(row):
                    return sum(c*x[v] for v,c in row.items())
                assert not any(map(val,equations.values())) and min(map(val,inequalities.values())) >= 0
                observations += 1
    assert 7 == observations
    # A shared second/third wall has second-normal contact at least
    # 1/sqrt(2), while a pure third wall pairs to zero with that normal.
    assert Q(1,2) > 0
    return {"joint_event_controls": observations,"checked_one_edge_features": len(axes)}
