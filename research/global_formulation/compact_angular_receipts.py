"""Expected scope of the inherited angular lift receipts."""
from pathlib import Path
import re

EXPECTED={
    "agaffine": "SINGLE_WALL_SUBSETS_CHECKED",
    "agalign": "TWO_SIDED_ALIGNMENT_CHECKED",
    "agbran": "RETAINING_COMPONENTS_CHECKED",
    "agcarry": "GROUP_CONTINUATION_CHECKED",
    "agcircuit": "POSITION_MATRICES_MEASURED",
    "agcommon": "COMMON_BRANCHES_CHECKED",
    "agconjugates": "CONJUGATE_MEETING_TESTS_CHECKED",
    "agframe": "REPRESENTED_POSITIONS_MEASURED",
    "aggale": "OMISSION_GRAPH_MEASURED",
    "aglambert": "LAMBERT_SUPPORT_CHECKED",
    "agleg": "WALL_LEG_TRANSFER_CHECKED",
    "agmark": "LABELLED_INCIDENCE_CONTROLS_PASSED",
    "agprism": "PERPENDICULAR_RETURNS_CHECKED",
    "agrect": "LAMBERT_RECTANGLES_CHECKED",
    "agreturns": "SIMPLEX_RETURNS_CHECKED",
    "agreversal": "BOTH_CONTACT_COLUMNS_CHECKED",
    "agsec2idx": "PERPENDICULAR_PAIRS_CHECKED",
    "agsect": "TWO_SIDED_SECTIONS_CHECKED",
    "agshared": "SHARED_COMPONENT_PAIRS_CHECKED",
    "agslope": "COMMON_SLOPE_MEASURED",
    "agslots": "LOCAL_SLOT_PRICES_CHECKED",
    "agstrip": "SINGLETON_EDGE_INTERVALS_CHECKED",
    "agtwo": "TWO_WALL_SCHUR_CHECKED",
    "angctrl": "ANGULAR_LOCAL_LIFT_PASSED",
    "arcctrl": "PERSPECTIVE_MEASUREMENTS_PASSED",
    "balctrl": "ANGULAR_BALANCE_MEASUREMENTS_PASSED",
    "classctrl": "WALL_HEIGHT_CLASSES_MEASUREMENTS_PASSED",
    "cnctrl": "CENSUS_MEASUREMENTS_PASSED",
    "crsctrl": "ANGULAR_CROSSING_MEASUREMENTS_PASSED",
    "dirctrl": "DIRECTION_MEASUREMENTS_PASSED",
    "dscount": "HEIGHT_WALK_IDENTITIES_VERIFIED",
    "feecontrol": "ANGULAR_PAYMENT_MEASUREMENTS_PASSED",
    "grpctrl": "GROUP_MEASUREMENTS_PASSED",
    "hlctrl": "PAIRED_MEASUREMENTS_PASSED",
    "imctrl": "IMAGE_MEASUREMENTS_PASSED",
    "matctrl": "MATCHING_MEASUREMENTS_PASSED",
    "mixctrl": "JOINT_FIRST_MEASUREMENTS_PASSED",
    "mrgctrl": "ANGULAR_PROFILE_MEASUREMENTS_PASSED",
    "netctrl": "GROUP_NETWORK_MEASUREMENTS_PASSED",
    "pathctrl": "SHARED_PATHS_MEASUREMENTS_PASSED",
    "polarctrl": "POLAR_MEASUREMENTS_PASSED",
    "poscontrol": "ANGULAR_POSITION_MEASUREMENTS_PASSED",
    "quadctrl": "QUAD_CHARGE_MEASUREMENTS_PASSED",
    "sizecontrol": "SIZE_MEASUREMENTS_PASSED",
    "spctrl": "SPEED_MEASUREMENTS_PASSED"
}


def checked(path,record):
    name=Path(path).name
    k=re.fullmatch(r"compact_(\w*?)[0-9]+_data_20261223\.json",name)
    assert k and record["status"]==EXPECTED[k[1]],(path,record.get("status"))
    assert record.get("accepted_bounds_changed",False) is False
    return record
