"""Linear consequences of the four singleton walls at two E8+A1 diameter ends."""
from fractions import Fraction as Q

from . import conic


R = Q(1, 11)
W_FLOOR = Q(1, 52)
W_CAP = Q(21, 50)
PAIR_BOUNDS = {
    "time": (Q(0), Q(234, 100)),
    "gap": (Q(3, 5), Q(331, 100)),
}


def scalar_rows(objective):
    """Return four rational necessary rows in the scalar diameter LP coordinates."""
    deficit = {key: Q(value) for key, value in objective.items()}
    if deficit.get("") != 1 or not all(
            key.startswith("E_") and value == -1 for key, value in deficit.items() if key):
        raise ValueError("Expected one minus the summed endpoint energies")
    e_deficit = conic.form(N_A1=1, E_A1=-1, E_E8=-1)
    d_deficit = conic.form(N_D9=1, E_D9=-1)
    mixed_floor = W_FLOOR / R**2
    rows = {}
    for label, (gap_weight, slope) in PAIR_BOUNDS.items():
        observation = conic.form(W_A1_0=1-gap_weight, X_A1_0=gap_weight)
        # Convert the pair integrals into endpoint marginals.
        rows[f"e8_singleton_pair_{label}_global"] = conic.times(12100, conic.plus(
            conic.times(2*R, observation), conic.times(-slope, deficit),
            conic.form(N_D9=2*slope*R**2)))
        endpoint_slope = slope/(2*R)
        rows[f"e8_singleton_pair_{label}_typed"] = conic.plus(
            observation, conic.times(-endpoint_slope, e_deficit),
            conic.times(endpoint_slope-mixed_floor, d_deficit))
    return rows
