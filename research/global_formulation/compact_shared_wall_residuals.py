"""Rational lower matrix bounds on the two possible D9 shared-wall atoms."""

from fractions import Fraction as Q
from pathlib import Path
import sys

from flint import arb, ctx

from . import conic

ROOT = Path(__file__).resolve().parents[2]
A4 = "shared_wall_D9_6_label4_mass"
A5 = "shared_wall_D9_6_label5_mass"
NOTE = "research/global_formulation/compact_shared_wall_residuals.md"


def lower_matrix(matrix, ball):
    """Certify L <= M for the whole interval matrix by diagonal dominance."""
    n = len(matrix)
    grid = 10**16
    center = [[Q(0) for _ in range(n)] for _ in range(n)]
    radii = [Q(0) for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            # A floating-point midpoint proposes the rational center only.
            c = Q(round(float(matrix[i][j]) * grid), grid)
            rad = Q(1, grid)
            while not all(abs(z - ball(c)) <= ball(rad) for z in (matrix[i][j], matrix[j][i])):
                rad *= 2
            center[i][j] = center[j][i] = c
            radii[i] += rad
            if i != j:
                radii[j] += rad
    for i in range(n):
        center[i][i] -= radii[i]
    return center, max(radii)


def build(parent):
    sys.path.insert(0, str(ROOT / "scripts"))
    from check_compact_shared_wall_laws import MASS, atom, ball, evaluate, selectors

    assert not {A4, A5}.intersection(parent["variables"]) and MASS in parent["variables"]
    selectors_by_name = selectors()
    assert len(selectors_by_name) == 33
    original = {b["name"]: b for b in parent["blocks"] if b["name"] in selectors_by_name}
    assert original.keys() == selectors_by_name.keys()
    blocks = [dict(name="nonnegative_" + k, entries=[[{k: Q(1)}]]) for k in (A4, A5)]
    errors = {}
    precision = ctx.prec
    try:
        ctx.prec = 256
        atoms = [atom(m) for m in (4, 5)]
        for name, indices in selectors_by_name.items():
            B = original[name]["entries"]
            sub = [[B[i][j] for j in indices] for i in indices]
            assert all(sub[i][j] == sub[j][i] for i in range(len(sub)) for j in range(i))
            bounds = [lower_matrix(evaluate(sub, x, True), ball) for x in atoms]
            entries = []
            for i, row in enumerate(sub):
                entries.append([
                    {k: v for k, v in {**f, A4: -bounds[0][0][i][j], A5: -bounds[1][0][i][j]}.items() if v}
                    for j, f in enumerate(row)
                ])
            blocks.append(dict(name="shared_wall_residual_" + name, entries=entries))
            errors[name] = [e for _, e in bounds]
    finally:
        ctx.prec = precision
    equations = dict(shared_wall_D9_6_complete_allocation={A4: Q(1), A5: Q(1), MASS: Q(-1)})
    return [A4, A5], blocks, equations, dict(
        residual_matrices=len(errors), atom_matrix_bounds=2*len(errors), precision_bits=256,
        largest_row_sum_enclosure_by_block=errors,
    )
