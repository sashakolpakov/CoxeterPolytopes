"""Find a rational vertex incident to surplus verified facets of a type cone."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix, ilcm

from solve_compact_distance_lp import ROOT, inherited_lock


def run(data):
    rows = Matrix([c[3:] for c in data["circuit_forms"]])
    exposed = [int(i) for i in data["irredundancy_witnesses"]]
    for i in exposed:
        signed = rows * Matrix(data["irredundancy_witnesses"][str(i)])
        assert signed[i] < 0 and all(x > 0 for j, x in enumerate(signed) if i != j)
    numeric = np.asarray(rows, dtype=float)
    numeric /= np.linalg.norm(numeric, axis=1)[:,None]
    section = numeric.sum(axis=0)
    rng = np.random.default_rng(5281)
    for trial in range(120):
        sol = linprog(rng.normal(size=10), A_ub=-numeric, b_ub=np.zeros(len(numeric)),
                      A_eq=[section], b_eq=[1], bounds=[(None,None)]*10, method="highs")
        if not sol.success:
            continue
        active = [i for i,y in enumerate(numeric @ sol.x) if abs(y) < 1e-8]
        if len(set(active) & set(exposed)) < 10:
            continue
        equations = rows.extract(active,range(10))
        kernel = equations.nullspace()
        if len(kernel) != 1:
            continue
        vector = kernel[0]
        vector *= ilcm(*(a.q for a in vector))
        if any(x < 0 for x in rows * vector):
            vector *= -1
        values = rows * vector
        if any(x < 0 for x in values):
            continue
        incidence = [i for i in exposed if values[i] == 0]
        if len(incidence) > 9 and rows.extract(incidence,range(10)).rank() == 9:
            return dict(nonsimple_vertex=True, support_vector=[int(x) for x in vector],
                        incident_verified_facets=incidence, independent_equations=9, trial=trial)
    return dict(nonsimple_vertex=None, sampled_objectives=120)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    inherited_lock()
    if not __debug__ or args.out.exists() or not args.out.resolve().is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    result = run(json.loads(args.input.read_text()))
    args.out.write_text(json.dumps(result,indent=2) + "\n")
    print(json.dumps(result))
