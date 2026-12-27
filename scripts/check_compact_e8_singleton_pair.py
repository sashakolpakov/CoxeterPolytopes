"""Verify constants and price both E8 singleton pair comparisons at a registered LP optimum."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


MODELS = ("edgeDominance1lp", "endpointScalarGram1lp")


def rational_checks(pair):
    cap = pair.W_CAP
    ratio = (1-cap**2)/(1+cap**2)
    assert ratio == Q(2059, 2941)
    for weight, slope in pair.PAIR_BOUNDS.values():
        assert 0 <= weight <= 1
        assert slope**2 <= 1/pair.R
        assert slope**2 <= (1+weight*ratio)**2/(2*pair.R)
        assert slope/(2*pair.R) > pair.W_FLOOR/pair.R**2
    for half_time in (pair.W_FLOOR, Q(1, 5), cap):
        c = (1+half_time**2)/(1-half_time**2)
        s = 2*half_time/(1-half_time**2)
        # Coefficients of p and n on each side of n+n'=w(p+p').
        assert (s, 1-c) == (half_time*(1+c), -half_time*s)
        assert s/c-half_time >= ratio*half_time
    return ratio


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser()
    parser.add_argument("--model", choices=MODELS, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    from research.global_formulation import compact_e8_singleton_pair as pair

    folder = ROOT / "results/compact_distance_20261223/n9" / args.model
    source = ROOT / "research/global_formulation"
    result_path = folder / "soplex/result.json"
    audit_path = folder / "soplex/original_check.json"
    registration_path = folder / "registration/result.json"
    audit = json.loads(audit_path.read_text())
    model_hash = gate.file_digest(folder / "model.json")
    gate.check_registered_input(model_hash, registration_path)
    assert model_hash == audit["preflight"]["frozen_input_sha256"]
    assert gate.file_digest(folder / "objective.json") == audit["objective_hash"]
    assert audit["exact"]["exact_optimum_verified"]
    raw = json.loads(result_path.read_text())["primal"]["values"]
    point = {key: Q(value) for key, value in raw.items()}
    point_hash = conic.digest_bytes(conic.canonical(point))
    assert point_hash == audit["point_sha256"]
    objective = {k: Q(v) for k, v in json.loads((folder / "objective.json").read_text()).items()}
    assert objective == {"": Q(1), **{k: Q(-1) for k in point if k.startswith("E_")}}
    deficit = conic.value(objective, point)
    assert deficit == Q(audit["exact"]["lower_bound"]) == Q(audit["exact"]["upper_bound"])
    ratio = rational_checks(pair)
    rows = pair.scalar_rows(objective)
    slacks = {name: conic.value(row, point) for name, row in rows.items()}
    paths = [Path(__file__).resolve(), Path(pair.__file__), source/"compact_e8_singleton_pair.md",
             source/"compact_diameter_reciprocal.md", source/"compact_e8_opening_rows.md",
             source/"compact_half_edge_support.md", source/"compact_e8_bounded_star.md",
             folder/"objective.json", registration_path, result_path, audit_path]
    receipt = dict(status="EXACT_E8_SINGLETON_PAIR_SCALAR_ROWS_PRICED", model=args.model,
                   model_sha256=model_hash, point_sha256=point_hash, objective=deficit,
                   source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in paths},
                   support=dict(reciprocal_diameter_cap=pair.R, singleton_floor=pair.W_FLOOR,
                                singleton_cap=pair.W_CAP, small_cross_sum_gap_ratio=ratio),
                   pair_bounds=pair.PAIR_BOUNDS, rows=rows, slacks=slacks,
                   negative_rows=[k for k,v in slacks.items() if v<0],
                   coordinates={k:point[k] for k in ("W_A1_0","X_A1_0","N_A1","N_D9",
                                                     "E_A1","E_E8","E_D9")},
                   accepted_bounds_changed=False)
    conic.write_json(args.out, receipt)
    print(receipt["status"], args.model, slacks, flush=True)


if __name__ == "__main__":
    main()
