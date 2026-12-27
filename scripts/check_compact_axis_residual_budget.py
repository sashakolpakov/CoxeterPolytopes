"""Price all marked E8 and D9 axis residual budgets in exact, source-bound SDP points."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read


NINE = ROOT/"results/compact_distance_20261223/n9"
PURE = NINE/"conditionalBox1sdp/pureE8Section1"
MIXED = NINE/"sharedWallProjection1sdp/angleRepair1"
OUTPUT = ROOT/"results/compact_axis_residual_budget_20261226.json"
NOTE = ROOT/"research/global_formulation/compact_axis_residual_budget.md"


def verified_point(directory, gate):
    folder = directory.resolve()
    model = folder.parent
    assert model.parent == NINE
    modelpath,certpath,pointpath = model/"model.json",folder/"result.json",folder/"original_point.exact.json"
    registration = model/"registration/result.json"
    cert,registered = read(certpath),read(model/"result.json")
    digest = gate.file_digest(modelpath)
    gate.check_registered_input(digest,registration)
    assert cert["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE"
    assert cert["original_cones"] == registered["cones"] == sum(cert["checks"].values())
    assert cert["original_equations"] == registered["equations"]
    assert cert["original_point_sha256"] == gate.file_digest(pointpath)
    assert cert["verified_preflight"]["frozen_input_sha256"] == registered["model_sha256"] == digest
    preflight = model/"ready1/solver_ready.json"
    assert cert["verified_preflight"]["preflight_sha256"] == gate.file_digest(preflight)
    assert read(preflight)["status"] == "SOLVER_READY"
    point = {k:Q(v) for k,v in read(pointpath).items()}
    assert len(point) == registered["variables"]
    return point,cert,[modelpath,model/"result.json",registration,certpath,pointpath,preflight]


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--point-dir",type=Path,action="append",help="Use one or more exact n9 child point directories")
    parser.add_argument("--out",type=Path,default=OUTPUT)
    args = parser.parse_args()
    out = args.out.resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    from research.global_formulation import compact_axis_residual_budget as budget,conic,solver_gate as gate
    import check_compact_wall_example as fixture

    inputs = [Path(__file__).resolve(),Path(budget.__file__),NOTE,Path(fixture.__file__),
              ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
              ROOT/"data/known_examples/bugaenko_compact_h8.json"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in
                  ("compact_terminal_distances.md","compact_transverse.py","compact_e8_opening_rows.md",
                   "compact_distances.py","data.py","compact_angular_model.py","compact_basis.py","conic.py","solver_gate.py"))
    rows,inventory,prices = {},{},{}
    for name,row,info in budget.row_data():
        assert name not in rows
        rows[name] = row
        inventory[name] = info
    assert len(rows)==17
    controls = budget.rational_controls()
    controls["actual_h8"] = budget.h8_control(fixture)
    for folder in args.point_dir or (PURE,MIXED):
        point,cert,paths = verified_point(folder,gate)
        inputs.extend(paths)
        key = str(folder.resolve().relative_to(NINE))
        assert key not in prices and all(set(row)<=point.keys() for row in rows.values())
        observed = {name:conic.value(row,point) for name,row in rows.items()}
        negative = {k:v for k,v in observed.items() if v<0}
        prices[key] = dict(original_model_sha256=cert["verified_preflight"]["frozen_input_sha256"],
                           point_sha256=cert["original_point_sha256"],E8_mass=point["N_E8"],D9_mass=point["N_D9"],
                           rows=observed,negative=negative)
        print(key,len(negative),"violations",[(k,str(v)) for k,v in negative.items()],flush=True)
    receipt = dict(status="EXACT_ALL_AXIS_RESIDUAL_BUDGET_PRICES",rows=rows,retained_contacts=inventory,
                   source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in set(inputs)},
                   prices=prices,controls=controls,accepted_bounds_changed=False)
    conic.write_json(out,receipt)


if __name__=="__main__":
    main()
