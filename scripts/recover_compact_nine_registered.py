"""Run the verified strict H9 rational-repair method on another registered H9 model."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

import recover_compact_nine_direct as repair
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--model",required=True,type=Path)
    parser.add_argument("--ready",required=True,type=Path)
    parser.add_argument("--run",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--rounds",type=int,default=4)
    args = parser.parse_args()
    folder = (ROOT/args.model).resolve()
    assert folder.parent == ROOT/"results/compact_distance_20261223/n9"

    def location(arg):
        path = (folder/arg if len(arg.parts)==1 else ROOT/arg).resolve()
        if path.parent != folder:
            raise ValueError("The ready, run and output directories must belong to the registered model")
        return path

    ready,run,out = map(location,(args.ready,args.run,args.output))
    if out.exists() or not 0 <= args.rounds <= 8:
        raise ValueError("Use a fresh output and zero through eight correction rounds")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    original = folder/"model.json"
    registration = folder/"registration/result.json"
    bindings = [Path(__file__),Path(repair.__file__),Path(conic.__file__),Path(gate.__file__),original,
                registration,ready/"result.json",ready/"solver_ready.json",run/"result.json"]
    def bind():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in bindings}
    pins = bind()
    original_hash = gate.file_digest(original)
    gate.check_registered_input(original_hash,registration)
    native = gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    assert native["frozen_input_sha256"] == original_hash
    model = conic.read_model(original)
    contract = gate.scientific_contract(model)
    assert contract["threshold"] == contract["upper_dimension"] == 9
    assert {"flow_D9_mass","flow_E8_1_mass","strict_cosh_squared_radius"} <= set(model["variables"])
    del model
    # The retained recovery driver uses this directory for all of its source,
    # native, affine-substitution and output bindings. Its source stays frozen.
    saved_folder, saved_argv = repair.FOLDER, sys.argv
    try:
        repair.FOLDER = folder
        sys.argv = [repair.__file__,"--ready",str(ready),"--run",str(run),
                    "--output",str(out),"--rounds",str(args.rounds)]
        repair.main()
    finally:
        repair.FOLDER, sys.argv = saved_folder,saved_argv
    receipt = repair.read(out/"result.json")
    assert receipt["source_bindings"][str(original.relative_to(ROOT))] == original_hash
    assert bind() == pins
    trace = dict(status=receipt["status"],source_bindings=pins,
                 retained_recovery_receipt_sha256=gate.file_digest(out/"result.json"),
                 changed_global_bounds=False)
    if receipt["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE":
        model = conic.read_model(original)
        point = {k:Q(x) for k,x in repair.read(out/"original_feasible_point.exact.json").items()}
        check = conic.check_point(model,point)
        assert conic.plain(check) == repair.read(out/"exact_original_check.json")
        assert check["candidate_sha256"] == receipt["point_sha256"]
        trace.update(point_sha256=check["candidate_sha256"],original_equations=check["equalities_checked"],
                     original_cones=len(check["blocks"]))
    conic.write_json(out/"registered_model_recovery.json",trace)


if __name__=="__main__":
    main()
