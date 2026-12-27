"""Independently check a frozen strict point and its component-trace obstructions."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

PARENT = ROOT/"results/compact_distance_20261223/n9/strict1sdp"
POINT = PARENT/"repair2/original_feasible_point.exact.json"
RESULT = PARENT/"repair2/result.json"


def read(p):
    return json.loads(p.read_text())


def audit(model, path, expected, trace, feasibility, conic):
    point = {k:Q(v) for k,v in read(path).items()}
    if set(point)!=set(model["variables"]):
        raise ValueError("The original point does not match the registered coordinates")
    def eval_row(row):
        return sum((v*(point[k] if k else Q(1)) for k,v in row.items()),Q(0))
    if any(eval_row(row) for row in model["equations"]):
        raise ValueError("The point fails an original equality")
    canonical = conic.digest_bytes(conic.canonical(point))
    assert expected["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and canonical==expected["point_sha256"]
    positive_ranks = Counter()
    scalar = 0
    centres = {}
    for b in model["blocks"]:
        matrix = [[eval_row(q) for q in row] for row in b["entries"]]
        rank = feasibility.bareiss_psd(matrix)
        if len(matrix)==1:
            scalar += 1
        else:
            positive_ranks[len(matrix),rank] += 1
        if b["name"] in ("flow_D9_centre","flow_E8_1_centre"):
            mass = matrix[0][0]
            numerator = mass*matrix[1][1]-matrix[0][1]**2
            assert mass>0 and numerator>=0
            centres[b["name"]] = dict(rank=rank,mass=mass,axis_zero_variance_numerator=numerator)
    assert scalar+sum(positive_ranks.values())==expected["original_cones"]==len(model["blocks"])
    assert len(model["equations"])==expected["original_equations"]
    assert len(centres)==2 and all(s["rank"]>1 for s in centres.values())
    component,frame,_ = trace.trace_forms()
    residuals = {name:eval_row(row) for name,row in trace.identities().items()}
    def component_rows():
        return {k:dict(parent=point["E_"+k],trace=eval_row(row)) for k,row in component.items()}
    def frame_rows():
        return {k:dict(parent=point["flow_"+k.replace(":","_")+"_energy"],trace=eval_row(row))
                for k,row in frame.items()}
    bridge = dict(D9=point["E_D9"]-point["flow_D9_energy"],
                  A1=point["E_A1"]-point["flow_E8_1_square_8_8"])
    assert bridge["D9"] and bridge["A1"] and any(residuals.values())
    masses = [x["mass"] for x in centres.values()]
    assert sum(masses)==1 and all(0 < x < 1 for x in masses)
    energy = sum(point[k] for k in point if k.startswith("E_"))
    assert energy == Q(expected["energy"]) and energy<1
    return dict(status="INDEPENDENT_ORIGINAL_FEASIBILITY_VERIFIED",point_sha256=canonical,energy=energy,
                variables=len(point),original_equations=len(model["equations"]),original_cones=len(model["blocks"]),
                scalar_blocks=scalar,PSD_blocks_by_order_and_rank={str(k):v for k,v in sorted(positive_ranks.items())},
                method="Symmetric-pivoted integer fraction-free Bareiss on every original evaluated block",
                surviving_centre_blocks=centres,component_energies=component_rows(),frame_energies=frame_rows(),
                strict_radius_determinant=(1-energy)*point["strict_cosh_squared_radius"]-1,
                linear_trace_residuals=residuals,component_bridge_residuals=bridge,
                actual_marked_vertex_realization=False,accepted_bounds_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    p=ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    args=p.parse_args()
    output=args.output.resolve()
    if not output.is_relative_to(ROOT/"results") or output.exists():
        raise ValueError("Use a fresh results file")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_nine_traces as trace,conic,feasibility,solver_gate
    paths=[Path(__file__),POINT,RESULT,PARENT/"model.json",Path(trace.__file__),Path(feasibility.__file__),
           Path(conic.__file__),ROOT/trace.DESCRIPTION]
    def bound():
        model_sha=solver_gate.file_digest(PARENT/"model.json")
        gate=solver_gate.verify_native(PARENT/"unitready/input.dat-s",PARENT/"unitready/solver_ready.json")
        assert gate["frozen_input_sha256"]==model_sha
        r=solver_gate.check_registered_input(model_sha,PARENT/"registration/result.json")
        return dict(files={str(p.relative_to(ROOT)):solver_gate.file_digest(p) for p in paths},
                    registration_sha256=r["registration_sha256"],preflight=gate)
    first=bound()
    answer=audit(conic.read_model(PARENT/"model.json"),POINT,read(RESULT),trace,feasibility,conic)
    assert first==bound()
    conic.write_json(output,{**answer,"source_bindings":first})
    print(answer["status"],answer["energy"],answer["linear_trace_residuals"],flush=True)


if __name__=="__main__":
    main()
