"""Project the exact mixed point and its two pure frame proposals onto exact Gram trace identities."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from extract_compact_nine_pure import EXTRA_E8, RADIUS, STRICT, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    target,out = ((ROOT/p).resolve() for p in (args.model,args.output))
    if target.parent != STRICT.parent or out.parent != target or out.exists():
        raise ValueError("Use a retained nine-dimensional parent and a fresh recovery directory")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_nine_traces as traces, conic, solver_gate as gate

    ready = STRICT/"unitready"
    repaired = STRICT/"repair2"
    sources = [Path(__file__), ROOT/"scripts/extract_compact_nine_pure.py", Path(traces.__file__),
               Path(conic.__file__), Path(gate.__file__), ready/"solver_ready.json", ready/"equilibrated.exact.json",
               ready/"equilibrated_substitutions.exact.json", repaired/"original_feasible_point.exact.json",
               repaired/"result.json", repaired/"exact_original_check.json", STRICT/"model.json",
               STRICT/"registration/result.json", target/"model.json", target/"registration/result.json"]
    bind = lambda: {str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources}
    pins = bind()
    for parent in {STRICT,target}:
        gate.check_registered_input(gate.file_digest(parent/"model.json"),parent/"registration/result.json")
    receipt = read(repaired/"result.json")
    assert receipt["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE"
    for k,h in receipt["source_bindings"].items():
        assert gate.file_digest(ROOT/k) == h
    gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    original = conic.read_model(STRICT/"model.json")
    target_model = conic.read_model(target/"model.json")
    assert target_model["variables"] == original["variables"]
    actual_rows = dict(zip(target_model["metadata"]["equality_labels"],target_model["equations"],strict=True))
    required_rows = traces.identities()
    assert all(actual_rows[k] == row for k,row in required_rows.items())
    mixed = {k:Q(v) for k,v in read(repaired/"original_feasible_point.exact.json").items()}
    check = conic.check_point(original,mixed)
    assert conic.plain(check) == read(repaired/"exact_original_check.json")
    assert check["candidate_sha256"] == receipt["point_sha256"]
    del check
    components,frames,_ = traces.trace_forms()
    subs = {k:{j:Q(c) for j,c in row.items()} for k,row in read(ready/"equilibrated_substitutions.exact.json").items()}
    free = read(ready/"equilibrated.exact.json")["variables"]
    assert all(set(subs[k]) == {k} for k in free)
    old = {k:mixed[k]/subs[k][k] for k in free}
    assert all(conic.value(row,old) == mixed[k] for k,row in subs.items())
    out.mkdir()
    report = {"source_bindings":pins, "accepted_bounds_changed":False, "proposals":{}}
    for tag in ("D9","E8_1","mixed"):
        folder = out/tag
        folder.mkdir()
        q = Q(1) if tag == "mixed" else mixed[f"flow_{tag}_mass"]
        v = {}
        for k,x in old.items():
            left = "D9" in k.split("_")
            right = bool({"A1","E8"} & set(k.split("_"))) or k in EXTRA_E8
            assert k == RADIUS or left != right, k
            keep = tag == "mixed" or left and tag == "D9" or right and tag == "E8_1"
            v[k] = x/q if keep else Q(0)
        point = {k:conic.value(row,v) for k,row in subs.items()}
        component_energy = {k:conic.value(form,point) for k,form in components.items()}
        frame_energy = {k:conic.value(form,point) for k,form in frames.items()}
        energy = sum(component_energy.values())
        assert energy == sum(frame_energy.values())
        info = dict(status="NO_EXACT_POINT_RECOVERED",energy=energy,component_energy=component_energy)
        report["proposals"][tag] = info
        if energy >= 1:
            info["failure"] = "Centre square moments exceed the strict total energy budget"
            continue
        for key,value in (("flow_E8_1_energy",frame_energy["E8:1"]), ("slot_0_1_1",component_energy["A1"]),
                          ("slot_0_1_2",component_energy["E8"]), (RADIUS,1/(1-energy))):
            v[key] = value/subs[key][key]
        point = {k:conic.value(row,v) for k,row in subs.items()}
        assert all(not conic.value(row,point) for row in required_rows.values())
        rows = {} if tag=="mixed" else branch_rows(tag)
        conic.write_json(folder/"branch_equations.exact.json",rows)
        problem = {**target_model,"equations":[*target_model["equations"],*rows.values()]}
        failed = []
        for idx,row in enumerate(problem["equations"]):
            if conic.value(row,point):
                failed.append("equality "+str(idx))
        for block in problem["blocks"]:
            try:
                conic.psd_pivots([[conic.value(e,point) for e in row] for row in block["entries"]])
            except ValueError as error:
                failed.append(block["name"]+" "+str(error))
        if failed:
            info.update(violated_rows=failed)
            conic.write_json(folder/"projected_candidate.exact.json",point)
            print(tag,"failed",len(failed),"rows",flush=True)
            continue
        conic.write_json(folder/"original_point.exact.json",point)
        saved = {k:Q(x) for k,x in read(folder/"original_point.exact.json").items()}
        check = conic.check_point(problem,saved)
        conic.write_json(folder/"original_and_branch_check.json",check)
        info.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",point_sha256=check["candidate_sha256"],
                    original_cones=len(check["blocks"]),equations_checked=check["equalities_checked"],
                    frame_masses={k:saved[f"flow_{k}_mass"] for k in ("D9","E8_1")},radius=saved[RADIUS])
        print(tag,info["status"],flush=True)
    assert bind() == pins
    conic.write_json(out/"result.json",report)


if __name__ == "__main__":
    main()
