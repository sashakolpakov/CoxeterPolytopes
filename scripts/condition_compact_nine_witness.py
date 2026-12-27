"""Disaggregate a verified H9 point by frame and test both normalized points exactly."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from extract_compact_nine_pure import EXTRA_E8, RADIUS, STRICT, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--source-model", type=Path)
    parser.add_argument("--point", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    target, source, path, out = ((ROOT/k).resolve() for k in
        (args.model, args.source_model or args.model, args.point, args.output))
    if (target.parent != STRICT.parent or source.parent != STRICT.parent or not path.is_relative_to(source)
            or out.parent != target or out.exists()):
        raise ValueError("Use retained H9 models, a source-model witness, and a new target output directory")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_nine_traces as traces, conic, solver_gate as gate
    ready = STRICT/"unitready"
    files = {Path(__file__),ROOT/"scripts/extract_compact_nine_pure.py",Path(traces.__file__),Path(conic.__file__),
             Path(gate.__file__),source/"model.json",target/"model.json",source/"registration/result.json",
             target/"registration/result.json",ready/"solver_ready.json",ready/"equilibrated.exact.json",
             ready/"equilibrated_substitutions.exact.json",path,STRICT/"model.json",STRICT/"registration/result.json"}
    def pin():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in sorted(files)}
    bindings = pin()
    for folder in {source,target,STRICT}:
        gate.check_registered_input(gate.file_digest(folder/"model.json"),folder/"registration/result.json")
    assert gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")["frozen_input_sha256"] == gate.file_digest(STRICT/"model.json")
    source_model = conic.read_model(source/"model.json")
    p = {k:Q(v) for k,v in read(path).items()}
    source_check = conic.check_point(source_model,p)
    digest = source_check["candidate_sha256"]
    del source_check
    model = source_model if source == target else conic.read_model(target/"model.json")
    assert model["variables"] == source_model["variables"]
    assert gate.scientific_contract(model)["threshold"] == model["metadata"]["upper_dimension"] == 9
    del source_model
    subs = {k:{j:Q(c) for j,c in row.items()} for k,row in read(ready/"equilibrated_substitutions.exact.json").items()}
    assert set(subs) == set(p)
    free = read(ready/"equilibrated.exact.json")["variables"]
    assert all(set(subs[k]) == {k} for k in free)
    old = {k:p[k]/subs[k][k] for k in free}
    assert all(conic.value(form,old) == p[k] for k,form in subs.items())
    rows_by_name = dict(zip(model["metadata"]["equality_labels"],model["equations"],strict=True))
    trace = traces.identities()
    use_trace = all(rows_by_name.get(k) == row for k,row in trace.items())
    component, frame, _ = traces.trace_forms()
    assert p["flow_D9_mass"]+p["flow_E8_1_mass"]==1
    out.mkdir()
    report = dict(source_bindings=bindings, exact_source_point_sha256=digest,
                  trace_identities_present=use_trace, branches={}, accepted_bounds_changed=False)
    for tag,geom in (("D9","D9"),("E8_1","E8:1")):
        q = p[f"flow_{tag}_mass"]
        info = dict(source_frame_mass=q, status="NO_EXACT_CONDITIONED_POINT")
        report["branches"][tag] = info
        if not q:
            info["reason"] = "The source point assigns zero mass to this frame."
            continue
        assert 0 < q <= 1
        v = {}
        for k,number in old.items():
            d = "D9" in k.split("_")
            e = bool({"E8","A1"} & set(k.split("_"))) or k in EXTRA_E8
            assert k == RADIUS or d != e, k
            v[k] = number/q if (tag=="D9" and d or tag=="E8_1" and e) else Q(0)
        conditioned = {k:conic.value(form,v) for k,form in subs.items()}
        E = conic.value(frame[geom],conditioned) if use_trace else p[f"flow_{tag}_energy"]/q
        info["frame_energy"] = E
        if E>=1:
            info["reason"] = "The proposed normalized frame energy does not give a finite strict radius."
            continue
        if use_trace:
            v["flow_E8_1_energy"] = conic.value(frame["E8:1"],conditioned)/subs["flow_E8_1_energy"]["flow_E8_1_energy"]
        v[RADIUS] = 1/((1-E)*subs[RADIUS][RADIUS])
        if tag=="D9":
            options = [("connected", None)]
        else:
            z = conic.value(component["A1"],conditioned)
            options = [("singleton_square", z)]
            if not use_trace:
                options += [("keep_singleton",p["E_A1"]/q),("keep_e8",E-p["E_E8"]/q)]
        branch = branch_rows(tag)
        folder = out/tag
        folder.mkdir()
        conic.write_json(folder/"branch_equations.exact.json",branch)
        original = {**model,"equations":[*model["equations"],*branch.values()]}
        info["proposals"] = []
        for label, singleton in options:
            if singleton is not None:
                for k,number in (("slot_0_1_1",singleton),("slot_0_1_2",E-singleton)):
                    v[k] = number/subs[k][k]
            candidate = {k:conic.value(form,v) for k,form in subs.items()}
            assert not use_trace or all(not conic.value(form,candidate) for form in trace.values())
            try:
                check = conic.check_point(original,candidate)
            except ValueError as exc:
                info["proposals"].append(dict(proposal=label,first_failure=str(exc)))
                continue
            conic.write_json(folder/"original_point.exact.json",candidate)
            saved = {k:Q(a) for k,a in read(folder/"original_point.exact.json").items()}
            replay = conic.check_point(original,saved)
            assert replay["candidate_sha256"] == check["candidate_sha256"]
            conic.write_json(folder/"original_and_branch_check.json",replay)
            info.update(status="EXACT_PURE_FRAME_SDP_FEASIBLE",proposal=label,frame_mass=saved[f"flow_{tag}_mass"],
                        radius=saved[RADIUS], original_cones=len(check["blocks"]),original_equations=len(model["equations"]),
                        branch_equations=len(branch),point_sha256=check["candidate_sha256"])
            break
        print(tag,info["status"],flush=True)
    assert pin()==bindings
    conic.write_json(out/"result.json",report)


if __name__=="__main__":
    main()
