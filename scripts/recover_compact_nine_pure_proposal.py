"""Try a pure D9 exact witness starting with an unverified full-coordinate proposal."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import sys

from extract_compact_nine_pure import EXTRA_E8, RADIUS, STRICT, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--ready", default="ready")
    parser.add_argument("--point", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    folder = (ROOT/args.model).resolve()
    path, out = ((ROOT/k).resolve() for k in (args.point,args.output))
    ready = (folder/args.ready).resolve()
    if folder.parent != STRICT.parent or not path.is_relative_to(folder) or ready.parent != folder or out.parent != folder or out.exists():
        raise ValueError("Use a registered H9 model, its prepared input and proposed full point, and a fresh child output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_nine_traces as traces, conic, feasibility, solver_gate as gate
    from recover_compact_nine_direct import band_equalities
    strict_ready = STRICT/"unitready"
    files = {Path(__file__),ROOT/"scripts/extract_compact_nine_pure.py",ROOT/"scripts/recover_compact_nine_direct.py",
             Path(traces.__file__),Path(conic.__file__),Path(gate.__file__),Path(feasibility.__file__),path,
             path.parent/"source_bindings.json"}
    for scientific, gated in ((STRICT,strict_ready),(folder,ready)):
        files.update((scientific/"model.json",scientific/"registration/result.json",gated/"solver_ready.json",
                      gated/"result.json",gated/"equilibrated.exact.json",gated/"equilibrated_substitutions.exact.json"))
        sha = gate.file_digest(scientific/"model.json")
        gate.check_registered_input(sha,scientific/"registration/result.json")
        assert gate.verify_native(gated/"input.dat-s",gated/"solver_ready.json")["frozen_input_sha256"] == sha
    old_bindings = read(path.parent/"source_bindings.json")
    assert old_bindings[str((folder/"model.json").relative_to(ROOT))] == gate.file_digest(folder/"model.json")
    assert all(gate.file_digest(ROOT/k)==v for k,v in old_bindings.items())
    files.update(ROOT/k for k in old_bindings)
    def pin():
        return {str(f.relative_to(ROOT)):gate.file_digest(f) for f in sorted(files)}
    pins = pin()
    model = conic.read_model(folder/"model.json")
    assert gate.scientific_contract(model)["threshold"] == model["metadata"]["upper_dimension"] == 9
    proposal = {k:Q(v) for k,v in read(path).items()}
    assert set(proposal) == set(model["variables"])
    labels = dict(zip(model["metadata"]["equality_labels"],model["equations"],strict=True))
    assert all(labels.get(k)==v for k,v in traces.identities().items())
    def maps(gated):
        data = {k:{j:Q(v) for j,v in form.items()} for k,form in read(gated/"equilibrated_substitutions.exact.json").items()}
        matrix = conic.read_model(gated/"equilibrated.exact.json")
        receipt = read(gated/"result.json")
        assert conic.digest_bytes(conic.canonical(matrix)) == receipt["prepared_matrix_sha256"]
        assert conic.digest_bytes(conic.canonical(data)) == receipt["prepared_substitutions_sha256"]
        assert set(data) == set(proposal) and all(set(data[k]) == {k} for k in matrix["variables"])
        return matrix, data

    reduced, subst = maps(strict_ready)
    mass = proposal["flow_D9_mass"]
    if mass <= 0:
        raise ValueError("The candidate has no positive D9 mass for this normalization")
    values = {}
    for k in reduced["variables"]:
        donor = "D9" in k.split("_")
        other = bool({"A1","E8"}&set(k.split("_"))) or k in EXTRA_E8
        assert k == RADIUS or donor != other, k
        values[k] = proposal[k]/(mass*subst[k][k]) if donor else Q(0)
    conditioned = {k:conic.value(s,values) for k,s in subst.items()}
    E = conic.value(traces.trace_forms()[1]["D9"],conditioned)
    branch_rows_ = branch_rows("D9")
    problem = {**model,"equations":[*model["equations"],*branch_rows_.values()]}
    assert conditioned["flow_D9_mass"]==1 and conditioned["flow_E8_1_mass"]==0
    out.mkdir()
    conic.write_json(out/"branch_equations.exact.json",branch_rows_)
    report = dict(status="NO_EXACT_PURE_D9_DECISION",input_proposal_only=True,source_bindings=pins,
                  input_D9_mass=mass,trace_energy_proposal=E,attempts=[],accepted_bounds_changed=False)
    def test(name, candidate):
        try:
            audit = conic.check_point(problem,candidate)
        except ValueError as exc:
            report["attempts"].append(dict(proposal=name,first_failure=str(exc)))
            return False
        dst = out/"original_point.exact.json"
        conic.write_json(dst,candidate)
        saved = {k:Q(v) for k,v in read(dst).items()}
        audit2 = conic.check_point(problem,saved)
        assert audit==audit2 and saved["flow_D9_mass"]==1 and saved["flow_E8_1_mass"]==0
        conic.write_json(out/"original_and_branch_check.json",audit2)
        report.update(status="EXACT_PURE_D9_ORIGINAL_SDP_FEASIBLE",proposal=name,point_sha256=audit2["candidate_sha256"],
                      original_equations=len(model["equations"]),branch_equations=len(branch_rows_),
                      original_cones=len(audit2["blocks"]),energy=saved["E_D9"],radius=saved[RADIUS])
        return True
    solved = False
    if 0 <= E < 1:
        # This radius adds slack on the strict-radius block and has no effect
        # on the disaggregation of any chamber observation.
        values[RADIUS] = 2/((1-E)*subst[RADIUS][RADIUS])
        conditioned = {k:conic.value(s,values) for k,s in subst.items()}
        solved = test("strict_registered_substitution",conditioned)
    else:
        report["attempts"].append(dict(proposal="strict_registered_substitution",first_failure="trace outside [0,1)"))
    if not solved:
        prepared, subs = maps(ready)
        free = {k:conditioned[k]/subs[k][k] for k in prepared["variables"]}
        if E >= 1:
            free[RADIUS] = max(Q(1),proposal[RADIUS])/subs[RADIUS][RADIUS]
        point = {k:conic.value(row,free) for k,row in subs.items()}
        solved = test("target_registered_substitution",point)
    if not solved:
        # Fix all zero free values of the absent component during repairs.
        # These extra conditions restrict only the candidate search. The final
        # pass uses the complete scientific arrays and the literal pure branch.
        absent = {k:Q(0) for k,v in free.items() if not v and
                  ({"E8","A1"}&set(k.split("_")) or k in EXTRA_E8)}
        same = {k:({} if k in absent else {k:Q(1)}) for k in free}
        def sub(row):
            return feasibility.substitute(row,same)
        reduced = conic.model([k for k in free if k not in absent],
                              [dict(name=b["name"],entries=[[sub(q) for q in row] for row in b["entries"]])
                               for b in prepared["blocks"]],[sub(q) for q in prepared["equations"]])
        mapped = {k:sub(row) for k,row in subs.items()}
        branch = [feasibility.substitute(row,mapped) for row in branch_rows_.values()]
        negative, single = [],[]
        for block in reduced["blocks"]:
            for i,row in enumerate(block["entries"]):
                f = row[i]
                if f and conic.value(f,free) < 0:
                    negative.append(f)
                    if len(f)==1 and "" not in f:
                        single.append(f)
        bands, names = band_equalities(model,point,conic,feasibility,mapped)
        report["candidate_band_names"] = names
        for tag, proposed in (("branch",[]),("negative_coordinates",single),("negative_diagonals",negative),
                              ("angle_band_faces",bands),("bands_and_diagonals",bands+negative)):
            if tag!="branch" and not proposed or len(proposed)>512:
                continue
            try:
                small, updates = conic.eliminate(reduced,[*branch,*proposed])
            except ValueError as exc:
                report["attempts"].append(dict(proposal=tag,first_failure=str(exc)))
                continue
            full = {k:feasibility.substitute(row,updates) for k,row in mapped.items()}
            for digits in (None,12,18):
                restricted = {k:(free[k] if digits is None else Q(round(free[k]*10**digits),10**digits))
                              for k in small["variables"]}
                try:
                    conic.check_point(small,restricted)
                except ValueError as exc:
                    report["attempts"].append(dict(proposal=tag,digits=digits,first_reduced_failure=str(exc)))
                    continue
                candidate = {k:conic.value(q,restricted) for k,q in full.items()}
                solved = test(f"{tag}_{digits}",candidate)
                if solved:
                    break
            if solved:
                break
    assert pin()==pins
    conic.write_json(out/"result.json",report)
    print(report["status"],"source D9 mass",mass,"original checks",len(report["attempts"]),flush=True)


if __name__ == "__main__":
    main()
