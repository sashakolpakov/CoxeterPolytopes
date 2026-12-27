"""Check the SDPA checkpoint after the regional restrictions in original coordinates."""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import json
import os
import sys

from solve_compact_distance_lp import ROOT, inherited_lock
import repair_compact_native_active_faces as repair


def lift_checks(model, folder):
    """Independent rank-one data with a non-unit centre and asymmetric indices."""
    from research.global_formulation import compact_distances as dist, conic
    axes = json.loads((folder/"local_lifts.json").read_bytes())["controls"]["parent_regressions"]["allowed_columns"]
    seen = set()
    trials = 0
    for b in model["blocks"][133019:133035]:
        tag = b["name"]
        assert tag in axes and tag not in seen
        seen.add(tag)
        typ, idx = tag.split("_")[-2:]
        i, n = int(idx), int(typ[1:])
        C = dist.inverse((typ[0], n))
        flow = "flow_E8_1_" if n == 8 else "flow_D9_"
        def slot(j):
            return 4-j if n == 8 and j < 5 else j
        A = axes[tag]
        for col in [*A,None]:
            f = [Q((k+1 if k in A else 0) if col is None else int(k == col)) for k in range(9)]
            if n == 8:
                f[8] = Q(3)
            # Use the retained dual combination with contact coefficients f.
            length = sum(f[j]*f[k]*(C[j][k]-C[j][i]*C[i][k]/C[i][i]) for j in A for k in A)
            if n == 8:
                length += f[8]**2
            x = dict.fromkeys(model["variables"], Q(0))
            for j in range(9):
                for k in range(j,9):
                    a,bk = sorted((slot(j),slot(k)))
                    x[f"{flow}square_{a}_{bk}"] = 4*f[j]*f[k]
            x[f"normal_product_{typ}_{i}_{i}"] = length
            x[f"centre_transverse_{typ}_{i}"] = 2*length
            mat = [[conic.value(r,x) for r in line] for line in b["entries"]]
            assert mat == [[4*length,2*length],[2*length,length]], tag
            conic.psd_pivots(mat)
            trials += 1
    assert seen == set(axes)
    return trials


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial research watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, solver_gate as gate, compact_distances
    folder = ROOT/"results/compact_distance_20261223/n9/remainingOpenings1sdp"
    out = folder/"literal1"
    assert not out.exists()
    names,raw,subs,files,sha,origin = repair.checked_seed(folder,folder/"ready1",folder/"native1")
    assert origin["backend"] == "SDPA"
    parent = folder.parent/"residualProjection1sdp"
    oldnames,oldraw,oldmap,oldfiles,oldsha,oldorigin = repair.checked_seed(parent,parent/"ready1",parent/"native1")
    files.extend(oldfiles)
    earlier = dict(zip(oldnames,oldraw,strict=True))
    oldpoint = {k:conic.value(f,earlier) for k,f in oldmap.items()}
    assert json.loads((folder/"registration/result.json").read_bytes())["parent_input_sha256"]==oldsha
    files.extend((Path(__file__).resolve(),Path(compact_distances.__file__),folder/"local_lifts.json"))
    pins = {str(p.resolve().relative_to(ROOT)):gate.file_digest(p) for p in files}
    free = dict(zip(names,raw,strict=True))
    point = {k:conic.value(f,free) for k,f in subs.items()}
    model = conic.read_model(folder/"model.json")
    assert set(model["variables"]) == point.keys()
    assert all(conic.value(row,point)==0 for row in model["equations"])
    count = lift_checks(model,folder)
    print("Original equations and projection controls",len(model["equations"]),count,flush=True)
    assert len(model["equations"])==12383
    added = dict(zip(model["metadata"]["equality_labels"][-4:],model["equations"][-4:],strict=True))
    added.update({b["name"]:b["entries"][0][0] for b in model["blocks"][-4:]})
    assert len(added)==8 and all(k.startswith("remaining_") for k in added)
    comparison = {name:dict(parent=conic.value(row,oldpoint),child=conic.value(row,point),
                 parent_approx=float(conic.value(row,oldpoint)),child_approx=float(conic.value(row,point)))
                  for name,row in added.items()}
    negatives = {}
    worst = None
    outcomes = Counter()
    rejected = []
    new = {}
    for i,b in enumerate(model["blocks"]):
        mat = [[conic.value(f,point) for f in row] for row in b["entries"]]
        if i >= 133012:
            new[b["name"]] = mat
        if len(mat)==1:
            slack = mat[0][0]
            outcomes["negative_scalar" if slack < 0 else "nonnegative_scalar"] += 1
            if slack < 0:
                negatives[str(i)] = dict(name=b["name"],slack=slack)
            if slack < 0 and (worst is None or slack < worst["slack"]):
                scale = sum(abs(v*(point[k] if k else 1)) for k,v in b["entries"][0][0].items())
                worst = dict(name=b["name"],slack=slack,approx=float(slack),
                             absolute_term_sum=scale,relative=slack/scale)
        else:
            try:
                conic.psd_pivots(mat)
            except ValueError as e:
                rejected.append(dict(name=b["name"],order=len(mat),error=str(e)))
                outcomes["negative_matrix"] += 1
            else:
                outcomes["positive_semidefinite"] += 1
    assert sum(outcomes.values()) == len(model["blocks"]) == 133039
    status = "LITERAL_SDPA_POINT_REJECTED" if worst or rejected else "EXACT_FEASIBLE_ORIGINAL_POINT"
    assert all(gate.file_digest(ROOT/k)==v for k,v in pins.items())
    out.mkdir()
    if not worst and not rejected:
        dest = out/"original_point.exact.json"
        conic.write_json(dest,point)
        assert point == {k:Q(v) for k,v in json.loads(dest.read_bytes()).items()}
        conic.check_point(model,point)
        pins[str(dest.relative_to(ROOT))] = gate.file_digest(dest)
    conic.write_json(out/"result.json",dict(status=status, source_sha256=pins,
        original_model_sha256=sha, origin=origin, checked_equations=len(model["equations"]),
        parent_origin=oldorigin, last_eight_rows=comparison,
        cone_counts=dict(outcomes), projection_control_count=count, new_matrices=new,
        worst_scalar=worst, failed_scalars=negatives, failed_psd=rejected, accepted_bounds_changed=False,
        frame_masses={k:point[k] for k in ("N_D9","N_E8")}, diameter=repair.endpoint_diagnostics(point,None)))
    print(status,dict(outcomes),worst and worst["approx"],flush=True)


if __name__=="__main__":
    main()
