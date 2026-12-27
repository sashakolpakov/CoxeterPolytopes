"""Test both pure H9 frames by conditioning a verified rational mixed point.

The two alternatives exhaust the strict parent's surviving marked vertices.
For a true vertex its own frame has mass one, the other frame has mass zero,
and an absent diagram component has zero count and zero energy. Each branch
below is defined by those exact equations and every original parent cone.
The coordinate rescaling is only a witness proposal, checked independently.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

STRICT = ROOT / "results/compact_distance_20261223/n9/strict1sdp"
RADIUS = "strict_cosh_squared_radius"
EXTRA_E8 = {"path_none_1_8", "short_half_total", "isolated_total", "slot_0_1_1", "slot_0_1_2"}


def read(path):
    return json.loads(path.read_bytes())


def branch_rows(frame):
    own, other = ("D9", "E8_1") if frame == "D9" else ("E8_1", "D9")
    counts = {"D9": int(frame == "D9"), "A1": int(frame == "E8_1"), "E8": int(frame == "E8_1")}
    rows = {"pure_unit_" + own: {"flow_" + own + "_mass": Q(1), "": Q(-1)},
            "pure_absent_" + other: {"flow_" + other + "_mass": Q(1)}}
    for component, value in counts.items():
        row = {"N_" + component: Q(1)}
        if value:
            row[""] = Q(-1)
        else:
            rows["pure_absent_energy_" + component] = {"E_" + component: Q(1)}
        rows["pure_count_" + component] = row
    return rows


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=STRICT)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    target, out = ((ROOT / k).resolve() for k in (args.model, args.output))
    if target.parent != STRICT.parent or out.parent != target or out.exists():
        raise ValueError("Supply a retained nine-dimensional model directory and a fresh child for witnesses")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import compact_nine_strict, conic, solver_gate as gate
    import check_compact_wall_example as fixture

    repaired = STRICT / "repair2"
    ready = STRICT / "unitready"
    paths = {Path(__file__), Path(conic.__file__), Path(gate.__file__), Path(compact_nine_strict.__file__),
             Path(fixture.__file__), target/"model.json", target/"registration/result.json",
             STRICT/"model.json", STRICT/"registration/result.json", STRICT/"local_lifts.json",
             repaired/"result.json", repaired/"original_feasible_point.exact.json", repaired/"exact_original_check.json",
             ready/"solver_ready.json", ready/"equilibrated_substitutions.exact.json", ready/"equilibrated.exact.json"}
    for model in {STRICT, target}:
        gate.check_registered_input(gate.file_digest(model/"model.json"), model/"registration/result.json")
    pin = lambda: {str(p.relative_to(ROOT)): gate.file_digest(p) for p in sorted(paths)}
    before = pin()
    gate.verify_native(ready/"input.dat-s", ready/"solver_ready.json")
    receipt = read(repaired/"result.json")
    for k, sha in receipt["source_bindings"].items():
        assert gate.file_digest(ROOT/k) == sha
    assert receipt["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE"
    original = conic.read_model(STRICT/"model.json")
    problem = original if target == STRICT else conic.read_model(target/"model.json")
    assert problem["variables"] == original["variables"]
    mixed = {k:Q(v) for k,v in read(repaired/"original_feasible_point.exact.json").items()}
    check = conic.check_point(original, mixed)
    assert conic.plain(check) == read(repaired/"exact_original_check.json")
    assert check["candidate_sha256"] == receipt["point_sha256"]
    del check
    subs = {k:{s:Q(c) for s,c in row.items()} for k,row in read(ready/"equilibrated_substitutions.exact.json").items()}
    free = read(ready/"equilibrated.exact.json")["variables"]
    old = {}
    for k in free:
        assert set(subs[k]) == {k}
        old[k] = mixed[k] / subs[k][k]
    assert all(conic.value(row, old) == mixed[k] for k,row in subs.items())
    owners = {}
    for k in free:
        if k == RADIUS:
            continue
        d = "D9" in k.split("_")
        e = "E8" in k.split("_") or "A1" in k.split("_") or k in EXTRA_E8
        assert d != e, k
        owners[k] = "D9" if d else "E8_1"
    lifts = read(STRICT/"local_lifts.json")
    assert set(lifts["surviving_frames"]) == compact_nine_strict.SURVIVORS == {"D9","E8:1"}
    assert lifts["actual_h8_maxima"] == conic.plain(compact_nine_strict.local_check(fixture))
    out.mkdir()
    report = dict(status="PURE_FRAME_WITNESS_SEARCH", model_sha256=gate.file_digest(target/"model.json"),
                  mixed_source_sha256=receipt["point_sha256"], source_bindings=before, branches={},
                  exhaustive_survivors=["D9","E8:1"], accepted_bounds_changed=False)
    for tag in ("D9", "E8_1"):
        folder = out/tag
        folder.mkdir()
        rows = branch_rows(tag)
        conic.write_json(folder/"branch_equations.exact.json", rows)
        branch = {**problem, "equations": [*problem["equations"], *rows.values()]}
        q = mixed[f"flow_{tag}_mass"]
        assert 0 < q < 1
        values = {k: old[k]/q if owner == tag else Q(0) for k,owner in owners.items()}
        values[RADIUS] = Q(1)
        # Frame energy and population energy are linked only in aggregate in
        # the strict parent. Set absent energies to zero in the corresponding
        # branch. The allowed division between singleton and E8 is tested.
        own_energy = mixed[f"flow_{tag}_energy"]/q
        assert 0 < own_energy < 1
        values[RADIUS] = 1/(1-own_energy) / subs[RADIUS][RADIUS]
        info = dict(status="NO_EXACT_POINT_RECOVERED", trials=[], source_mass=q)
        report["branches"][tag] = info
        if tag == "D9":
            proposals = [("single_component", None)]
        else:
            a, b = (mixed[f"E_{k}"]/q for k in ("A1", "E8"))
            diagonal = mixed["flow_E8_1_square_8_8"]/q
            proposals = [("singleton_square",diagonal), ("keep_singleton",a),
                         ("keep_e8",own_energy-b), ("proportional",own_energy*a/(a+b))]
            proposals.extend((f"interpolation_{i}",a+(own_energy-b-a)*i/16) for i in range(1,16))
        for name, split in proposals:
            if split is not None:
                for key, v in (("slot_0_1_1",split), ("slot_0_1_2",own_energy-split)):
                    assert subs[key] == {key:Q(1)}
                    values[key] = v
            point = {k: conic.value(row,values) for k,row in subs.items()}
            try:
                audit = conic.check_point(branch,point)
            except ValueError as exc:
                info["trials"].append(dict(proposal=name, first_failure=str(exc)))
                continue
            conic.write_json(folder/"original_point.exact.json",point)
            saved = {k:Q(v) for k,v in read(folder/"original_point.exact.json").items()}
            replay = conic.check_point(branch,saved)
            assert replay["candidate_sha256"] == audit["candidate_sha256"]
            assert saved[f"flow_{tag}_mass"] == 1
            conic.write_json(folder/"original_and_branch_check.json",replay)
            info.update(status="EXACT_PURE_FRAME_SDP_FEASIBLE", proposal=name, energy=own_energy,
                        radius=saved[RADIUS], frame_mass=1, original_cones=len(replay["blocks"]),
                        original_equations=len(problem["equations"]), branch_equations=len(rows),
                        point_sha256=replay["candidate_sha256"])
            break
        print(tag, info["status"], flush=True)
    assert pin() == before
    conic.write_json(out/"result.json",report)


if __name__ == "__main__":
    main()
