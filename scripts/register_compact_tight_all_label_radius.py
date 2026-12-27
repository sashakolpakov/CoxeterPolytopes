"""Tighten all 90,720 fixed-nine labelled radius comparisons with existing path variables."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

import register_compact_all_label_radius as parent_job
from register_compact_all_label_radius import ROOT, full_replay, inherited_lock, read, register, repair, write_child

BASE = parent_job.CHILD
CHILD = BASE.parent / "tightAllLabelRadius1sdp"
NOTE = "research/global_formulation/compact_tight_all_label_radius.md"
CERT = ROOT / "results/compact_d6_singleton_cycle_boundary_20261226.json"
OLD_K = Q(589)


def add_bounds(ext, registered, threshold):
    rows = []
    delta = OLD_K - threshold
    assert delta > 0
    for types in ext.FAMILIES:
        tag, m, z, _ = ext.cell(types, OLD_K)
        for group, _, branches in ext.groups():
            peak = tag + "peak_" + group
            for index, branch in enumerate(branches):
                row = {z: 1, peak: -1, m(0, 1): -delta, m(1, "u"): delta}
                row.update({m(0, k): -ext.PENALTY for k in branch})
                assert len(row) == 6 and set(row) <= registered
                rows.append(dict(name=peak + "_tight_branch_" + str(index), entries=[[row]]))
    assert len(rows) == 15120
    return rows


def price(ext, rows, trial, threshold, full_parent_point=None):
    from research.global_formulation import conic

    point, _ = ext.extension(trial, OLD_K)
    if full_parent_point is not None:
        assert point == full_parent_point
    _, projected = ext.extension(trial, threshold)
    prices = {}
    for types in ext.FAMILIES:
        tag = ext.cell(types, OLD_K)[0]
        signed = [conic.value(b["entries"][0][0], point) for b in rows if b["name"].startswith(tag)]
        assert len(signed) == 5040
        reported = projected[tag[:-1]]
        assert min(signed) == reported["minimum_literal_slack"]
        prices[tag[:-1]] = reported
    return point, prices


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0, str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic, solver_gate as gate, compact_all_label_radius as ext
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Only price the certified threshold on the last full point.")
    args = parser.parse_args()
    out = (ROOT / args.out).resolve() if args.out else None
    if out:
        assert out.is_relative_to(ROOT / "results") and not out.exists()
    elif CHILD.exists():
        raise FileExistsError(CHILD)
    cert = read(CERT)
    assert cert["status"] == "EXACT_D6_SINGLETON_CYCLE_COUPLING"
    best = cert["certified_max_radius_sinh_squared_strict"]
    assert isinstance(best, int) and 0 < best < OLD_K
    assert best == min(int(k) for k, branch in cert["checks"].items() if branch["certified"])
    branch = cert["checks"][str(best)]
    assert branch["certified"] and min(Q(branch[k]) for k in ("cycle_margin", "noncycle_margin")) > 0
    assert best == 302 and not cert["checks"]["301"]["certified"]
    assert Q(cert["checks"]["301"]["cycle_margin"]) < 0
    assert branch["cycle_candidates"] == 20 and branch["base_candidates"] == 43
    assert len(branch["eliminated_native"]) == 23
    assert str(parent_job.CERT.relative_to(ROOT)) in cert["source_sha256"]
    for name, sha in cert["source_sha256"].items():
        assert gate.file_digest(ROOT / name) == sha, name
    threshold = Q(best)

    parent_sha = gate.file_digest(BASE / "model.json")
    parent_registration = gate.check_registered_input(parent_sha, BASE / "registration/result.json")
    assert read(BASE / "registration/result.json")["all_parent_constraints_retained"]
    last = BASE / "changedTime1"
    rc, raw = read(last / "result.json"), read(last / "original_point.exact.json")
    assert rc["status"] == "EXACT_FULL_FIXED_H9_ALL_LABEL_RADIUS_SDP_FEASIBLE"
    assert rc["model_sha256"] == parent_sha and rc["point_sha256"] == conic.digest_bytes(conic.canonical(raw))
    last_point = {k: Q(v) for k, v in raw.items()}
    seed_receipt, seed = read(parent_job.SAVED / "result.json"), read(parent_job.SAVED / "original_point.exact.json")
    assert seed_receipt["point_sha256"] == conic.digest_bytes(conic.canonical(seed))
    original = {k: Q(v) for k, v in seed.items()}
    rows = add_bounds(ext, set(last_point), threshold)
    current_lambda = Q(rc["law"]["time_parameter"])
    trial, law = repair.candidate(original, current_lambda, threshold)
    _, previous = price(ext, rows, trial, threshold, last_point)
    flag = "d6_radius_D9_D9"
    assert previous[flag]["minimum_literal_slack"] == -law["reciprocal_diameter_cosh"] * law["raw_gate_observable"]
    assert all(v["minimum_literal_slack"] == 0 for k, v in previous.items() if k != flag)
    lift = read(BASE / "local_lifts.json")
    assert lift["status"] == "ALL_LABELLED_D6_RADIUS_PROJECTION_AND_CONTROLS_PASSED"
    assert lift["catalogue"]["literal_rows"] == 90720 and lift["h8_projection"]["vertices_compared"] == 41
    files = set(parent_registration["bound_artifacts"]) | set(cert["source_sha256"])
    for path in (Path(__file__), ROOT / NOTE, CERT, BASE / "model.json", BASE / "registration/result.json",
                 BASE / "local_lifts.json", ROOT / "research/global_formulation/compact_all_label_radius_review.md",
                 ROOT / "research/global_formulation/compact_d6_singleton_cycle_review.md",
                 last / "result.json", last / "original_point.exact.json"):
        files.add(str(path.resolve().relative_to(ROOT)))
    pins = {k: gate.file_digest(ROOT / k) for k in sorted(files)}
    summary = dict(certified_sinh_squared_strict_upper=threshold, geometric_source=str(CERT.relative_to(ROOT)),
                   parent_model_sha256=parent_sha, previous_point_sha256=rc["point_sha256"], previous_prices=previous,
                   previous_point_has_no_extension=previous[flag]["minimum_literal_slack"] < 0,
                   labelled_diagrams_per_cell=30240, endpoint_cells=3, added_scalar_cones=len(rows),
                   cycle_margin=branch["cycle_margin"], noncycle_margin=branch["noncycle_margin"], accepted_bounds_changed=False)
    if out:
        conic.write_json(out, dict(summary, status="EXACT_TIGHT_ALL_LABEL_RADIUS_POINT_PRICING", source_sha256=pins))
        return

    model = conic.read_model(BASE / "model.json")
    assert model["metadata"]["threshold"] == model["metadata"]["upper_dimension"] == 9
    meta = dict(model["metadata"], actual_polytope_lift=NOTE,
                uniform_strengthening_level=model["metadata"]["uniform_strengthening_level"] + 1)
    CHILD.mkdir()
    write_child(model, rows, meta, conic, base=BASE, child_dir=CHILD)
    child = conic.read_model(CHILD / "model.json")
    assert child == dict(model, blocks=model["blocks"] + rows, metadata=meta)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"] == 26
    counts = dict(variables=len(child["variables"]), equations=len(child["equations"]), cones=len(child["blocks"]))
    del child, model, meta
    gc.collect()
    for name in ("objective.json", "reference.json"):
        os.link(BASE / name, CHILD / name)
    conic.write_json(CHILD / "local_lifts.json", dict(summary, status="TIGHT_ALL_LABEL_RADIUS_LIFT_CONTROLS_PASSED",
                     catalogue=lift["catalogue"], h8_projection=lift["h8_projection"], source_bindings=pins))
    conic.write_json(CHILD / "family.json", dict(family_id="fixed_nine_tight_all_labelled_D6_three_singleton_radius",
        parameter_domain="All parent fixed-nine diagrams, endpoint cells, marked link numberings, labels and facet counts.",
        uniform_lift_argument=NOTE, source_references=sorted(files), implementation_modules=sorted(files),
        local_lift_receipt=str((CHILD / "local_lifts.json").relative_to(ROOT)),
        moment_registry="All path maxima and total coordinates retain their parent meanings.",
        rank_conditions_treatment="One D6 wall and the same three singleton owners constrain the same marked vector.",
        independence_status="Every compiled short-branch minimum is independently checked against projected literal prices."))
    with open(os.devnull, "w") as sink, redirect_stdout(sink):
        register(BASE / "model.json", CHILD / "model.json", CHILD)
    ch = gate.file_digest(CHILD / "model.json")
    gate.check_registered_input(ch, CHILD / "registration/result.json")
    rg = read(CHILD / "registration/result.json")
    assert rg["all_parent_constraints_retained"] and rg["parent_input_sha256"] == parent_sha
    child = conic.read_model(CHILD / "model.json")
    parameters = tuple(dict.fromkeys((current_lambda, Q(1, 4), Q(1, 5), Q(3, 20), Q(1, 8), Q(1, 10),
                                      Q(31, 100), Q(3, 10), Q(7, 25), Q(11, 50), Q(1, 6))))
    records, success = [], None
    for lam in parameters:
        trial, law = repair.candidate(original, lam, threshold)
        point, priced = price(ext, rows, trial, threshold)
        failure = "negative projected radius comparison" if priced[flag]["minimum_literal_slack"] < 0 else None
        methods = None
        if failure is None:
            try:
                methods = full_replay(child, point)
            except AssertionError as exc:
                failure = str(exc) or repr(exc)
        sha = conic.digest_bytes(conic.canonical(point))
        records.append(dict(law=law, first_failure=failure, added_minima=priced, point_sha256=sha))
        if failure:
            print("Tight radius exact trial rejected", lam, failure, flush=True)
            continue
        dest = CHILD / "reducedTime1"
        dest.mkdir()
        conic.write_json(dest / "original_point.exact.json", point)
        conic.write_json(dest / "result.json", dict(status="EXACT_FULL_FIXED_H9_TIGHT_ALL_LABEL_RADIUS_SDP_FEASIBLE",
            model_sha256=ch, point_sha256=sha, **counts, law=law, methods=methods,
            added_minima=priced, first_failure=None, accepted_bounds_changed=False))
        success = str(dest.relative_to(ROOT))
        break
    conic.write_json(CHILD / "result.json", dict(summary, status="REGISTERED_FIXED_H9_TIGHT_ALL_LABEL_RADIUS",
        model_sha256=ch, **counts, trial_records=records, exact_feasible_point=success))
    print("Registered tightened radius, complete exact point", success, flush=True)


if __name__ == "__main__":
    main()
