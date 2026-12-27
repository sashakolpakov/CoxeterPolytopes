"""Register all labelled H9 radius cuts and replay changed transverse distances on the full child."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from register_compact_singleton_rotation_sphere import CHILD as BASE, ROOT, read, register, full_replay, inherited_lock, write_child
import repair_compact_transverse_mark_time as repair

CHILD = BASE.parent / "allLabelRadius1sdp"
SAVED = BASE / "changedEnergy1"
CERT = ROOT / "results/compact_d6_singleton_radius_20261226.json"
TRIPLE = ROOT / "results/compact_close_line_triple_20261226.json"
CORE = ROOT / "results/compact_close_line_d6_20261226.json"
TIME_CHECK = ROOT / "results/compact_changed_transverse_distances_20261226.json"


def h8_projection():
    import check_compact_wall_example as fixture

    _, _, dot, _, _, _, rays, norms, _ = fixture.example()
    p, q = 32, 33
    pp, pq, qq = -norms[p], dot(rays[p], rays[q]), -norms[q]
    det = pp * qq - pq * pq
    u = pp * qq / (pq * pq)
    assert det.sign() < 0 and u.sign() > 0 and (1 - u).sign() > 0
    levels = []
    for v, nv in zip(rays, norms, strict=True):
        pv, qv = dot(rays[p], v), dot(rays[q], v)
        cp, cq = (qq * pv - pq * qv) / det, (pp * qv - pq * pv) / det
        # The normalized projection is on the closed segment exactly when both are nonnegative.
        assert cp.sign() >= 0 and cq.sign() >= 0
        projection = [cp * i + cq * j for i, j in zip(rays[p], rays[q], strict=True)]
        assert dot(projection, rays[p]) == pv and dot(projection, rays[q]) == qv
        radius_square = -dot(projection, projection) / nv - 1
        a2, b2 = u * pv * pv / (norms[p] * nv), u * qv * qv / (norms[q] * nv)
        ab_over_r = pv * qv / (-pq * nv)
        W = 2 * ab_over_r - a2 - b2 - 1 + u
        assert radius_square.sign() >= 0 and W == (1 - u) * radius_square
        assert W / (W + 1 - u) == radius_square / (1 + radius_square)
        levels.append(radius_square)
    assert levels[p] == levels[q] == 0 and len(levels) == 41
    mark = 0
    for k in range(len(levels)):
        if (levels[k] - levels[mark]).sign() > 0:
            mark = k
    assert levels[mark].sign() > 0
    return dict(dimension=8, diameter=[p, q], vertices_compared=len(levels),
                transverse_maximizer=mark, all_feet_on_diameter_segment=True,
                maximum_sinh_squared_in_Q_sqrt5=levels[mark].encoded())


def check_radius_inputs(ext, gate):
    cert = read(CERT)
    assert cert["status"] == ext.STATUS
    threshold = Q(cert["max_radius_sinh_squared_strict"])
    squared_norm = Q(cert["squared_virtual_norm_upper"])
    gap = Q(cert["D6_energy_lower"]) + Q(cert["strict_singleton_energy_lower"]) - squared_norm
    assert threshold == 589 and squared_norm == 1 + 1 / threshold
    assert gap == Q(cert["exact_contradiction_margin"]) == Q(711, 589000000)
    assert cert["first_wall_candidates"] == 43 and cert["compatibility_visits"] == 64
    sources = set()
    for artifact in (CERT, TRIPLE, CORE):
        record = read(artifact)
        sources.add(str(artifact.relative_to(ROOT)))
        for name, sha in record["source_sha256"].items():
            assert gate.file_digest(ROOT / name) == sha, name
            sources.add(name)
    assert str(TRIPLE.relative_to(ROOT)) in cert["source_sha256"]
    assert str(CORE.relative_to(ROOT)) in read(TRIPLE)["source_sha256"]
    return threshold, gap, sources


def inspect_extra(ext, variables, equations, rows, base_point, threshold, *, literal=False):
    from research.global_formulation import conic

    point, report = ext.extension(base_point, threshold, compare_literal=literal)
    assert set(point) - set(base_point) == set(variables)
    assert all(conic.value(e, point) == 0 for e in equations.values())
    minimum = min(conic.value(b["entries"][0][0], point) for b in rows)
    literal_min = min(t["minimum_literal_slack"] for t in report.values())
    # Every group sets a lower bound on H to equality; the branch minima are the literal minima.
    assert minimum == min(literal_min, 0)
    return point, report


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0, str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic, solver_gate as gate, compact_all_label_radius as ext
    args = ArgumentParser(description=__doc__)
    args.add_argument("--out", type=Path, help="Only compute the exact local controls and the matching parent row.")
    args = args.parse_args()
    out = (ROOT / args.out).resolve() if args.out else None
    if out:
        assert out.is_relative_to(ROOT / "results") and not out.exists()
    elif CHILD.exists():
        raise FileExistsError(CHILD)
    threshold, gap, sources = check_radius_inputs(ext, gate)
    parent_sha = gate.file_digest(BASE / "model.json")
    parent_registration = gate.check_registered_input(parent_sha, BASE / "registration/result.json")
    assert read(BASE / "registration/result.json")["all_parent_constraints_retained"]
    rc, raw = read(SAVED / "result.json"), read(SAVED / "original_point.exact.json")
    assert rc["status"] == "EXACT_FULL_FIXED_H9_SINGLETON_ROTATION_SPHERE_SDP_FEASIBLE"
    assert parent_sha == rc["model_sha256"] and conic.digest_bytes(conic.canonical(raw)) == rc["point_sha256"]
    original = {k: Q(v) for k, v in raw.items()}
    time_check = read(TIME_CHECK)
    assert time_check["status"] == "CHANGED_TRANSVERSE_DISTANCES_EXACT_PARENT_POINT_TEST"
    assert time_check["parent_model_sha256"] == parent_sha and time_check["parent_point_sha256"] == rc["point_sha256"]
    for name, sha in time_check["source_sha256"].items():
        assert gate.file_digest(ROOT / name) == sha, name
        sources.add(name)
    assert repair.SOURCE == BASE
    same, original_law = repair.candidate(original, Q(1), threshold)
    assert same == original
    labelled = ext.check_all_numberings()
    variables, eq, rows = ext.build(original, threshold)
    _, previous = inspect_extra(ext, variables, eq, rows, original, threshold, literal=True)
    active = "d6_radius_D9_D9"
    r = original_law["reciprocal_diameter_cosh"]
    expected = (1 - r * r) * (threshold * r - (1 - r) / 2)
    assert expected < 0 and previous[active]["minimum_literal_slack"] == expected
    assert previous[active]["negative_literal_rows"] == 1
    assert all(v["minimum_literal_slack"] == 0 for k, v in previous.items() if k != active)
    geom = h8_projection()
    sources.update(parent_registration["bound_artifacts"])
    for path in (Path(__file__), Path(ext.__file__), ROOT / ext.NOTE, Path(repair.__file__), TIME_CHECK,
                 ROOT / "research/global_formulation/compact_d6_singleton_radius_review.md",
                 ROOT / "scripts/check_compact_wall_example.py",
                 ROOT / "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
                 ROOT / "data/known_examples/bugaenko_compact_h8.json",
                 ROOT / "scripts/register_compact_short_edge_matching.py",
                 ROOT / "scripts/register_compact_mixed_singleton_owners.py",
                 ROOT / "scripts/register_compact_singleton_rotation_sphere.py",
                 ROOT / "research/global_formulation/compact_transverse_neighbour_cut.py",
                 ROOT / "research/global_formulation/compact_diameter_transverse_mark.md",
                 BASE / "model.json", BASE / "registration/result.json",
                 BASE / "local_lifts.json", SAVED / "result.json", SAVED / "original_point.exact.json"):
        sources.add(str(path.resolve().relative_to(ROOT)))
    pins = {k: gate.file_digest(ROOT / k) for k in sorted(sources)}
    summary = dict(catalogue=labelled, h8_projection=geom, original_point_hash=rc["point_sha256"],
                   parent_model_sha256=parent_sha, radius_threshold=threshold, geometric_energy_gap=gap,
                   previous_point_by_cell=previous, previous_point_matching_slack=expected,
                   previous_point_has_no_extension=True, accepted_bounds_changed=False)
    if out:
        conic.write_json(out, dict(summary, status="ALL_LABELLED_D6_RADIUS_PROJECTION_AND_CONTROLS_PASSED",
                                  source_sha256=pins))
        return

    parent = conic.read_model(BASE / "model.json")
    original_meta = parent["metadata"]
    assert original_meta["threshold"] == original_meta["upper_dimension"] == 9
    aux_measure = "transverse_radius_auxiliary_scalars"
    assert aux_measure not in original_meta["moment_coordinates"]
    # Retention checks identify every variable by a unique registry key, including optimization auxiliaries.
    registry = dict(original_meta["moment_coordinates"], **{aux_measure: [[[v], v] for v in variables]})
    meta = dict(original_meta, actual_polytope_lift=ext.NOTE,
                uniform_strengthening_level=original_meta["uniform_strengthening_level"] + 1,
                equality_labels=original_meta["equality_labels"] + list(eq), moment_coordinates=registry)
    skeleton = dict(parent, variables=parent["variables"] + variables, equations=parent["equations"] + list(eq.values()))
    CHILD.mkdir()
    write_child(skeleton, rows, meta, conic, base=BASE, child_dir=CHILD)
    child = conic.read_model(CHILD / "model.json")
    assert child == dict(skeleton, blocks=parent["blocks"] + rows, metadata=meta)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"] == 26
    counts = dict(variables=len(child["variables"]), equations=len(child["equations"]), cones=len(child["blocks"]))
    del parent, skeleton, child, original_meta, meta, registry
    gc.collect()
    reference = {k: Q(v) for k, v in read(BASE / "reference.json").items()}
    assert reference.keys() == original.keys()
    ref, _ = ext.extension(reference, threshold)
    conic.write_json(CHILD / "reference.json", ref)
    os.link(BASE / "objective.json", CHILD / "objective.json")
    conic.write_json(CHILD / "local_lifts.json", dict(summary, source_bindings=pins,
                     status="ALL_LABELLED_D6_RADIUS_PROJECTION_AND_CONTROLS_PASSED"))
    conic.write_json(CHILD / "family.json", dict(
        family_id="fixed_nine_all_labelled_D6_three_singleton_radius",
        parameter_domain="All compact hyperbolic nine-polytopes admitted by the parent, all spherical marked links, endpoint cells and numberings.",
        uniform_lift_argument=ext.NOTE, source_references=sorted(sources), implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD / "local_lifts.json").relative_to(ROOT)),
        moment_registry="Existing marked Gram and diameter moments. Auxiliary totals and path maxima have separately registered coordinate keys.",
        rank_conditions_treatment="The marked radius proof combines a D6 and a three-singleton lower bound on one actual common vector.",
        independence_status="The label enumeration and projection have separate exact checks. The prior point is separated in original coordinates."))
    with open(os.devnull, "w") as sink, redirect_stdout(sink):
        register(BASE / "model.json", CHILD / "model.json", CHILD)
    child_sha = gate.file_digest(CHILD / "model.json")
    gate.check_registered_input(child_sha, CHILD / "registration/result.json")
    reg = read(CHILD / "registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"] == parent_sha
    child = conic.read_model(CHILD / "model.json")
    records = []
    success = None
    for lam in repair.PARAMETERS:
        trial, law = repair.candidate(original, lam, threshold)
        for record in time_check["attempts"]:
            if Q(record["law"]["time_parameter"]) == lam:
                assert conic.digest_bytes(conic.canonical(trial)) == record["point_sha256"]
        extended, priced = inspect_extra(ext, variables, eq, rows, trial, threshold)
        assert priced[active]["minimum_literal_slack"] == -r * law["raw_gate_observable"]
        failure = None
        methods = None
        try:
            methods = full_replay(child, extended)
        except AssertionError as error:
            failure = str(error) or repr(error)
        sha = conic.digest_bytes(conic.canonical(extended))
        records.append(dict(law=law, first_failure=failure, added_minima=priced, point_sha256=sha))
        if failure:
            print("Exact changed-time trial rejected", lam, failure, flush=True)
            continue
        dest = CHILD / "changedTime1"
        dest.mkdir()
        conic.write_json(dest / "original_point.exact.json", extended)
        conic.write_json(dest / "result.json", dict(status="EXACT_FULL_FIXED_H9_ALL_LABEL_RADIUS_SDP_FEASIBLE",
            model_sha256=child_sha, point_sha256=sha, added_minima=priced, first_failure=None, **counts,
            law=law, methods=methods, accepted_bounds_changed=False))
        success = str(dest.relative_to(ROOT))
        break
    conic.write_json(CHILD / "result.json", dict(summary, status="REGISTERED_FIXED_H9_ALL_LABEL_RADIUS",
        model_sha256=child_sha, added_scalar_cones=len(rows), added_variables=len(variables),
        added_equations=len(eq), trial_records=records, exact_feasible_point=success, **counts))
    print("Registered all labelings; full-child exact point", success, flush=True)


if __name__ == "__main__":
    main()
