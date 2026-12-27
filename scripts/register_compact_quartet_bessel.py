"""Register the fixed H9 four-wall and common transverse-projection constraints."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_marked_height_products import price as scalar_prices
from register_compact_prism_marked_products import BASE as OLD, CHILD as BASE
from register_compact_tight_all_label_radius import ROOT, inherited_lock, read, register, write_child

CHILD = BASE.parent / "quartetBessel1sdp"
NOTE = "research/global_formulation/compact_quartet_bessel.md"
RANGES = ROOT / "results/compact_d9_quartet_ranges_20261226.json"
QUARTET = ROOT / "results/compact_quartet_rows_20261226.json"
BESSEL = ROOT / "results/compact_endpoint_bessel_20261226.json"


def bind_receipt(path, status, sources, gate):
    receipt = read(path)
    assert receipt["status"] == status, path
    assert receipt["source_sha256"], path
    for name, digest in receipt["source_sha256"].items():
        assert gate.file_digest(ROOT / name) == digest, name
        sources.add(name)
    sources.add(str(path.relative_to(ROOT)))
    return receipt


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_endpoint_bessel as bessel
    from research.global_formulation import compact_quartet_rows as quartet, conic, solver_gate as gate

    if CHILD.exists():
        raise FileExistsError(CHILD)
    parent_sha = gate.file_digest(BASE / "model.json")
    parent_registration = gate.check_registered_input(parent_sha, BASE / "registration/result.json")
    sources = set(parent_registration["bound_artifacts"])
    ranges = bind_receipt(RANGES, "EXACT_D9_QUARTET_INTERVAL_GRAPH_TESTS", sources, gate)
    proof = bind_receipt(QUARTET, "EXACT_D9_QUARTET_ROWS_AND_CONTINUOUS_TIME_SEPARATION", sources, gate)
    bessel_proof = bind_receipt(BESSEL, "EXACT_D9_ENDPOINT_BESSEL_NO_EXTENSION", sources, gate)
    assert proof["parent_model_sha256"] == bessel_proof["parent_model_sha256"] == parent_sha
    selected, delta = quartet.choose_certificate(ranges["tests"])
    assert selected == proof["selected_catalogue"] and delta == Q(proof["delta"])
    time_law = proof["continuous_time"]
    assert time_law["all_real_positive_times_at_fixed_core_excluded"] and time_law["quartet"] == [0, 2, 4, 5]
    assert Q(time_law["squared_height_upper"]) < Q(time_law["separating_height"])**2 == quartet.H**2
    assert 0 < Q(time_law["height_per_unit_time"]) < 20
    assert proof["h8_control"]["exact_tangent_gram_products"] == 246
    assert bessel_proof["h8_control"]["oriented_edge_and_mark_controls"] == 656
    sources.update([NOTE, quartet.NOTE, "research/global_formulation/compact_d9_external_quartet.md",
                    "research/global_formulation/compact_endpoint_bessel.md",
                    "research/global_formulation/compact_endpoint_bessel.py",
                    "research/global_formulation/compact_quartet_rows.py",
                    "scripts/check_compact_marked_height_products.py",
                    str(Path(__file__).resolve().relative_to(ROOT))])
    for name in ("model.json", "registration/result.json", "local_lifts.json", "reference.json", "objective.json"):
        sources.add(str((BASE / name).relative_to(ROOT)))

    model = conic.read_model(BASE / "model.json")
    available = set(model["variables"])
    wall_rows = quartet.build(available, delta)
    variables, equations, gram_rows = bessel.build(available)
    assert len(wall_rows) == proof["rows"] == 252 and len(gram_rows) == 14
    assert len(set(variables)) == len(variables) == 210 and not available.intersection(variables)
    assert not equations
    extra = wall_rows + gram_rows
    names = {row["name"] for row in extra}
    assert len(names) == len(extra) and names.isdisjoint(b["name"] for b in model["blocks"])

    prices = {}
    for name, directory in (("smallRadius1", OLD / "smallRadius1"), ("reducedTime1", BASE / "reducedTime1")):
        source_receipt = read(directory / "result.json")
        raw = read(directory / "original_point.exact.json")
        point_sha = conic.digest_bytes(conic.canonical(raw))
        assert source_receipt["point_sha256"] == point_sha
        assert source_receipt["model_sha256"] == gate.file_digest(directory.parent / "model.json")
        point = {k: Q(v) for k, v in raw.items()}
        observed = scalar_prices(wall_rows, point)
        quartet_observation = proof["known_points"][name]
        assert observed["negative"] > 0 and Q(observed["minimum"]) < 0
        assert point_sha == quartet_observation["point_sha256"]
        assert conic.canonical(observed) == conic.canonical(quartet_observation["prices"])
        bessel_observation = bessel_proof["prices"][name]
        forced = bessel.forced_price(point)
        assert bessel_observation["point_sha256"] == point_sha
        assert bessel_observation["model_sha256"] == source_receipt["model_sha256"]
        assert forced["forced_slack"] == Q(bessel_observation["forced_slack"]) < 0
        assert forced["normalized_first_axial_square"] == forced["normalized_orthogonal_axial_square"]
        prices[name] = dict(point_sha256=point_sha, parent_model_sha256=source_receipt["model_sha256"],
                            quartet=observed, bessel=bessel_observation)
        for file in ("result.json", "original_point.exact.json"):
            sources.add(str((directory / file).relative_to(ROOT)))
    del raw, point

    parent_meta = model["metadata"]
    assert parent_meta["threshold"] == parent_meta["upper_dimension"] == 9
    registry_name = "d9_endpoint_bessel_moments"
    assert registry_name not in parent_meta["moment_coordinates"]
    registry = dict(parent_meta["moment_coordinates"])
    registry[registry_name] = []
    for cell in bessel.CELLS:
        tag, _, labels = bessel.schema(cell)
        for powers, form in labels.items():
            if len(powers) >= 3:
                observable, = form
                factors = [tag + bessel.LETTERS[i] for i in powers]
                registry[registry_name].append([factors, observable])
    assert [entry[1] for entry in registry[registry_name]] == variables
    metadata = dict(parent_meta, actual_polytope_lift=NOTE, moment_coordinates=registry,
                    uniform_strengthening_level=parent_meta["uniform_strengthening_level"] + 1)
    reference = {k: Q(v) for k, v in read(BASE / "reference.json").items()}
    assert reference.keys() == available and all(reference[key] == 0 for key in
            ("diameter_D9_D9_0_0", "diameter_D9_E8_1_0_0"))
    ref_child = dict(reference, **dict.fromkeys(variables, 0))
    assert all(conic.value(form, ref_child) == 0
               for b in gram_rows for line in b["entries"] for form in line)
    assert all(conic.value(b["entries"][0][0], ref_child) >= 0 for b in wall_rows)

    child_input = dict(model, variables=model["variables"] + variables)
    CHILD.mkdir()
    write_child(child_input, extra, metadata, conic, base=BASE, child_dir=CHILD)
    frozen = conic.read_model(CHILD / "model.json")
    assert frozen == dict(child_input, metadata=metadata, blocks=model["blocks"] + extra)
    contract = gate.scientific_contract(frozen)
    assert contract["intrinsic_feature_coordinates"] == 26 and contract["all_feature_marginals_present"]
    counts = dict(variables=len(frozen["variables"]), equations=len(frozen["equations"]), cones=len(frozen["blocks"]))
    del frozen, model, child_input, parent_meta, registry, metadata
    gc.collect()
    conic.write_json(CHILD / "reference.json", ref_child)
    os.link(BASE / "objective.json", CHILD / "objective.json")
    pins = {name: gate.file_digest(ROOT / name) for name in sorted(sources)}
    conic.write_json(CHILD / "local_lifts.json", dict(status="QUARTET_AND_ENDPOINT_BESSEL_LOCAL_CONTROLS_PASSED",
        source_bindings=pins, selected_catalogue=selected, delta=delta, quartet_h8_control=proof["h8_control"],
        bessel_h8_control=bessel_proof["h8_control"], continuous_time=proof["continuous_time"],
        saved_point_prices=prices, reference_zero_mass_bessel_cones=len(gram_rows),
        parent_model_sha256=parent_sha, accepted_bounds_changed=False))
    conic.write_json(CHILD / "family.json", dict(family_id="fixed_nine_d9_quartets_and_endpoint_bessel",
        parameter_domain="All compact hyperbolic Coxeter nine-polytopes in the fixed-nine parent, all facet counts and labels, each endpoint cell and every transverse mark numbering.",
        uniform_lift_argument=NOTE, source_references=sorted(sources), implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD / "local_lifts.json").relative_to(ROOT)),
        moment_registry="The quartet rows use original moments. Actual endpoint monomials of degrees three and four extend the five original Bessel observables in each cell with a D9 endpoint.",
        rank_conditions_treatment="Four distinct transverse-mark facets use the same spherical endpoint frame. The genuine endpoint projections supply a common Gram determinant.",
        independence_status="The registered rows exclude the archived fixed-core time repair and both specified saved assignments."))
    with open(os.devnull, "w") as sink, redirect_stdout(sink):
        register(BASE / "model.json", CHILD / "model.json", CHILD)
    digest = gate.file_digest(CHILD / "model.json")
    gate.check_registered_input(digest, CHILD / "registration/result.json")
    registered = read(CHILD / "registration/result.json")
    assert registered["parent_input_sha256"] == parent_sha and registered["all_parent_constraints_retained"]
    conic.write_json(CHILD / "result.json", dict(status="REGISTERED_FIXED_H9_QUARTET_AND_ENDPOINT_BESSEL",
        model_sha256=digest, parent_model_sha256=parent_sha, **counts, added_variables=len(variables),
        added_quartet_cones=len(wall_rows), added_bessel_cones=len(gram_rows), added_equations=0,
        continuous_time=proof["continuous_time"], saved_point_prices=prices, accepted_bounds_changed=False))
    print("Registered D9 quartet and endpoint Bessel constraints", counts, flush=True)


if __name__ == "__main__":
    main()
