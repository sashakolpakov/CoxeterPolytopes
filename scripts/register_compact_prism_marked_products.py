"""Freeze the joint fixed-nine prism and marked-height constraints; verify an exact primal."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from check_compact_marked_height_products import price
from register_compact_tight_all_label_radius import CHILD as BASE, ROOT, full_replay, inherited_lock, read, register, write_child

CHILD = BASE.parent / "prismMarkedProducts1sdp"
NOTE = "research/global_formulation/compact_prism_marked_products.md"
PRODUCT_RECEIPT = ROOT / "results/compact_marked_height_products_20261226.json"
WIDTH_RECEIPT = ROOT / "results/compact_endpoint_prism_width_20261226.json"


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_endpoint_prism_width as width, compact_marked_height_products as products
    from research.global_formulation import conic, solver_gate as gate

    if CHILD.exists():
        raise FileExistsError(CHILD)
    parent_sha = gate.file_digest(BASE / "model.json")
    parent_registration = gate.check_registered_input(parent_sha, BASE / "registration/result.json")
    product_rc, width_rc = read(PRODUCT_RECEIPT), read(WIDTH_RECEIPT)
    assert product_rc["status"] == "EXACT_COMMON_MARKED_HEIGHT_PRODUCTS_PRICED"
    assert width_rc["status"] == "EXACT_H9_ENDPOINT_PRISM_TRANSVERSE_WIDTH_PRICING"
    assert parent_sha == product_rc["parent_model_sha256"] == width_rc["model_sha256"]
    assert product_rc["h8_control"]["factor_sign_checks"] == 1968
    sources = set(parent_registration["bound_artifacts"])
    for rc in (product_rc, width_rc):
        for name, digest in rc["source_sha256"].items():
            assert gate.file_digest(ROOT/name) == digest, name
            sources.add(name)
    sources.update([NOTE, str(Path(__file__).resolve().relative_to(ROOT)),
                    "scripts/register_compact_mixed_singleton_owners.py",
                    "scripts/verify_compact_endpoint_primal_and_price.py",
                    str(PRODUCT_RECEIPT.relative_to(ROOT)), str(WIDTH_RECEIPT.relative_to(ROOT)),
                    "research/global_formulation/compact_shared_wall_residuals.py",
                    "results/compact_shared_wall_prism_edges_20261226.json",
                    str((BASE/"reference.json").relative_to(ROOT)), str((BASE/"objective.json").relative_to(ROOT))])
    floors = {int(label): Q(proof["floor"]) for label, proof in width_rc["geometric_floors"].items()}
    assert floors.keys() == {4,5} and all(v>0 for v in floors.values())
    assert all(b["compulsory_points"]==18 and b["point_pairs"]==136 for b in width_rc["geometric_floors"].values())
    model = conic.read_model(BASE / "model.json")
    available = set(model["variables"])
    variables, widths = width.build(available, floors)
    heights = products.build(available)
    assert len(variables) == 10 and len(widths) == 5 and len(heights) == 2889
    old_ids = {b["name"] for b in model["blocks"]}
    rows = heights + widths
    row_ids = {b["name"] for b in rows}
    assert len(row_ids) == len(rows) and not row_ids.intersection(old_ids)
    metrics, kept = {}, None
    for name in ("smallRadius1", "reducedTime1"):
        directory = BASE/name
        raw, receipt = read(directory/"original_point.exact.json"), read(directory/"result.json")
        original = {k: Q(v) for k, v in raw.items()}
        point_sha = conic.digest_bytes(conic.canonical(raw))
        assert original.keys()==available and receipt["point_sha256"]==point_sha
        assert receipt["model_sha256"]==parent_sha and product_rc["known_points"][name]["point_sha256"]==point_sha
        new, geometry = width.deterministic_extension(original, floors)
        pricing = price(heights, original)
        for key in ("minimum", "negative"):
            assert Q(pricing[key])==Q(product_rc["known_points"][name][key])
        metrics[name] = dict(point_sha256=point_sha, prism=geometry, products=pricing)
        if name == "smallRadius1":
            assert point_sha==width_rc["point_sha256"]
            assert conic.canonical(geometry)==conic.canonical(width_rc["parent_pricing"])
            assert not geometry["extension_exists"] and pricing["negative"]==6
        else:
            assert pricing["negative"]==0 and geometry["extension_exists"]
            kept = new
    pins = {source: gate.file_digest(ROOT/source) for source in sorted(sources)}
    registry_name = "chosen_endpoint_prism_width_moments"
    parent_meta = model["metadata"]
    assert parent_meta["threshold"]==parent_meta["upper_dimension"]==9
    assert registry_name not in parent_meta["moment_coordinates"]
    registry = dict(parent_meta["moment_coordinates"], **{registry_name: [[[v],v] for v in variables]})
    meta = dict(parent_meta, actual_polytope_lift=NOTE, moment_coordinates=registry,
                uniform_strengthening_level=parent_meta["uniform_strengthening_level"]+1)
    skeleton = dict(model, variables=model["variables"]+variables)
    CHILD.mkdir()
    write_child(skeleton, rows, meta, conic, base=BASE, child_dir=CHILD)
    child = conic.read_model(CHILD/"model.json")
    assert child == dict(skeleton, blocks=model["blocks"]+rows, metadata=meta)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    counts = dict(variables=len(child["variables"]), equations=len(child["equations"]), cones=len(child["blocks"]))
    del model, parent_meta, meta, registry, skeleton, child
    gc.collect()
    reference = {k:Q(v) for k,v in read(BASE/"reference.json").items()}
    assert reference.keys()==available and all(reference[key]==0 for key in width.LABELS.values())
    conic.write_json(CHILD/"reference.json", dict(reference, **dict.fromkeys(variables, 0)))
    os.link(BASE/"objective.json", CHILD/"objective.json")
    conic.write_json(CHILD/"local_lifts.json", dict(status="PRISM_WIDTH_AND_MARKED_HEIGHT_LOCAL_CONTROLS_PASSED",
        source_bindings=pins, h8_factor_regression=product_rc["h8_control"], geometric_prism_controls=width_rc["geometric_floors"],
        exact_parent_prices=metrics, fixed_scope_dimension=9, accepted_bounds_changed=False))
    conic.write_json(CHILD/"family.json", dict(family_id="fixed_nine_endpoint_prism_and_common_marked_heights",
        parameter_domain="Every actual compact H9 chamber admitted by the fixed-nine parent, with all endpoint cells, numbered spherical links, labels and facet counts.",
        uniform_lift_argument=NOTE, source_references=sorted(sources), implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="Common containment products use the existing marked-frame moments. Two chosen-endpoint events split the total tube moments into three PSD summands.",
        rank_conditions_treatment="Both ends and all walls use one selected transverse mark. The prism's compulsory points lie in one tube. Rank-one total moments force unique summands with specified masses.",
        independence_status="The small-radius parent point violates each added family. The larger-radius point admits a rational extension checked against the full frozen child."))
    with open(os.devnull,"w") as sink, redirect_stdout(sink):
        register(BASE/"model.json", CHILD/"model.json", CHILD)
    digest = gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest, CHILD/"registration/result.json")
    check = read(CHILD/"registration/result.json")
    assert check["parent_input_sha256"]==parent_sha and check["all_parent_constraints_retained"]
    child = conic.read_model(CHILD/"model.json")
    methods = full_replay(child, kept)
    assert sum(methods.values()) == counts["cones"]
    point_digest = conic.digest_bytes(conic.canonical(kept))
    assert gate.file_digest(CHILD/"model.json")==digest
    dest = CHILD/"reducedTime1"
    dest.mkdir()
    conic.write_json(dest/"original_point.exact.json", kept)
    conic.write_json(dest/"result.json", dict(status="EXACT_FULL_FIXED_H9_PRISM_MARKED_PRODUCTS_SDP_FEASIBLE",
        model_sha256=digest, point_sha256=point_digest, parent_point_sha256=metrics["reducedTime1"]["point_sha256"],
        law=read(BASE/"reducedTime1/result.json")["law"], methods=methods, **counts,
        added_constraints=metrics["reducedTime1"], accepted_bounds_changed=False))
    conic.write_json(CHILD/"result.json", dict(status="REGISTERED_FIXED_H9_PRISM_MARKED_PRODUCTS", **counts,
        model_sha256=digest, parent_model_sha256=parent_sha, added_variables=len(variables), added_cones=len(rows),
        small_radius_parent_has_no_extension=True, exact_feasible_point=str(dest.relative_to(ROOT)),
        accepted_bounds_changed=False))
    print("Registered prism and common marked products; entire exact feasible point verified", counts, flush=True)


if __name__ == "__main__":
    main()
