"""Register D9 second-edge support, complementary-face identities and marginal envelopes."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import gc
import os
import sys

from check_compact_marked_height_products import price as scalar_prices
from register_compact_quartet_bessel import CHILD as BASE, ROOT, bind_receipt, inherited_lock, read, register, write_child

CHILD = BASE.parent / "endpointSupport1sdp"
SUPPORT = ROOT / "results/compact_bessel_support_20261226.json"
FOURTH = ROOT / "results/compact_axial_fourth_envelope_20261226.json"
ENVELOPE = ROOT / "results/compact_axial_envelope_rows_20261226.json"


def h8_control():
    import check_compact_wall_example as fixture

    field, _, dot, walls, gram, stars, rays, norm, _ = fixture.example()
    pythagorean = edges = 0
    for p, opposite in ((32,33), (33,32)):
        root = stars[p]
        A = [[gram[i][j] for j in root] for i in root]
        C = fixture.inverse(A, field)
        for i in range(8):
            keep = [k for k in range(8) if k != i]
            retained = {root[k] for k in keep}
            neighbor, = [j for j,s in enumerate(stars) if j != p and retained.issubset(s)]
            S = fixture.inverse([[A[k][j] for j in keep] for k in keep], field)
            step = -dot(rays[p],rays[neighbor])
            for q in range(41):
                heights = [-dot(rays[q], walls[j]) for j in root]
                time = -dot(rays[p],rays[q])
                scale = norm[p] / (time*time)
                dual = sum(C[i][k]*heights[k] for k in range(8))
                x2 = scale * dual*dual / C[i][i]
                u = scale * norm[q]
                z = scale * sum(heights[k]*S[a][b]*heights[j]
                                for a,k in enumerate(keep) for b,j in enumerate(keep))
                assert dual.sign() >= 0 and (1-x2).sign() >= 0
                assert x2 == 1-u-z and x2*x2 == (1-u-z)*(1-u-z)
                assert u*x2 == u-u*u-u*z
                pythagorean += 1
                if q == opposite:
                    # x >= tanh(L_i/2), with positive denominators and x >= 0.
                    assert ((1+x2)*(1+x2)*norm[p]*norm[neighbor]
                            - (1-x2)*(1-x2)*step*step).sign() >= 0
                    edges += 1
    assert pythagorean == 656 and edges == 16
    return dict(oriented_complementary_projection_controls=pythagorean, actual_edge_support_comparisons=edges,
                diameter_vertices=[32,33], all_fixture_vertices=41)


def local_prices(equations, blocks, point):
    from flint import fmpq_mat
    from research.global_formulation import conic

    data = {}
    for block in blocks:
        matrix = block["entries"]
        # 0,4,5 are the (1,x,y) block of (1,r,a,b,x,y).
        negative = {}
        for size in range(1,4):
            for axes in combinations((0,4,5),size):
                minor = fmpq_mat([[str(conic.value(matrix[i][j],point)) for j in axes] for i in axes])
                value = minor.det()
                if value < 0:
                    negative[",".join(map(str,axes))] = str(value)
        data[block["name"]] = negative
    residuals = {name:conic.value(expr,point) for name,expr in equations.items()}
    return dict(negative_principal_minors=data, equality_residuals=residuals)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_axial_envelope_rows as envelopes
    from research.global_formulation import compact_endpoint_support as support, conic, solver_gate as gate

    if CHILD.exists():
        raise FileExistsError(CHILD)
    digest = gate.file_digest(BASE / "model.json")
    parent = gate.check_registered_input(digest, BASE / "registration/result.json")
    sources = set(parent["bound_artifacts"])
    pricing = bind_receipt(SUPPORT, "EXACT_FIXED_NINE_BESSEL_SUPPORT_PRICING", sources, gate)
    fourth = bind_receipt(FOURTH, "EXACT_D9_SHARP_MARGINAL_FOURTH_ENVELOPES", sources, gate)
    envelope_proof = bind_receipt(ENVELOPE, "EXACT_D9_AXIAL_ENVELOPE_SCALAR_ROWS", sources, gate)
    assert pricing["model_sha256"] == fourth["model_sha256"] == envelope_proof["model_sha256"] == digest
    assert fourth["excluded_marginals"] == ["axial6"]
    k = support.LOWER
    assert k == Q(pricing["prices"]["lower_second_axis"]) and 0 < k < 1
    assert 4*k*k*79 < 64*(1+k*k)**2
    h8 = h8_control()
    model = conic.read_model(BASE / "model.json")
    available = set(model["variables"])
    equations, blocks = support.build(available)
    envelope_rows = envelopes.build(available, fourth)
    assert len(envelope_rows) == 72 and len(blocks) == 2 and len(equations) == 6
    assert all(len(row["entries"]) == 6 for row in blocks)
    extra = blocks + envelope_rows
    names = {row["name"] for row in extra}
    meta = model["metadata"]
    assert meta["threshold"] == meta["upper_dimension"] == 9
    assert len(names) == len(extra) and names.isdisjoint(b["name"] for b in model["blocks"])
    assert equations.keys().isdisjoint(meta["equality_labels"])
    samples = {}
    for name in ("isotropicSpread1", "isotropicFaceAtoms1"):
        folder = BASE / name
        raw = read(folder / "original_point.exact.json")
        receipt = read(folder / "result.json")
        point_sha = conic.digest_bytes(conic.canonical(raw))
        assert point_sha == receipt["point_sha256"] and digest == receipt["model_sha256"]
        point = {key:Q(value) for key,value in raw.items()}
        assert point.keys() == available
        probe = local_prices(equations, blocks, point)
        signed = probe["negative_principal_minors"]
        assert len(signed["endpoint_bessel_D9_D9_second_axis_interval"]) == 3
        assert not signed["endpoint_bessel_D9_E8_1_second_axis_interval"]
        if name == "isotropicSpread1":
            assert pricing["point_sha256"] == point_sha
            original = pricing["prices"]["first_negative_minors"]
            expected = sorted(Q(x["determinant"]) for x in original if
                              x["block"] == "diameter_second_edge_lower*diameter_unit_upper")
            assert expected == sorted(Q(v) for v in signed["endpoint_bessel_D9_D9_second_axis_interval"].values())
        row_prices = scalar_prices(envelope_rows, point)
        if name == "isotropicFaceAtoms1":
            assert fourth["point_sha256"] == point_sha == envelope_proof["point_sha256"]
            assert row_prices["negative"] == 1
            assert conic.canonical(row_prices["negative_prices"]) == conic.canonical(envelope_proof["negative_prices"])
        samples[name] = dict(point_sha256=point_sha, support=probe, envelopes=row_prices)
        sources.update(str((folder / f).relative_to(ROOT)) for f in ("result.json","original_point.exact.json"))
        del raw, point
    preservation = gate.scientific_contract(model)
    assert preservation["intrinsic_feature_coordinates"] == 26
    reference = {key:Q(value) for key,value in read(BASE / "reference.json").items()}
    assert all(conic.value(expr,reference) == 0 for expr in equations.values())
    assert all(conic.value(expr,reference) == 0 for b in blocks for row in b["entries"] for expr in row)
    assert all(conic.value(b["entries"][0][0],reference) >= 0 for b in envelope_rows)

    child_input = dict(model, equations=model["equations"] + list(equations.values()))
    metadata = dict(meta, actual_polytope_lift=support.NOTE,
                    equality_labels=meta["equality_labels"] + list(equations),
                    uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    CHILD.mkdir()
    write_child(child_input, extra, metadata, conic, base=BASE, child_dir=CHILD)
    frozen = conic.read_model(CHILD / "model.json")
    assert frozen == dict(child_input, metadata=metadata, blocks=model["blocks"] + extra)
    assert gate.scientific_contract(frozen)["intrinsic_feature_coordinates"] == 26
    counts = dict(variables=len(frozen["variables"]), equations=len(frozen["equations"]), cones=len(frozen["blocks"]))
    del model, frozen, child_input, metadata, meta
    gc.collect()
    for f in ("reference.json","objective.json"):
        os.link(BASE / f, CHILD / f)
    sources.update([support.NOTE, "research/global_formulation/compact_endpoint_bessel.py",
                    "research/global_formulation/compact_diameter_transverse_mark.py",
                    "research/global_formulation/compact_transverse_neighbour_cut.py",
                    str(Path(support.__file__).relative_to(ROOT)), str(Path(envelopes.__file__).relative_to(ROOT)),
                    "scripts/check_compact_wall_example.py","scripts/check_compact_marked_height_products.py",
                    "scripts/register_compact_quartet_bessel.py","scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
                    "data/known_examples/bugaenko_compact_h8.json", str(Path(__file__).resolve().relative_to(ROOT))])
    for f in ("model.json","registration/result.json","local_lifts.json","reference.json","objective.json"):
        sources.add(str((BASE / f).relative_to(ROOT)))
    pins = {name:gate.file_digest(ROOT / name) for name in sorted(sources)}
    conic.write_json(CHILD / "local_lifts.json",dict(status="ENDPOINT_SUPPORT_AND_PROJECTION_REGRESSIONS_PASSED",
        source_bindings=pins, dimension=9, h8_control=h8, second_axis_lower=k, squared_tangent_floor=Q(64,79),
        support_and_envelope_prices=samples, marginal_envelope_receipt=str(ENVELOPE.relative_to(ROOT)),
        parent_model_sha256=digest, accepted_bounds_changed=False))
    conic.write_json(CHILD / "family.json",dict(family_id="fixed_nine_endpoint_support_and_projection_moments",
        parameter_domain="Every compact nine-dimensional chamber in the parent, all orders, facet counts and labelled transverse types, and both diameter orientations at a D9 endpoint.",
        uniform_lift_argument=support.NOTE, source_references=sorted(sources), implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD / "local_lifts.json").relative_to(ROOT)),
        moment_registry="All new equations and cones use existing endpoint, marked-face and Bessel coordinates.",
        rank_conditions_treatment="The same unit dual edge and its complementary wall span decompose the same tangent vector. Sharp fourth-moment envelopes use the common endpoint marginals.",
        independence_status="The support block rejects both saved isotropic points. The original marginal envelopes also reject the saved face-atom repair."))
    with open(os.devnull,"w") as sink, redirect_stdout(sink):
        register(BASE / "model.json", CHILD / "model.json", CHILD)
    child_sha = gate.file_digest(CHILD / "model.json")
    gate.check_registered_input(child_sha, CHILD / "registration/result.json")
    actual = read(CHILD / "registration/result.json")
    assert actual["all_parent_constraints_retained"] and actual["parent_input_sha256"] == digest
    conic.write_json(CHILD / "result.json",dict(status="REGISTERED_FIXED_H9_ENDPOINT_SUPPORT",
        model_sha256=child_sha, parent_model_sha256=digest, **counts, added_variables=0, added_support_cones=len(blocks),
        added_marginal_envelopes=len(envelope_rows), added_equations=len(equations), accepted_bounds_changed=False))
    print("Registered D9 endpoint support, projection moments and marginal envelopes",counts,flush=True)


if __name__ == "__main__":
    main()
