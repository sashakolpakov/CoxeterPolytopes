"""Register the dimension-nine comparison, including marked facet subdivisions."""
from argparse import ArgumentParser
import ast
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]


def replay_marked_pieces(receipt, summary, pieces):
    """Reproduce the exact saved bytes in the original command's bundle order."""
    assert receipt["command"][0] == str(Path(pieces.__file__).resolve().relative_to(ROOT))
    parser = ArgumentParser(allow_abbrev=False)
    parser.add_argument("--parent", required=True, type=Path)
    parser.add_argument("--height", required=True, type=int)
    parser.add_argument("--output", required=True)
    parser.add_argument("--bundle", required=True, action="append", nargs="+")
    parser.add_argument("--freeze-last", action="store_true")
    original = parser.parse_args(receipt["command"][1:])
    assert original.output == summary["output"]
    bundles = [(int(threshold), *(ROOT / path for path in paths))
               for threshold, *paths in original.bundle]
    # The historical versions list sorts the logs, whereas completed_pieces
    # records their insertion order. Reopen the original frozen archives.
    actual = pieces.project(ROOT / original.parent, original.height, bundles)
    reproduced = (json.dumps(actual, sort_keys=True, indent=2) + "\n").encode()
    assert reproduced == (ROOT / original.output).read_bytes()
    return actual


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("run under the serial watchdog with assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--parent", type=Path, required=True)
    p.add_argument("--role", choices=("lp", "sdp"), required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--predecessor", default="retained",
                   help="name of the registered parent pair at this dimension")
    p.add_argument("--scope", type=Path, required=True)
    p.add_argument("--marked", type=Path)
    p.add_argument("--five", type=Path)
    p.add_argument("--five-control", type=Path)
    p.add_argument("--six", type=Path)
    p.add_argument("--six-control", type=Path)
    p.add_argument("--seven", type=Path, required=True)
    p.add_argument("--eight", type=Path, required=True)
    p.add_argument("--seven-control", type=Path, required=True)
    p.add_argument("--eight-control", type=Path, required=True)
    p.add_argument("--check-only", action="store_true")
    args = p.parse_args()
    if not re.fullmatch(r"[a-z][a-z0-9]+", args.name):
        raise ValueError("choose a new short model name")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate, strengthening
    from research.global_formulation import compact_wall_model as model
    from research.global_formulation.compact_distance_coupling import verify_lower
    from run_compact_distance_model import register
    import check_compact_energy_scope as energy
    import check_compact_radius6 as six
    import check_compact_radius_upper as high
    import check_compact_radius7 as seven
    import check_compact_radius8 as eight
    import check_compact_wall_scope as wall

    base = args.parent.resolve()
    assert base.is_relative_to(ROOT/"results")
    if not re.fullmatch(r"[a-z][a-z0-9]+", args.predecessor):
        raise ValueError("bad predecessor name")
    source = base/(args.predecessor+args.role)
    folder = base/(args.name+args.role)
    assert args.check_only or not folder.exists()
    sdp = args.role == "sdp"

    def key(path):
        return str(Path(path).resolve().relative_to(ROOT))

    def read(path):
        return json.loads(path.read_bytes())

    n = read(base/"scope.json")["dimension"]
    assert n == 9
    gate.check_registered_input(gate.file_digest(source/"model.json"), source/"registration/result.json")
    inputs = [key(__file__), model.DESCRIPTION, "research/global_formulation/compact_wall_model.py",
              "scripts/check_compact_wall_scope.py", "scripts/check_compact_wall_example.py",
              key(energy.__file__), key(seven.__file__), key(eight.__file__),
              "scripts/check_compact_wall_cover.py", "data/known_examples/bugaenko_compact_h8.json",
              "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
              key(base/"scope.json")]
    # Every proof note available for the covered version is bound by name.
    # Later supplementary notes do not alter an earlier frozen registration.
    notes = sorted((ROOT/model.DESCRIPTION).parent.glob("*.md"))
    assert {"README.md", "radius.md", "coverage.md", "endpoints.md", "simple_pair.md",
            "projections.md"} <= {f.name for f in notes}
    inputs.extend(map(key, notes))
    inputs.extend("research/global_formulation/"+f for f in (
        "compact_projection.md", "compact_native_fork.md", "compact_small_side.md",
        "compact_terminal_distances.md", "compact_marked_wall.md", "compact_wall_prices.md",
        "compact_face_distances.md", "compact_distance_marginals.md", "compact_distance_paths.md"))
    inputs.extend(key(source/f) for f in ("model.json", "objective.json", "reference.json",
                                          "registration/result.json", "lower.json"))
    inputs.extend(read(source/"family.json")["implementation_modules"])
    # Bind the original endpoint support calculation as well as its written
    # derivation. The parent family keeps its historical registration.
    endpoint = ROOT/"results/compact_scalesupp2_20261223.json"
    scale = read(endpoint)
    assert scale["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert scale["command"] == ["scripts/check_compact_scale_support.py"]
    assert scale["checker_sha256"] == gate.file_digest(ROOT/scale["command"][0])
    direct = ast.literal_eval(scale["stdout"].splitlines()[0].removeprefix("bindings "))
    assert all(gate.file_digest(ROOT/k) == digest for k, digest in direct.items())
    assert f"endpoint band {n} 6 supports rejected" in scale["stdout"]
    inputs.extend([key(endpoint), *scale["command"], *direct])

    # This separate local test is a regression for the continuation argument.
    # The complete family cover must stand on its own.
    orth = ROOT/"results/compact_orth2_20261223.json"
    sample = read(orth)
    assert sample["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert sample["command"] == ["scripts/check_compact_orthogonal_extension.py"]
    assert sample["checker_sha256"] == gate.file_digest(ROOT/sample["command"][0])
    assert "Squared margin exceeds 0.382583" in sample["stdout"]
    inputs.extend([key(orth), *sample["command"]])

    def audit(path, module):
        receipt = read(path)
        assert receipt["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
        assert receipt["command"][0] == key(module.__file__)
        assert receipt["checker_sha256"] == gate.file_digest(ROOT/receipt["command"][0])
        report = json.loads(receipt["stdout"])
        assert report["status"] == "FULL_FAMILY_COVERAGE"
        inputs.append(key(path))
        return receipt, report

    def check_radius(path, dimension, control, target):
        # Reconstruct each reduction with the elementary rank prices that
        # belong to that version. The larger tables are separate domains.
        source = wall if target in (7500, 7900) else (seven if dimension == 7 else eight)
        if dimension == 6:
            source = six
        if target > {5: 4480, 6: 7150, 7: 8000, 8: 8500}[dimension]:
            source = high
            inputs.append(key(high.__file__))
        receipt, report = audit(path, source)
        archive = ROOT/report["archive"]
        assert gate.file_digest(archive) == report["archive_sha256"]
        logs = [ROOT/k for k in receipt["command"][1:] if k in report["ledgers"]]
        assert len(logs) == len(report["ledgers"])
        inputs.extend([key(control), key(archive), *map(key, logs)])
        if source is high:
            actual = high.project(dimension, target, logs, archive)
        elif source is wall:
            actual = wall.project(dimension, target, report["floor7_per_1000"], logs, archive)
        else:
            actual = source.project(target, logs, archive)
        assert actual == {k: v for k, v in report.items() if k not in ("archive", "archive_sha256")}
        assert actual["dimension"] == dimension and actual["energy_per_10000"] == target
        return energy.control(control, actual["inputs"])

    _, report = audit(args.scope, energy)
    table = energy.replay(report)
    assert table["dimension"] == n and table["height_per_1000"] <= 420
    inputs.extend(table.get("smaller_faces", {}))
    import check_compact_marked_union as union
    import check_compact_marked_pieces as pieces
    inputs.extend(pieces.source_files())

    def check_lifts(version):
        control = ROOT/version["control"]
        files = wall.archived_hashes(ROOT/version["archive"])
        seen = energy.control(control, files)
        assert seen == version.get("positive_lifts", version.get("lifts"))
        union.lifts(control, files, seen)
        lines = read(control)["stdout"].splitlines()
        for filename, pattern in (
            ("turn_projection.hpp", r"HULL_LIFT 328 axes 328 bands [1-9]\d* rows"),
            ("known_frontier.hpp", r"FRONTIER_LIFT 41 vertices 123 kept 328 edges 2 saturated [1-9]\d* rows"),
        ):
            if wall.HERE+filename in files:
                assert sum(bool(re.fullmatch(pattern, row)) for row in lines) == seen
        # Test the checks available at the date of this frozen version.
        # A feature must carry its own positive control if present.
        import gzip
        source_text = json.loads(gzip.decompress((ROOT/version["archive"]).read_bytes()))
        regression = source_text.get(wall.HERE+"example.hpp", "") + source_text.get(wall.HERE+"facet.hpp", "")
        for pattern in (
            r"DIAMETER_LIFT 41 vertices 123 distances floor [1-9]\d*",
            r"GALE_HEIGHT_LIFT [1-9]\d* prices",
            r"TURN_FOREST_LIFT [1-9]\d* tests [1-9]\d* rejected",
            r"RELEASE_LIFT [1-9]\d* tested [1-9]\d* shadows",
            r"FACET_ORDER_LIFT [1-9]\d* pairs",
            r"FACET_RAY_LIFT [1-9]\d* prices",
            r"SHARED_RETURN_LIFT 328 lifts [1-9]\d* frames [1-9]\d* rows [1-9]\d* original",
            r"GALE_PROJECTED_LIFT [1-9]\d* projections [1-9]\d* contact bounds",
            r"REVERSE_TURN_LIFT [1-9]\d* pairs [1-9]\d* chords [1-9]\d* original intervals",
            r"ORIGINAL_FORK_LIFT 420/1000 and 3 other domains",
            r"DIRECTION_SUPPORT_LIFT 328 tests [1-9]\d* choices [1-9]\d* common rows",
            r"PENDING_STEP_LIFT 6 sets [1-9]\d* frames [1-9]\d* rows",
            r"RESTORED_TURN_LIFT [1-9]\d* actual bounds",
            r"JOINT_STEP_LIFT [1-9]\d* edges [1-9]\d* rows",
            r"STRICT_CONTACT_LIFT [1-9]\d* observed 9 null 135 retained",
            r"CORNER_EXIT_LIFT [1-9]\d* sets [1-9]\d* trials",
            r"EARLIER_TURN_LIFT [1-9]\d* frames [1-9]\d* splits",
            r"RETAINED_PAIR_LIFT [1-9]\d* prices [1-9]\d* multiple",
            r"EXIT_CONTACT_LIFT [1-9]\d* diagrams [1-9]\d* rows [1-9]\d* disjoint intervals",
            r"FRAME_PRICE_LIFT [1-9]\d* tests",
            r"E8_TUBE_LIFT 2 vertices 6 exterior walls [1-9]\d* rows [1-9]\d* short-edge checks [1-9]\d* original rows",
            r"FORK_EDGE_LIFT [1-9]\d* D7 rows 9 D8 comparisons",
            r"E8_EDGE_LIFT [1-9]\d* measured lengths 1 label gap 2 second-end comparisons",
        ):
            if pattern.split()[0]+" " in regression:
                assert sum(bool(re.fullmatch(pattern, line)) for line in lines) == seen
        # The generic scope reader handles the projected dimension.
        # Check the separate original-wall premise in the dimension-nine
        # registration, bound to the very same verified marked table.
        for name in version["logs"]:
            receipt = read(ROOT/name)
            opts = dict(x.split("=", 1) for x in receipt["command"][2:])
            five = bool(re.search(r"^dimension 5 energy ", receipt["stdout"], re.M))
            used = ("ORIGINAL_FORK_LIFT " in regression and five
                    and opts.get("near") == "1" and opts.get("fold") == "1")
            note = "ORIGINAL H9 WALL HEIGHT 420/1000 ON D4 SECTION"
            seen_notes = receipt["stdout"].splitlines().count(note)
            if used:
                assert table["dimension"] == 9 and table["height_per_1000"] <= 420
                assert seen_notes == len(receipt["command"][1].split(","))
                assert note in source_text[wall.HERE+"cover.cpp"]
            else:
                assert seen_notes == 0
        inputs.extend([version["archive"], version["control"], *version["logs"]])
        counts.append(seen)

    if table.get('incident'):
        inputs.append(key(high.__file__))
    counts = [check_radius(args.seven, 7, args.seven_control, 10*table["floor7_per_1000"]),
              check_radius(args.eight, 8, args.eight_control, table["floor8_per_10000"])]
    if table.get("floor5_per_1000", 448) > 448:
        assert args.five and args.five_control
        counts.append(check_radius(args.five, 5, args.five_control, 10*table["floor5_per_1000"]))
    if table.get("floor6_per_1000", 597) > 597:
        assert args.six and args.six_control
        inputs.append(key(six.__file__))
        counts.append(check_radius(args.six, 6, args.six_control, 10*table["floor6_per_1000"]))
    if table.get("height_per_1000", 550) < 550:
        assert args.marked
        import check_compact_marked_scope as marked
        inputs.extend([key(high.__file__), key(marked.__file__)])
        receipt, summary = audit(args.marked, pieces)
        data = ROOT/summary["output"]
        assert union.location(data) == summary["output"] and gate.file_digest(data) == summary["sha256"]
        assert summary["output"] == receipt["command"][receipt["command"].index("--output")+1]
        actual = replay_marked_pieces(receipt, summary, pieces)
        inputs.extend(actual["receipts"])
        assert actual["status"] == summary["status"] and not actual["uncovered"]
        assert actual["dimension"] == summary["dimension"] == n
        assert actual["height_per_1000"] == summary["height"] == table["height_per_1000"]
        assert actual["cases"] == summary["cases"] == summary["local"] + summary["ridge"]
        assert len(actual["covered"]) == summary["local"]
        assert len(actual["ridge_prices"]) == summary["ridge"]
        inputs.append(key(data))
        for version in actual["versions"]:
            check_lifts(version)
        assert actual["floor7_per_1000"] <= table["floor7_per_1000"]
        assert actual["floor8_per_10000"] <= table["floor8_per_10000"]
    for version in table["versions"]:
        check_lifts(version)
    count = min(counts)
    if sdp and not args.check_only:
        inputs.append(key(base/(args.name+"lp")/"model.json"))
    inputs = list(dict.fromkeys(inputs))

    def bind():
        return {k: gate.file_digest(ROOT/k) for k in inputs}

    before = bind()
    parent = conic.read_model(source/"model.json")
    old = {k: Q(x) for k, x in read(source/"reference.json").items()}
    objective = {k: Q(x) for k, x in read(source/"objective.json").items()}
    conic.check_point(parent, old)
    previous = Q(read(source/"lower.json")["bound"])
    assert 1-conic.value(objective, old) == previous >= Q(9, 10)
    verify_lower(parent, n, read(source/"lower.json"))
    for ledger in table["ledgers"]:
        options = dict(arg.split("=") for arg in read(ROOT/ledger)["command"][2:])
        prior = int(options.get("prior", 0))
        near = int(options.get("near", 0))
        if near:
            assert table["centre"] == "near_diameter" and table["energy_per_10000"] == 10000
            floor = Q(energy.ambient_floor(n, near), 10000)
            # The parent is verified for arbitrary strict interior centres.
            assert previous >= Q(energy.ambient_floor(n, 0), 10000)
            assert floor < 1-(n/((n+1)/(1-previous)-1))**2
        else:
            floor = previous
        if int(options.get("fold", 0)):
            # A face floor is justified only by a prior proof on that same
            # incident type and a containing region. energy.replay has
            # already reconstructed that chain for each completed proof.
            assert 0 <= prior < int(options["energy"]) <= 10000
        else:
            assert 0 <= Q(prior, 10000) <= floor
    P, lower = model.build(parent, n, sdp, table)
    assert P["metadata"]["intrinsic_feature_coordinates"] == 26
    assert len(P["blocks"]) == len(parent["blocks"])+3
    assert len({b["name"] for b in P["blocks"]}) == len(P["blocks"])
    assert P["variables"] == parent["variables"]
    separation = {b["name"]: conic.value(b["entries"][0][0], old)
                  for b in P["blocks"][len(parent["blocks"]):]}
    bound = lower["bound"]
    changed = f"opposite_distance_{table['energy_per_10000']}_0_0"
    assert separation[changed] == previous-bound < 0
    point = model.raise_energy(old, n, previous, bound)
    assert 1-conic.value(objective, point) == bound
    check = conic.check_point(P, point)
    direct_scale = model.scale_certificate(P, lower)
    assert direct_scale["strict_feasibility_excluded"] == (bound == 1)
    digest = check["candidate_sha256"]
    print("exact model", n, args.role, bound, "attainment", digest, flush=True)
    del check, parent
    gc.collect()
    assert bind() == before
    if args.check_only:
        return
    extra = None
    if sdp:
        lp = conic.read_model(base/(args.name+"lp")/"model.json")
        extra = strengthening.compare_and_test(lp, P, None)
        del lp
    folder.mkdir()
    for k, doc in (("model", P), ("objective", objective), ("lower", lower), ("reference", point)):
        conic.write_json(folder/(k+".json"), doc)
    conic.write_json(folder/"local_lifts.json", dict(
        status="WALL_PRICE_LIFT_PASSED", source_bindings=before, exact_lp_retention=extra,
        old_point_excluded=separation, local_cases=table["cases"], positive_controls=count,
        lower_certificate_replayed=True, independent_source_review="pending"))
    conic.write_json(folder/"family.json", dict(
        family_id=f"compact_{n}_{args.name}_{args.role}",
        parameter_domain=f"All compact chambers in dimension {n}. All finite labels and disjoint distances.",
        uniform_lift_argument=(key((ROOT/model.DESCRIPTION).parent/"projections.md")
            if table.get("centre") else model.DESCRIPTION), source_references=inputs,
        moment_registry="The original marked vertex, all rank events and their original energy slots.",
        implementation_modules=inputs, local_lift_receipt=key(folder/"local_lifts.json"),
        rank_conditions_treatment="Exact retention of the parent at fixed dimension, no rank restriction on moments.",
        independence_status=f"Original-array minimum raised from {previous} to {bound}. Geometric source review pending."))
    register(source/"model.json", folder/"model.json", folder)
    frozen = conic.read_model(folder/"model.json")
    verify_lower(frozen, n, read(folder/"lower.json"))
    scaled = model.scale_certificate(frozen, read(folder/"lower.json"))
    assert direct_scale == scaled
    conic.write_json(folder/"scaled.json", scaled)
    replay = {k: Q(x) for k, x in read(folder/"reference.json").items()}
    assert conic.check_point(frozen, replay)["candidate_sha256"] == digest
    assert 1-conic.value({k: Q(x) for k, x in read(folder/"objective.json").items()}, replay) == bound
    assert before == bind()
    conic.write_json(folder/"result.json", dict(
        status="EXACT_MINIMUM_VERIFIED", dimension=n, role=args.role, minimum=bound,
        attaining_point_for_upper=digest, lower_certificate=gate.file_digest(folder/"lower.json"),
        original_sha256=gate.file_digest(folder/"model.json"), accepted_bounds_changed=False,
        scaled_sha256=gate.file_digest(folder/"scaled.json"),
        external_review="pending", native_solver_invoked=False))


if __name__ == "__main__":
    main()
