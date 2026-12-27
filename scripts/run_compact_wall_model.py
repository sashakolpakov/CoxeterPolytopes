"""Freeze a compact distance model only after full wall coverage and positive controls."""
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
    p.add_argument("--seven", type=Path, required=True)
    p.add_argument("--eight", type=Path)
    p.add_argument("--control", type=Path, required=True)
    p.add_argument("--check-only", action="store_true")
    args = p.parse_args()
    if not re.fullmatch(r"[a-z][a-z0-9]+", args.name):
        raise ValueError("choose a new short model name")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate, strengthening
    from research.global_formulation import compact_wall_model as model
    from research.global_formulation.compact_distance_coupling import verify_lower
    from run_compact_distance_model import register
    from check_compact_wall_scope import project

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
    assert n in (9, 10)
    gate.check_registered_input(gate.file_digest(source/"model.json"), source/"registration/result.json")
    inputs = [key(__file__), model.DESCRIPTION, "research/global_formulation/compact_wall_model.py",
              "scripts/check_compact_wall_scope.py", "scripts/check_compact_wall_example.py",
              "scripts/check_compact_wall_cover.py", "data/known_examples/bugaenko_compact_h8.json",
              "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
              key(base/"scope.json")]
    # Every proof note available for the covered version is bound by name.
    # Later supplementary notes do not alter an earlier frozen registration.
    notes = sorted((ROOT/model.DESCRIPTION).parent.glob("*.md"))
    assert {"README.md", "radius.md", "coverage.md", "endpoints.md", "simple_pair.md"} <= {f.name for f in notes}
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

    def check_table(path, dimension):
        receipt = read(path)
        assert receipt["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
        assert receipt["command"][0] == "scripts/check_compact_wall_scope.py"
        report = json.loads(receipt["stdout"])
        archive = ROOT/report["archive"]
        assert gate.file_digest(archive) == report["archive_sha256"]
        logs = [ROOT/k for k in report["ledgers"]]
        inputs.extend([key(path), key(archive), *map(key, logs)])
        actual = project(dimension, report["energy_per_10000"], report["floor7_per_1000"], logs,
                         snapshot_source=archive)
        assert all(v == report[k] for k, v in actual.items())
        assert actual["status"] == "FULL_FAMILY_COVERAGE"
        return actual

    seven = check_table(args.seven, 7)
    assert seven["energy_per_10000"] == 7500
    if args.eight is not None:
        assert check_table(args.eight, 8)["energy_per_10000"] == 7900
    table = check_table(args.scope, n)
    for ledger in table["ledgers"]:
        options = dict(arg.split("=") for arg in read(ROOT/ledger)["command"][2:])
        assert int(options.get("b8", 6975)) <= (7900 if args.eight else 7500)
    control = read(args.control)
    assert control["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert control["command"] == ["scripts/check_compact_wall_example.py"]
    assert control["checker_sha256"] == gate.file_digest(ROOT/control["command"][0])
    messages = control["stdout"].splitlines()
    meta, = (json.loads(s) for s in messages if s.startswith('{"input_sha256"'))
    assert meta["input_sha256"] == table["inputs"]
    example, = (s.split() for s in messages if s.startswith("inputs "))
    assert example[1:] == [gate.file_digest(ROOT/f) for f in (
        "data/known_examples/bugaenko_compact_h8.json",
        "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "scripts/check_compact_wall_example.py")]
    assert any(s.startswith("H8 midpoint optimal,") for s in messages)
    assert any(s.startswith("strictly dominated vertices 38 ") for s in messages)
    count = sum(msg.startswith("POSITIVE_LIFT ") for msg in messages)
    assert count >= 2 and messages[-1] == f"distinct actual farthest vertices {count}"
    inputs.append(key(args.control))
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
        uniform_lift_argument=model.DESCRIPTION, source_references=inputs,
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
