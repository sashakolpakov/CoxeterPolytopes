"""Run the manuscript's Lean checks serially or verify their published execution records."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
GUARD = "scripts/run_bounded_research_check_20261018.py"
COMPILE = "scripts/run_lean_batches_signal_safe_20261018.py"
AUDIT = "scripts/audit_existing_lean_module_20261024.py"
GRAPH = "CoxeterProofs.ConstraintGraph"
MODULES = {
    "certificate": GRAPH + "Certificate",
    "catalogue": GRAPH + "Replay",
    "dimension": GRAPH + "Dimension",
    "incidence": "CoxeterProofs.LPCornerIncidence",
}
PINNED = {
    "results/existing_proof_arithmetic15_energy_master01_20261118/catalogue.json":
        "2e1f2efb7fa254ce81b953ad86bb1ef87704f91097b7d59eb1fcd3a7ff1fc558",
    "repro/lp_dimension_bounds/disjoint_supports.json":
        "5a8a96974434046a8f3717990f0b5f9a6c67bf7b7fe926cdd074644335e0e168",
}
CENSUS = {"compactEnergy": 678, "compactExcluded": 151, "arithmeticEnergy": 72,
          "arithmeticExcluded": 16}
CENSUS_LINE = "graph certificate replay: { " + ", ".join(
    f"{key} := {value}" for key, value in CENSUS.items()) + " }"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source(module):
    return "formal/" + module.replace(".", "/") + ".lean"


def snapshot():
    paths = [*PINNED, *(source(m) for m in MODULES.values()), GUARD, COMPILE, AUDIT,
             "scripts/run_lean_batches_20261018.py", str(Path(__file__).resolve().relative_to(ROOT)),
             "formal/lean-toolchain", "formal/lakefile.toml", "formal/lake-manifest.json"]
    result = {p: digest((ROOT / p).read_bytes()) for p in paths}
    for p, expected in PINNED.items():
        require(result[p] == expected, f"published input failed SHA-256: {p}")
    return result


def store(path, record):
    with path.open("x", encoding="utf-8") as output:
        json.dump(record, output, indent=2)
        output.write("\n")


def stage(path, module, checker, recorded):
    command = [checker, module]
    if recorded:
        evidence = json.loads(path.read_bytes())
    else:
        # The Lean worker holds exclusive.lock. The outer watchdog measures its process tree.
        proc = subprocess.run([sys.executable, "-E", "-B", GUARD, "--", *command],
                              cwd=ROOT, stdout=subprocess.PIPE, check=True)
        output, summary = proc.stdout.rstrip(b"\n").rsplit(b"\n", 1)
        outer = json.loads(summary)
        outer["stdout"] = (output + b"\n").decode()
        evidence = {"watchdog": outer}
        if checker == COMPILE:
            local = ROOT / "formal/.proof-batches" / (module.replace(".", "_") + ".json")
            evidence["object_record"] = json.loads(local.read_bytes())
        store(path, evidence)
    outer = evidence["watchdog"]
    require(outer["status"] == "PASS_BOUNDED_RESEARCH_CHECK" and outer["command"] == command
            and outer["threads"] == 1 and outer["lock_owner"] == "checker"
            and outer["rss_limit_bytes"] == 1024**3 and outer["wall_limit_seconds"] == 59
            and 0 < outer["peak_process_tree_rss_bytes"] < outer["rss_limit_bytes"]
            and outer["runner_sha256"] == digest((ROOT / GUARD).read_bytes())
            and outer["checker_sha256"] == digest((ROOT / checker).read_bytes()),
            f"unexpected watchdog record: {path}")
    raw = outer["stdout"].encode()
    require(len(raw) == outer["stdout_bytes"], f"truncated output: {path}")
    lines = raw.splitlines(keepends=True)
    records = [json.loads(line) for line in lines if line.startswith(b"{")]
    lean_output = b"".join(line for line in lines if not line.startswith(b"{"))
    return records, lean_output, evidence.get("object_record")


def inspect_module(directory, stem, module, recorded, inputs, prior):
    compile_file, audit_file = (directory / f"{stem}_{role}.json" for role in ("compile", "axioms"))
    comp, _, obj = stage(compile_file, module, COMPILE, recorded)
    summary = comp[-1]
    require(summary["status"] == "PASS_SEQUENTIAL_MODULE_CHECK"
            and summary["all_dependencies_have_capped_ledger"], f"incomplete compile: {module}")
    new = module in summary["newly_capped_modules"]
    require(obj["module"] == module and obj["status"] == "KERNEL_COMPILED" and
            [r for r in comp if r.get("module") == module and r["status"] == "KERNEL_COMPILED"]
            == ([obj] if new else []), f"invalid new or cached compile evidence: {module}")
    require(snapshot() == inputs, f"inputs changed during compile: {module}")
    records, raw, _ = stage(audit_file, module, AUDIT, recorded)
    audit, parsed = records
    require(audit["status"] == "KERNEL_AXIOM_AUDIT" and audit["module"] == module
            and audit["stdout_sha256"] == digest(raw) and audit["output_bytes"] == len(raw),
            f"unbound audit stdout: {module}")
    actual = audit["inputs"]
    require(obj["inputs"] == actual and actual["source_sha256"] == inputs[source(module)]
            and actual["threads"] == 1 and actual["memory_cap_mib"] == 2048
            and all(actual["compiler"][p] == inputs["formal/" + p]
                    for p in ("lean-toolchain", "lakefile.toml", "lake-manifest.json")),
            f"compile and audit inputs differ: {module}")
    deps = actual["dependency_olean_sha256"]
    expected_deps = {"certificate": [], "catalogue": [MODULES["certificate"]],
                     "dimension": [MODULES["certificate"], MODULES["catalogue"]], "incidence": []}
    require(set(deps) == set(expected_deps[stem])
            and all(name in prior and prior[name]["olean_sha256"] == h for name, h in deps.items()),
            f"mismatched dependency: {module}")
    require(parsed["status"] == "PASS_SEPARATE_ACTUAL_AXIOMS_PARSED" and parsed["module"] == module
            and parsed["compilation_performed"] is False and parsed["cache_provenance"] ==
            dict.fromkeys([*deps, module], "KERNEL_COMPILED"), f"invalid separate audit: {module}")
    names = {
        "certificate": ("nodup_iff_independent", "independent_sum_le_total", "accepted_excludes"),
        "catalogue": ("Replay.Verdict.no_realization",),
        "dimension": ("Dimension.compact_le_seventeen", "Dimension.compact_arithmetic_le_fifteen"),
        "incidence": ("defect_le_vertex_allowance", "finite_volume_le_fifty_seven"),
    }[stem]
    prefix = module if stem == "incidence" else GRAPH
    axioms = parsed["actual_axioms"]
    require(set(axioms) == {prefix + "." + n for n in names}
            and all(set(a) <= {"propext", "Classical.choice", "Quot.sound"} for a in axioms.values()),
            f"unexpected declarations or axioms: {module}")
    if stem == "catalogue":
        require(raw.decode().splitlines().count(CENSUS_LINE) == 1,
                "the actual audit did not emit the published class census")
    require(snapshot() == inputs, f"inputs changed during audit: {module}")
    return {"new_object_this_run": new, "olean_sha256": obj["olean_sha256"], "axioms": axioms,
            "records": {p.name: digest(p.read_bytes()) for p in (compile_file, audit_file)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--run", metavar="TAG", help="run guarded Lean jobs and write a fresh record set")
    action.add_argument("--recorded", metavar="TAG", help="check an existing set without executing Lean")
    args = parser.parse_args()
    tag = args.run or args.recorded
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", tag):
        parser.error("use a short alphanumeric tag with optional dashes or underscores")
    directory = ROOT / "results" / ("lp_lean_" + tag)
    inputs = snapshot()
    if args.run:
        directory.mkdir()  # Keep previous and partial runs separate.
    modules = {}
    for stem, module in MODULES.items():
        modules[module] = inspect_module(directory, stem, module, bool(args.recorded), inputs, modules)
    manifest = {"schema": "lp-constraint-graph-lean-v1", "input_sha256": inputs,
                "classes": CENSUS, "modules": modules,
                "scope": "Conditional on the incidence estimates, catalogue coverage, and local geometric inputs."}
    receipt = directory / "manifest.json"
    if args.run:
        store(receipt, manifest)
    else:
        require(json.loads(receipt.read_bytes()) == manifest, "published manifest differs from execution records")
    print(json.dumps({"status": "VERIFIED_RECORDED_RUNS" if args.recorded else "PASS_MONITORED_LEAN_REPLAY",
                      "classes": CENSUS, "receipt": str(receipt.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
