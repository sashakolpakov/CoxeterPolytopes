"""Check the support-graph presentation of both archived compact energy LPs.

From the repository root run

    python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock -- scripts/check_lp_revision_support_graph.py

The catalogue supplies the applicability labels, component slots, local floors
and exclusion theorems. Each row is adjacent to its funded slots. Rebuild the
two incidence orientations, compare them with every archived primal and dual
row, check the archived exact multipliers, and independently maximize the
sum of floors over pairwise disjoint supports. Each live class must have a
disjoint witness of value at least one. Compare the resulting combined
certificate byte for byte with the published one. Output is a JSON summary. Append
`--certificate PATH` to write the combined catalogue's named witnesses and
local exclusions to a new JSON file. The parent directory must exist.
Local geometry and exhaustiveness of the two catalogues are inherited.
"""

import argparse
from collections import Counter
from fractions import Fraction
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import finite_volume_lp_matrix_20261106 as lp


ROOT = Path(__file__).resolve().parents[1]
WITNESS = ROOT / "repro/lp_dimension_bounds/disjoint_supports.json"
RECEIPTS = {
    "compact17": "6f904bf17685941ecf6607d44f6a85d009afc389c02d6b70c3935138261e162f",
    "arithmetic15": "138fb0f3f13cb5f4433ed308b1e3aa677468a2cf2eecd9e4aa817d356704d8ef",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


class ArchivedMatrix:
    """Use the existing transport validator and compare labelled rational rows."""

    def __init__(self, path, digest):
        records = lp.read_model(path, expected_sha256=digest)
        header = next(records)
        self.variables = {v["name"]: (v["lower"], v["upper"]) for v in header["variables"]}
        names = list(self.variables)
        self.metadata = header["metadata"]
        self.objective = {names[i]: Fraction(c) for i, c in header["objective"]}
        self.rows = {}
        for item in records:
            if item["kind"] == "row":
                name = item["name"]
                require(name not in self.rows, f"Repeated row {name}")
                coefficients = {names[i]: Fraction(c) for i, c in item["coefficients"]}
                self.rows[name] = (item["sense"], Fraction(item["rhs"]), coefficients,
                                   item["provenance"])
        self.row_count = len(self.rows)

    def check_row(self, name, sense, rhs, coefficients, provenance):
        nonzeros = {k: v for k, v in coefficients.items() if v}
        require(self.rows.pop(name) == (sense, rhs, nonzeros, provenance),
                f"Graph reconstruction differs at {name}")


def disjoint_witness(rows):
    """For each used-slot mask keep the greatest sum and a realizing row set."""
    best = {0: (Fraction(0), ())}
    for index, (mask, floor) in enumerate(rows):
        for occupied, (value, chosen) in list(best.items()):
            union = occupied | mask
            if not occupied & mask and (union not in best or value + floor > best[union][0]):
                best[union] = (value + floor, chosen + (index,))
    return max(best.values(), key=lambda pair: pair[0])


def checked_selection(branch, graph_rows):
    best, indices = disjoint_witness(graph_rows)
    rows = {row["key"]: row for row in branch["rows"]}
    require(len(rows) == len(graph_rows), f"{branch['key']}: ambiguous row identifiers")
    selected = [branch["rows"][j]["key"] for j in indices]
    occupied = set()
    total = Fraction(0)
    for key in selected:
        row = rows[key]
        require(occupied.isdisjoint(row["support"]), f"{branch['key']}: reused slot in {key}")
        occupied.update(row["support"])
        total += lp.rational(row["lower"])
    require(total == best and total >= 1, f"{branch['key']}: disjoint total {total} (best {best})")
    return selected, total


def check_archive(family, receipt_digest, certificate=None):
    directory = ROOT / "results" / f"existing_proof_{family}_energy_master01_20261118"
    receipt = directory / "verified.json"
    require(lp.file_digest(receipt) == receipt_digest, f"{family}: archive receipt changed")
    hashes = lp.parse(receipt.read_bytes())["complete_artifact_hashes"]
    for name in ("catalogue.json", "candidate.json"):
        require(lp.file_digest(directory / name) == hashes[name], f"{family}: changed {name}")
    catalogue = lp.parse((directory / "catalogue.json").read_bytes())
    if certificate is not None:
        certificate["archive"] = str(directory.relative_to(ROOT))
        certificate["sha256"] = {"verified.json": receipt_digest, **hashes}
    candidate = lp.parse((directory / "candidate.json").read_bytes())
    primal = ArchivedMatrix(directory / "primal.jsonl", hashes["primal.jsonl"])
    dual = ArchivedMatrix(directory / "dual.jsonl", hashes["dual.jsonl"])
    require(primal.metadata["catalogue_sha256"] == dual.metadata["catalogue_sha256"]
            == hashes["catalogue.json"] and candidate["model_sha256"] == hashes["dual.jsonl"],
            f"{family}: catalogue, matrices and witness must share their source bindings")
    values = {k: lp.rational(v) for k, v in candidate["values"].items()}
    eta = values["eta"]
    require(eta >= 1 and set(values) == set(dual.variables), f"{family}: incomplete witness")

    primal_bounds = {"unit_deficit": ("1", "1")}
    dual_bounds = {"eta": ("1", None)}
    objective = {}
    normalization = {"unit_deficit": -1}
    groups = {}
    for i, branch in enumerate(catalogue["branches"]):
        key, n = branch["key"], branch["dimension"]
        prefix = f"b{i}"
        provenance = {"branch": key, "dimension": n}
        section = "compact_18_to_29" if n >= 18 else f"arithmetic_{n}"
        counts = groups.setdefault(section, Counter())
        counts["classes"] += 1
        slots = {slot["key"]: j for j, slot in enumerate(branch["slots"])}
        energies = [f"{prefix}.energy{j}" for j in range(len(slots))]
        mass, delta = f"{prefix}.mass", f"{prefix}.delta"
        primal_bounds.update(dict.fromkeys([mass, delta, *energies], ("0", None)))
        normalization[delta] = 1
        primal.check_row(f"{prefix}.deficit", "=", 0,
                         {delta: 1, mass: -1, **dict.fromkeys(energies, 1)}, provenance)

        capacities = [{} for _ in energies]
        payment = {"eta": -1}
        graph_rows = []
        for j, row in enumerate(branch["rows"]):
            floor = lp.rational(row["lower"])
            neighbors = [slots[s] for s in row["support"]]
            require(neighbors and len(neighbors) == len(set(neighbors)), f"{key}: invalid support")
            coefficients = {energies[s]: 1 for s in neighbors}
            coefficients[mass] = -floor
            primal.check_row(f"{prefix}.local{j}", ">=", 0, coefficients,
                             {**provenance, "local_row": row["key"], "theorem": row["theorem"]})
            if branch["exit"] is None:
                weight = f"{prefix}.weight{j}"
                dual_bounds[weight] = ("0", None)
                require(values[weight] >= 0, f"{key}: negative multiplier")
                for s in neighbors:
                    capacities[s][weight] = 1
                payment[weight] = floor
                if floor:
                    objective[weight] = -floor
                graph_rows.append((sum(1 << s for s in neighbors), floor))

        if branch["exit"] is not None:
            primal.check_row(f"{prefix}.local_exit", "=", 0, {mass: 1},
                             {**provenance, "local_exit": branch["exit"]})
            counts["local_exclusions"] += 1
            if certificate is not None:
                certificate["classes"][key] = {"local_exclusion": branch["exit"]["theorem"]}
            continue
        for s, incident in enumerate(capacities):
            dual.check_row(f"{prefix}.capacity{s}", "<=", 1, incident, provenance)
            require(sum(values[w] for w in incident) <= 1, f"{key}: slot {s} overdrawn")
        dual.check_row(f"{prefix}.payment", ">=", 0, payment, provenance)
        require(sum(values[w] * c for w, c in payment.items()) >= 0, f"{key}: payment below eta")
        counts["rational_certificates"] += 1
        selected, best = checked_selection(branch, graph_rows)
        if certificate is not None:
            certificate["classes"][key] = {"selected_rows": selected, "total": str(best)}
        counts["disjoint_sum_at_least_one"] += 1
        counts["best_disjoint_sum_equals_one"] += int(best == 1)
        if "minimum_best_disjoint_sum" not in counts or best < counts["minimum_best_disjoint_sum"]:
            counts["minimum_best_disjoint_sum"] = best
            counts["minimum_example"] = key

    primal.check_row("positive_total_deficit", "=", 0, normalization,
                     {"meaning": "normalize the strict total energy deficit without epsilon"})
    require(not primal.rows and not dual.rows and not primal.objective
            and dual.objective == objective and primal.variables == primal_bounds
            and dual.variables == dual_bounds, f"{family}: unaccounted rows, bounds or costs")
    if certificate is not None:
        require(len(certificate["classes"]) == len(catalogue["branches"]),
                "Witness keys must distinguish all classes")
    return catalogue, {"groups": groups, "primal_rows": primal.row_count, "dual_rows": dual.row_count,
                       "dual_variables": len(dual.variables), "eta": eta}


def write_certificate(path, data):
    """Publish the complete document atomically, preserving any existing file."""
    with NamedTemporaryFile(dir=path.parent) as stream:
        stream.write(data)
        stream.flush()
        os.link(stream.name, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, help="New combined support certificate file")
    args = parser.parse_args()
    certificate = {"schema": "compact-energy-disjoint-rows-v1", "classes": {}}
    compact, compact_result = check_archive("compact17", RECEIPTS["compact17"])
    combined, combined_result = check_archive("arithmetic15", RECEIPTS["arithmetic15"], certificate)
    common = [b for b in combined["branches"] if b["dimension"] >= 18]
    require(common == compact["branches"], "Compact classes differ in the two archives")
    require(all(combined["premises"][k] == v for k, v in compact["premises"].items())
            and all(p in combined["coverage"] for p in compact["coverage"]),
            "Compact local premises or coverage differ")
    data = lp.encoded(certificate)
    require(data == WITNESS.read_bytes(), "Regenerated selection differs from the published witness")
    summary = {"compact": compact_result, "combined": combined_result,
               "compact_classes_reused": len(common), "certificate_sha256": lp.file_digest(WITNESS)}
    if args.certificate is not None:
        write_certificate(args.certificate, data)
    print(json.dumps(summary, default=str, sort_keys=True))


if __name__ == "__main__":
    main()
