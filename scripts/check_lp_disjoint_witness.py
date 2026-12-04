"""Replay the compact and arithmetic manuscript witnesses using only the standard library.

The frozen catalogue supplies the geometric premises, applicable inequalities and
orthogonal energy coordinates. This reader checks the named choices directly.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = Path("results/existing_proof_arithmetic15_energy_master01_20261118")
WITNESS = ROOT / "repro/lp_dimension_bounds/disjoint_supports.json"
WITNESS_SHA256 = "5a8a96974434046a8f3717990f0b5f9a6c67bf7b7fe926cdd074644335e0e168"
RECEIPT = "138fb0f3f13cb5f4433ed308b1e3aa677468a2cf2eecd9e4aa817d356704d8ef"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_keys(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate JSON key")
    return obj


def read(path, digest=None):
    data = path.read_bytes()
    if digest is not None:
        require(sha256(data).hexdigest() == digest, f"SHA-256 differs for {path.name}")
    return json.loads(data, object_pairs_hook=unique_keys)


def check_choice(branch, choice, premises):
    name = branch["key"]
    slots = {slot["key"] for slot in branch["slots"]}
    rows = {row["key"]: row for row in branch["rows"]}
    require(len(slots) == len(branch["slots"]) and len(rows) == len(branch["rows"]),
            f"{name}: duplicate catalogue identifiers")
    selected = choice["selected_rows"]
    require(isinstance(selected, list) and len(set(selected)) == len(selected)
            and set(choice) == {"selected_rows", "total"}, f"{name}: invalid selection")
    occupied = set()
    total = Fraction()
    for key in selected:
        row = rows[key]
        support = set(row["support"])
        require(support and len(support) == len(row["support"]) and support <= slots
                and support.isdisjoint(occupied), f"{name}: invalid or reused support in {key}")
        require(row["theorem"] in premises, f"{name}: missing premise for {key}")
        occupied.update(support)
        total += Fraction(row["lower"])
    require(isinstance(choice["total"], str) and total == Fraction(choice["total"])
            and total >= 1, f"{name}: incorrect or insufficient total {total}")
    return set(selected)


def main():
    directory = ROOT / ARCHIVE
    hashes = read(directory / "verified.json", RECEIPT)["complete_artifact_hashes"]
    catalogue = read(directory / "catalogue.json", hashes["catalogue.json"])
    witness = read(WITNESS, WITNESS_SHA256)
    require(witness["archive"] == str(ARCHIVE) and witness["schema"] == "compact-energy-disjoint-rows-v1"
            and witness["sha256"] == {"verified.json": RECEIPT, **hashes}, "Incorrect witness archive")
    choices = witness["classes"]
    branches = catalogue["branches"]
    require(len(choices) == len(branches) and set(choices) == {b["key"] for b in branches},
            "Witness must cover every class exactly once")

    # The archived candidate comparison is independent of the row-sum proof.
    candidate = read(directory / "candidate.json", hashes["candidate.json"])
    require(candidate["model_sha256"] == hashes["dual.jsonl"], "Candidate refers to a different dual")
    values = dict(candidate["values"])
    eta = Fraction(values.pop("eta"))
    census = Counter()
    comparison = Counter()
    for i, branch in enumerate(branches):
        name, dimension = branch["key"], branch["dimension"]
        require(16 <= dimension <= 29, f"{name}: unexpected dimension")
        family = "arithmetic" if dimension < 18 else "compact"
        choice = choices[name]
        if branch["exit"] is not None:
            theorem = branch["exit"]["theorem"]
            require(choice == {"local_exclusion": theorem} and theorem in catalogue["premises"],
                    f"{name}: incorrect local exclusion")
            census[family + "_excluded"] += 1
            continue
        selected = check_choice(branch, choice, catalogue["premises"])
        census[family + "_certified"] += 1
        agrees = True
        for j, row in enumerate(branch["rows"]):
            weight = Fraction(values.pop(f"b{i}.weight{j}"))
            comparison["row_multipliers"] += 1
            comparison["nonbinary_row_multipliers"] += int(weight not in (0, 1))
            agrees &= weight == int(row["key"] in selected)
        comparison["identical_class_vectors"] += int(agrees)
    require(not values, "Unassigned candidate coordinates")
    require(census == {"compact_certified": 678, "compact_excluded": 151,
                       "arithmetic_certified": 72, "arithmetic_excluded": 16}, "Class census differs")
    print(json.dumps({"classes": census, "archived_candidate": {**comparison, "eta": str(eta)}},
                     sort_keys=True))


if __name__ == "__main__":
    main()
