"""Join the complete edge and enclosing-ball comparisons on the rank-price lift."""
from collections import Counter
from importlib import import_module
import json
from pathlib import Path

from . import conic, solver_gate as gate

ROOT = Path(__file__).resolve().parents[2]
DESCRIPTION = "research/global_formulation/compact_angular_joint_heights.md"
BASE = "results/compact_distance_20261223/n10/"
RANK = BASE+"rprice1lp/"
BALL = BASE+"ball1lp/"
PREVIOUS = "results/compact_agrprice10v1_data_20261224.json"
PARENTS = {
    "results/compact_agtube10v1_data_20261224.json": (
        "rprice1lp", PREVIOUS, ("outside_prices", "branch_prices", "native_mixed",
        "long_sections", "retained_energy", "paired_starts", "normal_tubes", "shared_height", "failures")),
    "results/compact_agencnest10v2_data_20261224.json": (
        "ball1lp", "results/compact_agcontact10v1_data_20261224.json", ("enclosure", "nested_balance"))}


def read(path):
    return json.loads((ROOT/path).read_bytes())


RECORDS = {path: read(path) for path in PARENTS}
MODULES = {name: import_module(".compact_angular_"+name, __package__)
           for _, _, names in PARENTS.values() for name in names}
SUPPLEMENTS = tuple(sorted({
    RANK+"registration/result.json", RANK+"result.json", BALL+"result.json",
    "research/global_formulation/compact_angular_rank_prices.md",
    *PARENTS, *(k for record in RECORDS.values() for k in record["source_bindings"]),
    *(k for m in MODULES.values() for k in
      (m.__name__.replace(".", "/")+".py", m.DESCRIPTION, *getattr(m, "SUPPLEMENTS", ())))}))


def control(fixture):
    """Authenticate both regressions and check which coordinates they share."""
    child, parent = read(RANK+"result.json"), read(BALL+"result.json")
    reg = read(RANK+"registration/result.json")
    for base, result in ((RANK, child), (BALL, parent)):
        assert result["model_sha256"] == gate.file_digest(ROOT/base/"model.json")
    assert reg["new_input_sha256"] == child["model_sha256"]
    assert reg["parent_input_sha256"] == parent["model_sha256"]
    assert gate.check_registered_input(child["model_sha256"], ROOT/RANK/"registration/result.json")[
        "kind"] == "checked_constraint_extension"
    retained = reg["exact_retention"]
    assert retained["all_original_cones_retained"] == parent["cones"]
    assert retained["all_original_equalities_retained"] == parent["equations"]
    assert retained["old_moments"] == retained["shared_moments"] == parent["variables"]
    assert retained["strengthened_moments"] == child["variables"]
    assert reg["scientific_contract"]["intrinsic_feature_coordinates"] == 26
    files, counts = {}, {}
    for path, (model, prior, names) in PARENTS.items():
        record = RECORDS[path]
        assert record["status"] == "ANGULAR_EXTENSION_MEASUREMENTS_PASSED"
        assert record["parent"] == model and record["prior"] == prior
        assert tuple(record["modules"]) == names
        assert str(Path(fixture.__file__).resolve().relative_to(ROOT)) in record["source_bindings"]
        for k, h in record["source_bindings"].items():
            assert files.setdefault(k, h) == h
        for name in names:
            assert name not in counts and MODULES[name].DESCRIPTION in record["source_bindings"]
            counts[name] = record["checks"][name]["rows"]
            assert counts[name] == record["arrays"]["8"][name]["rows"]
    assert all(gate.file_digest(ROOT/k) == h for k, h in files.items())
    return dict(rows=sum(counts.values()), component_rows=counts,
                prior_columns=parent["variables"], shared_rank_columns=child["variables"],
                retained=retained, authenticated_sources=len(files))


def rows(n):
    assert n in (8, 9, 10)
    seen = set()
    for path, (_, _, names) in PARENTS.items():
        for name in names:
            array = list(MODULES[name].rows(n))
            assert RECORDS[path]["arrays"][str(n)][name] == dict(
                sha256=conic.digest_bytes(conic.canonical(array)), rows=len(array),
                nonzeros=sum(len(row) for _, _, row in array),
                counts=dict(Counter(k for k, _, _ in array)))
            for kind, tag, row in array:
                assert tag not in seen and (n == 8 or kind == "ge")
                seen.add(tag)
                yield kind, tag, row
