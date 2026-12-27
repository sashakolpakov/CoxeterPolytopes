"""Verify and combine the five face and enclosing-ball families on shared columns."""
from collections import Counter
import json
from pathlib import Path

from . import conic, solver_gate as gate
from . import compact_angular_face_comparisons as faces
from . import compact_angular_side_prices as sides
from . import compact_angular_contact_balance as contacts
from . import compact_angular_section_balance as sections
from . import compact_angular_paired_balance as pairs


ROOT = Path(__file__).resolve().parents[2]
DESCRIPTION = "research/global_formulation/compact_angular_enclosure.md"
PARTS = (("fc", faces), ("sp", sides), ("cb", contacts), ("sectbal", sections), ("pairbal", pairs))
CHECKS = {module: f"results/compact_ag{code}9v1_data_20261224.json" for code, module in PARTS}
SUPPLEMENTS = tuple(sorted({
    "scripts/register_compact_angular_packed.py", "scripts/fold_compact_angular_packed.py",
    "scripts/compact_angular_stream.py", "scripts/fold_compact_angular_faces.py",
    "scripts/prepare_compact_angular_pass.py", "scripts/verify_conic_reduction_chain_20261125.py",
    *CHECKS.values(),
    *(path for record in CHECKS.values() for path in json.loads((ROOT/record).read_bytes())["source_bindings"]),
    *(path for module in CHECKS for path in (
        module.__name__.replace(".", "/")+".py", module.DESCRIPTION, *module.SUPPLEMENTS))}))


def name(module):
    return module.__name__.split(".")[-1].removeprefix("compact_angular_")


def receipt(module):
    record = json.loads((ROOT / CHECKS[module]).read_bytes())
    assert record["status"] == "ANGULAR_EXTENSION_MEASUREMENTS_PASSED"
    assert record["modules"] == [name(module)] and record["parent"] == "rprice1lp"
    assert record["prior"] == "results/compact_agrprice9v1_data_20261224.json"
    return record


def rows(n):
    """The digests include signs, unreduced labels, exact values and row order."""
    assert n in (8, 9, 10)
    seen = set()
    for module in CHECKS:
        array = list(module.rows(n))
        expected = receipt(module)["arrays"][str(n)][name(module)]
        assert expected == dict(rows=len(array), nonzeros=sum(len(row) for _, _, row in array),
                                counts=dict(Counter(k for k, _, _ in array)),
                                sha256=conic.digest_bytes(conic.canonical(array)))
        for kind, tag, row in array:
            assert tag not in seen and "" not in row
            seen.add(tag)
            yield kind, tag, row


def control(fixture):
    """Bind the five independently measured example tests to this exact union."""
    checked, bindings = {}, {}
    for module, path in CHECKS.items():
        record = receipt(module)
        key = name(module)
        sources = record["source_bindings"]
        for item in (fixture.__file__, module.__file__, module.DESCRIPTION):
            assert str((ROOT / item).resolve().relative_to(ROOT)) in sources
        for item, sha in sources.items():
            assert bindings.setdefault(item, sha) == sha
        total = record["checks"][key]["rows"]
        assert total == record["arrays"]["8"][key]["rows"]
        checked[key] = dict(receipt=path, digest=gate.file_digest(ROOT/path), rows=total)
    assert all(gate.file_digest(ROOT / path) == sha for path, sha in bindings.items())
    return dict(rows=sum(m["rows"] for m in checked.values()), component_checks=checked,
                authenticated_sources=len(bindings), row_digests_checked_by_generator=True)
