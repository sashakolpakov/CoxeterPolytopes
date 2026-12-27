"""Shared height comparisons and the two families of marked maxima."""
from collections import Counter
from pathlib import Path
import json

from . import conic, solver_gate as gate
from . import compact_angular_joint_heights as heights
from . import compact_angular_retained_polar as marked
from . import compact_angular_polygon_polar as polygon

DESCRIPTION = "research/global_formulation/compact_angular_marked_heights.md"
PARTS = {
    "joint_heights": (heights, "results/compact_agjheight10v1_data_20261224.json"),
    "retained_polar": (marked, "results/compact_agmarkcap9v1_data_20261224.json"),
    "polygon_polar": (polygon, "results/compact_agpolygonpolar9v1_data_20261224.json")}
ROOT = Path(__file__).resolve().parents[2]
RECORDS = {key: json.loads((ROOT/path).read_bytes()) for key, (_, path) in PARTS.items()}
SUPPLEMENTS = tuple(sorted({"scripts/register_compact_angular_streamed.py",
    "scripts/register_compact_angular_packed.py", "scripts/compact_angular_stream.py",
    *(path for _, path in PARTS.values()),
    *(k for data in RECORDS.values() for k in data["source_bindings"])}))


def control(fixture):
    sources, counts = {}, {}
    for name, (module, _) in PARTS.items():
        record = RECORDS[name]
        assert record["status"] == "ANGULAR_EXTENSION_MEASUREMENTS_PASSED"
        assert record["parent"] == "rprice1lp" and record["modules"] == [name]
        for path in (module.__file__, module.DESCRIPTION, fixture.__file__, *module.SUPPLEMENTS):
            assert str((ROOT/path).resolve().relative_to(ROOT)) in record["source_bindings"]
        for k, h in record["source_bindings"].items():
            assert sources.setdefault(k, h) == h
        counts[name] = record["checks"][name]["rows"]
        assert counts[name] == record["arrays"]["8"][name]["rows"]
    assert all(gate.file_digest(ROOT/k) == h for k, h in sources.items())
    assert RECORDS["joint_heights"]["prior"] == heights.PREVIOUS
    return dict(rows=sum(counts.values()), components=counts, authenticated_sources=len(sources))


def rows(n):
    assert n in (8, 9, 10)
    seen = set()
    for name, (module, _) in PARTS.items():
        part = list(module.rows(n))
        assert RECORDS[name]["arrays"][str(n)][name] == dict(
            rows=len(part), counts=dict(Counter(k for k, _, _ in part)),
            nonzeros=sum(len(row) for _, _, row in part),
            sha256=conic.digest_bytes(conic.canonical(part)))
        for kind, key, row in part:
            assert key not in seen and (n == 8 or kind == "ge")
            seen.add(key)
            yield kind, key, row
        del part
