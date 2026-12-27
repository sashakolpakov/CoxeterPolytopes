"""Joint checked rows on the same original chamber in dimensions nine and ten."""
from collections import Counter
from pathlib import Path
import json

from . import conic, solver_gate as gate
from . import compact_angular_joint_heights as heights
from . import compact_angular_retained_polar as marked
from . import compact_angular_polygon_polar as polygon
from . import compact_angular_gale_stars as stars
from . import compact_angular_three_face_edges as three
from . import compact_angular_fourteen as fourteen

ROOT = Path(__file__).resolve().parents[2]
DESCRIPTION = "research/global_formulation/compact_angular_gale_extension.md"
PARTS = {"agjheight10v1": (heights,), "agmarkcap9v1": (marked,),
         "agpolygonpolar9v1": (polygon,), "agmcface9v1": (stars, three, fourteen)}
FILES = {k: "results/compact_"+k+"_data_20261224.json" for k in PARTS}
RECORDS = {k:json.loads((ROOT/f).read_bytes()) for k,f in FILES.items()}
SUPPLEMENTS = tuple(sorted({"scripts/register_compact_angular_streamed.py",
    "scripts/register_compact_angular_packed.py", "scripts/compact_angular_stream.py",
    "research/global_formulation/compact_angular_enclosure.md",
    *FILES.values(), *(k for record in RECORDS.values() for k in record["source_bindings"])}))


def items(n):
    for key, modules in PARTS.items():
        if n == 9 and modules == (heights,):
            continue  # The parent already incorporates these height comparisons.
        record = RECORDS[key]
        names = [m.__name__.split("compact_angular_")[-1] for m in modules]
        assert record["modules"] == names
        for name, module in zip(names, modules, strict=True):
            yield name, module, record


def control(fixture):
    sources, counts = {}, {}
    for name, module, record in items(8):
        assert record["status"] == "ANGULAR_EXTENSION_MEASUREMENTS_PASSED"
        assert record["parent"] == "rprice1lp"
        for path in (module.__file__, module.DESCRIPTION, fixture.__file__, *module.SUPPLEMENTS):
            assert str((ROOT/path).resolve().relative_to(ROOT)) in record["source_bindings"]
        for k,h in record["source_bindings"].items():
            assert sources.setdefault(k,h) == h
        counts[name] = record["checks"][name]["rows"]
        assert counts[name] == record["arrays"]["8"][name]["rows"]
    assert all(gate.file_digest(ROOT/k) == h for k,h in sources.items())
    return dict(rows=sum(counts.values()), components=counts, authenticated_sources=len(sources))


def rows(n):
    assert n in (8, 9, 10)
    seen = set()
    for name, module, record in items(n):
        part = list(module.rows(n))
        assert record["arrays"][str(n)][name] == dict(
            rows=len(part), counts=dict(Counter(k for k,_,_ in part)),
            nonzeros=sum(len(q) for _,_,q in part),
            sha256=conic.digest_bytes(conic.canonical(part)))
        for kind, label, q in part:
            assert label not in seen
            seen.add(label)
            yield kind, label, q
        del part
