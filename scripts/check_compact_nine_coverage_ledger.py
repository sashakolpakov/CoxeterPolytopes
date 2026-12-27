"""Replay the frozen 31-type H9 cover and check a closed cover of its residual domain.

This is a ledger audit. It never runs the geometric worker, changes the
scientific input, or credits a proposed command as an exclusion.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
import os
from pathlib import Path

import check_compact_energy_scope as energy
import check_compact_first_openings as first
import check_compact_marked_pieces as pieces
import check_compact_wall_scope as wall
import run_compact_energy_nine as registration
from solve_compact_distance_lp import inherited_lock


ROOT = wall.ROOT
MARKED = ROOT / "results/compact_mr9h420v7_20261225.json"
MARKED_DATA_SHA = "3d663695b1f78f2121c74200ce878d749d634c35947f350d67bd01fe64ad8f95"
TEMPLATES = {
    "D9": "results/compact_fork17d9high_20261225.json",
    "E8:1": "results/compact_single18e8pure_20261225.json",
}

# The last split of each open real interval is deliberately closed in the
# proposed search. On a boundary the previous exclusion still has priority.
DOTTED = "1L50,1L80,1F0,2C10,1Y122880,1Y143360,"
REGIONS = {
    "D9": {
        "second_disjoint": DOTTED + "2F0",
        "second_finite_lower": DOTTED + "2F1,1Y155640,1Y159091",
        "second_finite_upper": DOTTED + "2F1,1Y160560,1Y162211",
    },
    "E8:1": {
        "through_four": "1L51,1L41",
        "five_mixed": "1L51,1L40,1P0",
        "six_or_seven": "1L50,1L71",
        "eight_upper": "1L50,1L70,1L81,9Y151550",
        "finite_from_nine": "1L50,1L80,1F1",
        "first_disjoint": "1L50,1L80,1F0",
    },
}


def read(path):
    return json.loads(path.read_bytes())


def marked_table():
    job = read(MARKED)
    assert job["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert ROOT / job["command"][0] == Path(pieces.__file__).resolve()
    assert job["checker_sha256"] == wall.digest(Path(pieces.__file__))
    summary = json.loads(job["stdout"])
    data = ROOT / summary["output"]
    assert pieces.LOC(data) == "results/compact_mr9h420v7_data_20261225.json"
    assert wall.digest(data) == summary["sha256"] == MARKED_DATA_SHA
    # Rebuild in the original command order, including its predecessor.
    table = registration.replay_marked_pieces(job, summary, pieces)
    assert table["status"] == summary["status"] == "FULL_FAMILY_COVERAGE"
    assert summary["dimension"] == table["dimension"] == 9
    assert not table["uncovered"] and summary["uncovered"] == 0
    assert summary["height"] == table["height_per_1000"] == 420
    assert len(table["covered"]) == summary["local"] == 2079
    assert len(table["ridge_prices"]) == summary["ridge"] == 1615
    assert table["covered"].keys().isdisjoint(table["ridge_prices"])
    assert table["cases"] == summary["cases"] == 3694
    return summary, table


def diagram_groups():
    """Independently expand the three geometric rank cases."""
    groups = {
        "0,0,9": [t + "9" for t in "ABD"],
        "0,1,8": [t + "8:1" for t in "ABDE"],
        "0,2,7": [f"{t}7:{m}" for t in "ABDE" for m in (3, 4, 5, 7, 8, 9)],
    }
    types = [name for group in groups.values() for name in group]
    original = wall.domains(9, 10000)
    assert len(types) == len(set(types)) == 31 and set(types) == set(original)
    for name in types:
        outside = int(name.partition(":")[2] or 0)
        assert original[name] == dict(dimension=9, pure=1, outside=outside)
    return groups


def check_residual(kind, verified):
    """Each predicate is constant on an open cell. Test endpoints separately."""
    old = [wall.parse_region(item["region"], 9, 10) for item in verified["routes"]]
    new = {name: wall.parse_region(code, 9, 10) for name, code in REGIONS[kind].items()}
    switches = ("2C1", "2F", "3C2", "7C1") if kind == "D9" else ("1P",)
    parameter = "1Y" if kind == "D9" else "9Y"
    cuts = {0, 16384}
    for route in [*old, *new.values()]:
        for key, _ in route:
            if key.startswith(parameter):
                cuts.add(int(key[2:]))
            else:
                assert key == "1F" or key.startswith("1L") or key in switches
    cuts = sorted(cuts)
    samples = sorted({*cuts, *(Q(a+b, 2) for a, b in zip(cuts, cuts[1:]))})
    # 11 denotes all finite labels above 10. None denotes a disjoint opening.
    counts = dict.fromkeys(new, 0)
    total = excluded = overlaps = 0
    for label, y, bits in product([*range(2, 12), None], samples,
                                  product((False, True), repeat=len(switches))):
        state = dict(zip(switches, bits))
        covered = any(first.matches(r, label, y, state) for r in old)
        hits = [key for key, r in new.items() if first.matches(r, label, y, state)]
        total += 1
        if covered:
            excluded += 1
            if hits:
                assert len(hits) == 1 and y in cuts and y not in (0, 16384)
                overlaps += 1
        else:
            assert len(hits) == 1, (kind, label, y, state, hits)
            counts[hits[0]] += 1
    assert all(counts.values()) and excluded + sum(counts.values()) == total
    return dict(logical_cells=total, inherited_exclusions=excluded,
                boundary_overlaps=overlaps, open_cells_by_proposal=counts)


def proposals(kind, scope):
    """Restrict a real worker command. Every projected floor needs its own proof."""
    template = TEMPLATES[kind]
    assert wall.digest(ROOT / template) == scope["ledgers"][template]
    job = read(ROOT / template)
    assert job["command"][:2] == [wall.DRIVER, kind]
    args = dict(item.split("=", 1) for item in job["command"][2:])
    assert len(args) + 2 == len(job["command"])
    for key, value in dict(phase=4, goal=0, labels=10, half=1, near=1, prior=9917,
                           energy=10000, height=420, b6=715, b7=800, b8=8500).items():
        assert args[key] == str(value)
    assert {"region", "local5"} <= args.keys() and not {"local6", "local7"} & args.keys()
    identity = "B5@1" if kind == "D9" else "F4+A1@1"
    plans = {}
    for name, code in REGIONS[kind].items():
        candidates = []
        for key, proof in scope["incident"].items():
            face, _, outer = key.partition("#")
            if face != identity or not energy.included(outer, code):
                continue
            assert proof["dimension"] == 5 and proof["ambient_dimension"] == 9
            assert proof["original_type"] == kind and proof["extension"] == 1
            assert proof.get("region", "") == outer
            assert proof["source"] in scope["ledgers"]
            # Require literal containment even if the generic test also
            # accepts a monotone weakening of an interval comparison.
            if outer and not set(outer.split(",")) <= set(code.split(",")):
                continue
            candidates.append((proof["energy_per_10000"], key, proof["source"]))
        floor, face_key, source = max(candidates)
        options = dict(args, region=code, local5=str(floor))
        assert {k for k in args if args[k] != options[k]} <= {"region", "local5"}
        plans[name] = dict(region=code, local5=floor, face_key=face_key,
                           face_source=source, template=template,
                           worker_command=[wall.DRIVER, kind, *(f"{k}={v}" for k,v in options.items())])
    return plans


def ledger():
    scope, openings = first.replay_first_openings()
    marked, heights = marked_table()
    assert scope["status"] == "PARTIAL_COVERAGE"
    assert scope["ambient_floor_per_10000"] == 9917 and scope["height_per_1000"] == 420
    assert scope["floor7_per_1000"] == heights["floor7_per_1000"] == 800
    assert scope["floor8_per_10000"] == heights["floor8_per_10000"] == 8500
    assert scope["floor6_per_1000"] == 715
    assert openings["y_denominator"] == 16384 and openings["finite_cutoff"] == 10
    assert set(scope["uncovered"]) == set(openings["frames"]) == set(REGIONS)
    groups = diagram_groups()
    cases = {}
    for group, names in groups.items():
        for name in names:
            if name in REGIONS:
                evidence = openings["frames"][name]
                cases[name] = dict(ranks=group, status="PARTIAL", completed_subregions=evidence,
                                   residual_check=check_residual(name, evidence),
                                   proposed_searches=proposals(name, scope))
            else:
                proof = scope["covered"][name]
                assert all(p["source"] in scope["ledgers"] for p in proof.get("regions", [proof]))
                cases[name] = dict(ranks=group, status="COVERED", evidence=proof)
    assert set(cases) == set(scope["covered"]) | set(scope["uncovered"])
    assert sum(v["status"] == "COVERED" for v in cases.values()) == 29
    files = [Path(__file__), first.SCOPE, MARKED, ROOT / marked["output"],
             *(Path(m.__file__) for m in (energy, first, pieces, wall, registration)),
             *(ROOT / "research/global_formulation" / name for name in (
                 "compact_height_certificates.md", "compact_small_side.md",
                 "compact_walls/linear_program.md", "compact_walls/coverage.md"))]
    hashes = {str(p.resolve().relative_to(ROOT)): wall.digest(p) for p in files}
    for report, key in ((scope, "ledgers"), (heights, "logs")):
        for path, sha in report[key].items():
            assert hashes.setdefault(path, sha) == sha
        for version in report["versions"]:
            for field in ("archive", "control"):
                sha = version[field+"_sha256"]
                assert hashes.setdefault(version[field], sha) == sha
    assert all(wall.digest(ROOT / k) == v for k, v in hashes.items())
    return dict(status="PARTIAL_COVERAGE", dimension=9, total=31, covered=29,
                uncovered=scope["uncovered"], groups=groups, cases=cases,
                centre=scope["centre"], ambient_floor_per_10000=9917, energy_per_10000=10000,
                marked_facet_replay=marked, height_per_1000=420, y_denominator=16384,
                source_sha256=hashes, source_review="pending", accepted_bounds_changed=False,
                geometric_search_rerun=False, proposals_executed_by_audit=False,
                independent_of_new_diameter_bound=True, full_exclusion_claimed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with --parent-lock and assertions")
    inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path)
    path = p.parse_args().output.resolve()
    assert path.parent == ROOT / "results" and path.suffix == ".json"
    result = ledger()
    with path.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    assert read(path) == result
    print(json.dumps(dict(status=result["status"], total=result["total"], covered=result["covered"],
                          uncovered=result["uncovered"], output=energy.relative(path),
                          sha256=wall.digest(path), accepted_bounds_changed=False), sort_keys=True))


if __name__ == "__main__":
    main()
