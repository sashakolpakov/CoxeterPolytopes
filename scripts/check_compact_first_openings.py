"""Replay completed subregions and recover deductions on the two surviving H9 frames."""

from fractions import Fraction as Q
from itertools import product
import json
import os
from pathlib import Path
import re

import check_compact_energy_scope as energy
from check_compact_wall_scope import ROOT, digest, domains, parse_region

SCOPE = ROOT / "results/compact_energy9single18_20261225.json"
SCOPE_SHA = "73ed9c12e15a8f40cc89efd9f7eff26c35443088797429e96b3dbadc6d67437a"
SIGNATURE = {
    "stratum": "50a3e2181592fbcd6f62a7eb81b57dadeaabcc5fe0091bf5a73311be62cec4b0",
    "metric": "4190e0021c22f7bda05bff1994b0c73a0a3aacf8b6094be0f3bba13d2bf1bbc7",
    "symmetry": "de3f58b4eff0d1968d4791c9d39213f5cf3639cb7a6e984389e1d5bfeb795f10",
    "interval": "be6d49c63910ecf0fd2d57baba48d074ec8c2a6340ba54750c38fdad18cefc80",
}
CONVENTIONS = {f"research/global_formulation/compact_walls/{key}.hpp": value
               for key, value in SIGNATURE.items()}
DENOM = 16384
LABEL_CUTOFF = 10


def selected_routes(report):
    """Re-audit ambient receipts in the replayed report, in each source version."""
    original = domains(9, 10000)
    proofs = {"D9": {}, "E8:1": {}}
    for version in report["versions"]:
        for source in version["logs"]:
            path = ROOT / source
            assert digest(path) == report["ledgers"][source]
            record = json.loads(path.read_bytes())
            names = set(record["command"][1].split(","))
            if not names.intersection(proofs):
                continue
            args = dict(s.split("=", 1) for s in record["command"][2:])
            if not args.get("region"):
                continue
            inputs = json.loads(record["stdout"].splitlines()[0])["input_sha256"]
            # The full energy replay checks this exact map against the archive
            # and revalidates every assumed face floor, prior bound and H8 lift.
            if not all(inputs.get(k) == v for k, v in CONVENTIONS.items()):
                continue
            obligations = {}
            for key, note in energy.audit(path, inputs, original, 9, 10000,
                                          report["floor7_per_1000"], report["floor8_per_10000"],
                                          report["floor6_per_1000"], report["height_per_1000"],
                                          report.get("floor5_per_1000", 448), obligations):
                if key not in proofs or not note:
                    continue
                assert note["half"] == 1 and note["cutoff"] == LABEL_CUTOFF
                assert note.get("energy_per_10000", 10000) == 10000
                assert all(report["incident_required"][k] >= v for k, v in obligations.items())
                route = parse_region(note["region"], 9, LABEL_CUTOFF)
                # D9's only possible old diagram automorphism swaps axes 8,9.
                # E8 has no diagram automorphism and its singleton is marked.
                axes = {int(m[1]) for k, _ in route
                        for m in [re.fullmatch(r"([1-9])(?:[FP]|[CYL][0-9]+)", k)] if m}
                assert all(re.fullmatch(r"[1-9](?:[FP]|[CYL][0-9]+)", k) for k, _ in route)
                if key == "D9":
                    assert axes <= set(range(1, 8))
                    assert all(int(k.split("C")[1]) <= 7 for k, _ in route if "C" in k)
                proofs[key].setdefault(route, []).append(source)
    return proofs


def matches(route, label, dyad, switches):
    # dyad is in units of 1/16384. Test *both* closed cells on equality.
    # A finite opening has label 2..10 or a value beyond the cutoff.
    # None is the disjoint opening. Its L predicates all evaluate false.
    for key, bit in route:
        axis, token = int(key[0]), key[1:]
        if token.startswith("Y"):
            boundary = int(token[1:])
            if not (dyad <= boundary if bit else dyad >= boundary):
                return False
            continue
        if key == "1F":
            value = label is not None
        elif axis == 1 and token.startswith("L"):
            value = label is not None and label <= int(token[1:])
        else:
            value = switches[key]
        if value != bool(bit):
            return False
    return True


def verify_cell_cover(kind, proofs):
    # This partitions the logical variables occurring in the saved closed
    # regions. A single integer represents ALL finite labels above the cutoff.
    # The apparent surplus of independent coordinates is harmless. A formal
    # cell may lack a geometric realization and is never used as an existence
    # claim. All statements of exclusion are checked even on such cells.
    days = {"D9": ("1Y", ("2C1", "2F", "3C2", "7C1")),
            "E8:1": ("9Y", ("1P",))}
    parameter, keys = days[kind]
    terms = {key for route in proofs for key, _ in route}
    assert all(key.startswith(("1L", parameter)) or key == "1F" or key in keys for key in terms)
    boundaries = sorted({0, DENOM, *(int(k[2:]) for k in terms if k.startswith(parameter))})
    reps = sorted({*boundaries, *(Q(a+b, 2) for a, b in zip(boundaries, boundaries[1:]))})
    checked = excluded = 0
    used = set()
    for label, y, bits in product([*range(2, LABEL_CUTOFF+2), None], reps,
                                   product([False, True], repeat=len(keys))):
        switch = dict(zip(keys, bits))
        region = next((route for route in proofs if matches(route, label, y, switch)), None)
        if kind == "D9":
            main = label is not None or switch["2C1"] or y <= 14336
            fork = switch["2F"] and (y <= 15564 or 15909 <= y <= 16056 or y >= 16221)
            required = main or fork
        else:
            required = (label == 5 and switch["1P"]) or (label == 8 and y <= 15155)
        # Exact equality identifies what the selected completed ambient leaves
        # imply, as well as verifying every cell of the asserted exclusions.
        assert bool(region) == required, (kind, label, y, switch, region, required)
        checked += 1
        if region:
            excluded += 1
            used.add(region)
    return dict(logical_cells_checked=checked, excluded_cells=excluded, routes=[
        dict(region=",".join(k+str(bit) for k, bit in route), ledgers=proofs[route])
        for route in sorted(used)])


def purity_check():
    # First row of the inverse of the unit-normal D9 Gram matrix. Verify it
    # in the wall numbering directly without relying on a diagram name map.
    edges = {(i, i+1) for i in range(7)} | {(6, 8)}
    row = [2]*7+[1, 1]
    for j in range(9):
        dot = sum(x*(Q(i == j)-Q(tuple(sorted((i, j))) in edges, 2)) for i, x in enumerate(row))
        assert dot == (j == 0)
    minimum_rho = min(Q(x, 2*row[0]) for x in row[1:])
    assert minimum_rho == Q(1, 4) and 1/(1+minimum_rho) < Q(7, 8)
    return dict(inverse_first_row=row, mixed_min_rho=str(minimum_rho))


def replay_first_openings():
    """Return the replayed scope and JSON-ready facts on completed ambient leaves."""
    assert digest(SCOPE) == SCOPE_SHA
    input_record = json.loads(SCOPE.read_bytes())
    assert input_record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert ROOT / input_record["command"][0] == Path(energy.__file__).resolve()
    assert input_record["checker_sha256"] == digest(Path(energy.__file__))
    assert all(digest(ROOT / path) == sha for path, sha in CONVENTIONS.items())
    report = energy.replay(json.loads(input_record["stdout"]))
    assert (report["dimension"], report["centre"], report["energy_per_10000"]) == (9, "near_diameter", 10000)
    assert report["height_per_1000"] == 420
    assert report["cases"] == 31 and set(report["uncovered"]) == {"D9","E8:1"}
    assert len(report["covered"]) == 29 and not report["unattempted"]
    proofs = selected_routes(report)
    records = {kind: verify_cell_cover(kind, table) for kind, table in proofs.items()}
    records["D9"].update(first_dotted=True, first_pure=True, C21_nonzero=False,
                         first_y_lower_open="7/8", second_finite_y_open_intervals_dyadic=[
                             [15564, 15909], [16056, 16221]], purity=purity_check())
    records["E8:1"].update(pure_label5_excluded=True, label8_y9_lower_open="15155/16384",
                            unconditional_y9_lower_from_these_regions=None)
    return report, dict(frames=records, y_denominator=DENOM, finite_cutoff=LABEL_CUTOFF,
                        source_signatures=CONVENTIONS, coverage=energy.relative(SCOPE),
                        status="COMPLETED_SUBREGION_LOGIC_REPLAYED", geometric_review="pending")


if __name__ == "__main__":
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run through the shared scientific watchdog with assertions")
    print(json.dumps(replay_first_openings()[1], sort_keys=True, indent=2))
