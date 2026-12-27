"""Trace the original cone families through the verified pure-opening reductions."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import os
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


def radius_occurrences(model):
    """Check every occurrence and coefficient of the eliminated variable."""
    t = "strict_cosh_squared_radius"
    assert model["variables"].count(t)==1
    assert all(t not in row for row in model["equations"])
    def form(row):
        return {k:Q(c) for k,c in row.items()}
    observed = {i: b for i,b in enumerate(model["blocks"])
                if any(t in e for row in b["entries"] for e in row)}
    energy = [k for k in model["variables"] if k.startswith("E_")]
    delta = {"":1, **{k:-1 for k in energy}}
    m, n = "flow_D9_mass", "flow_E8_1_mass"
    tvar = {t:1}
    expected = {
        t:[[delta, {"":1}],[{"":1},tvar]],
        "typed_reciprocal_arrow":[[tvar,{m:1},{n:1}],
            [{m:1},{m:1,"flow_D9_energy":-1},{}],
            [{n:1},{},{n:1,"flow_E8_1_energy":-1}]],
        "projection_radius":[[{t:1,"":-Q(375,2)}]],
        "circuit_pair_radius":[[{t:1,"":-Q(375,2),"N_D9":Q(662799,10000)}]],
    }
    assert len(observed)==4 and {b["name"] for b in observed.values()}==set(expected)
    for b in observed.values():
        assert [[form(e) for e in row] for row in b["entries"]] == expected[b["name"]]
    return dict(coordinate=t, equation_count=0, indices={b["name"]:i for i,b in observed.items()},
                energy_coordinates=energy, all_entries_matched=True)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial research watchdog")
    inherited_lock()
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verified", default="verified1")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    folder = ROOT/"results/compact_distance_20261223/n9/pureOpenings1sdp"
    dest = args.out.resolve()
    assert dest.parent == ROOT/"results" and not dest.exists()
    pins = {}

    def read(file, pin=None):
        data = file.read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        key = str(file.relative_to(ROOT))
        assert pins.setdefault(key, sha) == sha and (pin is None or sha == pin)
        return json.loads(data)

    verify = read(folder/args.verified/"result.json")
    assert verify["status"] == "EXACT_CONIC_REDUCTION_CHAIN_VERIFIED"
    assert verify["all_exact_reduction_proofs_verified"] and verify["all_original_coordinates_reconstructed"]
    checked = verify["bound_artifacts"]

    def bound(path):
        key = str(path.relative_to(ROOT))
        return read(path, checked[key])

    model = bound(folder/"model.json")
    radius = radius_occurrences(model)
    labels = model["metadata"]["equality_labels"]
    names = [b["name"] for b in model["blocks"]]
    orders = [len(b["entries"]) for b in model["blocks"]]
    original = dict(variables=len(model["variables"]), equations=len(model["equations"]),
                    blocks=len(names), orders=dict(Counter(orders)))
    del model
    last = next(ROOT/k for k,h in checked.items()
                if h == verify["final_preparation_receipt_sha256"] and k.endswith("/result.json"))
    prepared = bound(last)
    assert prepared["frozen_input_sha256"] == verify["frozen_input_sha256"]
    assert prepared["presolve_fixed_point"] and prepared["status"] == "EXACT_REDUCTION_FIXED_POINT"
    assert len(prepared["reduction_chain"]) == verify["verified_stages"]
    target = list(range(len(names)))
    for stage in prepared["reduction_chain"]:
        maps = bound(ROOT/stage["proof"])["block_maps"]
        assert [m["source"] for m in maps] == list(range(len(maps)))
        assert all(m["kind"] in ("constant_PSD","principal_congruence") for m in maps)
        target = [None if j is None else maps[j].get("target") for j in target]
        del maps
    final = bound(last.parent/"compiled.exact.json")
    sizes = [len(b["entries"]) for b in final["blocks"]]
    assert set(target) - {None} == set(range(len(sizes)))
    reduced = dict(variables=len(final["variables"]), equations=len(final["equations"]),
                   blocks=len(sizes), orders=dict(Counter(sizes)))
    assert reduced["variables"] == prepared["compiled_variables"] and len(sizes)==prepared["compiled_cones"]
    del final
    # Attribute each target only once, to its earliest original representative.
    # A merge concerns this exact reduction, not linear independence.
    parent = read(folder/"registration/result.json")
    assert parent["new_input_sha256"] == verify["frozen_input_sha256"]
    first = parent["exact_retention"]["all_original_cones_retained"]
    prior = parent["exact_retention"]["all_original_equalities_retained"]
    begin = folder.parent/"scalarGramProjection1sdp"
    scalar = read(begin/"registration/result.json")["exact_retention"]["all_original_cones_retained"]
    projected = read(begin/"result.json")["cones"]
    assert 0 < scalar < projected < first < len(names)
    assert all(k==1 for k in orders[:scalar])
    assert all(k.startswith("pure9_") for k in names[first:]+labels[prior:])
    groups = defaultdict(Counter)
    seen, details = {}, {}
    for i, j in enumerate(target):
        if i < scalar:
            family = "initial_scalar"
        elif i < projected:
            family = "gram_projection"
        elif i < first:
            family = "intermediate_strengthenings"
        elif names[i].startswith(("pure9_moment_", "pure9_secant", "pure9_pair_")):
            family = "pure_pair"
        else:
            family = "exceptional_tips"
        row = groups[family]
        row["original"] += 1
        if j is None:
            fate = "constant"
        elif j in seen:
            fate = "merged"
        else:
            seen[j] = i
            fate = "retained_scalar" if sizes[j]==1 else "retained_matrix"
        row[fate] += 1
        if i >= first:
            details[names[i]] = dict(fate=fate, target=j, first_source=None if j is None else names[seen[j]])
    assert len(seen)==len(sizes)
    assert sum(r["retained_scalar"] for r in groups.values())==sizes.count(1)
    pins[str(Path(__file__).resolve().relative_to(ROOT))] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result = dict(status="VERIFIED_CONE_ORIGINS_TRACED", source_sha256=pins,
                  original=original, reduced=reduced, groups=dict(groups), added=details, radius=radius,
                  new_equations=labels[prior:], accepted_bounds_changed=False,
                  convention="First original representative of each verified target. No minimality claim.")
    with dest.open("x") as out:
        json.dump(result, out, indent=2)
    print(reduced, dict(groups), flush=True)


if __name__ == "__main__":
    main()
