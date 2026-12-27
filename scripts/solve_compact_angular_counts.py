"""Use the registered compact LP to price the count of whole chambers.

Each search variable is a multiplier of an existing row, or the coefficient
of a count in the proposed conclusion. No extra hypothesis is imposed on
the chamber. A sparse identity is checked against the frozen input again
after the solver data have been released.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import gc
import json
import os
import sys
import time

from solve_compact_angular_lp import inherited_lock
from solve_compact_angular_upper import prepare

ROOT = Path(__file__).resolve().parents[1]
DESCRIPTION = "research/global_formulation/compact_angular_counts.md"
COUNT = ("face_units_", "face_single_", "face_twice_", "link_g_", "link_product_",
         "link_quads_", "face_groups_", "vertex_groups_", "polygons_once_",
         "surface_content", "four_content", "ordinary_", "slack")
POPULATION = ("population_", "energy_", "charge_", "copies_", "pair_", "corner_",
              "total", "baseheight_")


def read(f):
    return json.loads(f.read_bytes())


def select(model, spec, units, mode):
    """Rows outside the selection get price zero. Keep every feature equation."""
    names, g, e = spec[:3]
    labels = [b["name"] for b in model["blocks"]] + model["metadata"]["equality_labels"]
    assert len(labels) == len(g)+len(e)
    ignore = set(units.values())
    prefixes = COUNT + (f"surviving_{model['metadata']['threshold']}_",)
    allowed = {j for j, name in enumerate(names)
               if name.startswith(prefixes + (POPULATION if mode == "population" else ()))}
    features = {i for i, s in enumerate(labels) if s.startswith("feature_marginal_phi")}
    assert len(features) == 26 and all(i >= len(g) for i in features)
    selected = []
    for i, (a, b) in enumerate(g+e):
        if i in ignore or b:
            continue
        if i in features or all(j in allowed or (i < len(g) and v < 0) for j, v in a.items()):
            selected.append(i)
    assert features <= set(selected)
    return selected, labels


def search_lp(spec, chosen, charge, rhs, conic):
    """Find b≥0 with b*rhs-charge equal to a nonnegative combination modulo equations."""
    names, g, e = spec[:3]
    rows = g + e
    cols = defaultdict(dict)
    cols[names.index(rhs)]["bound"] = Q(1)
    cols[names.index(charge)][""] = Q(-1)
    variables = ["bound"]
    blocks = []

    def require(s, a):
        blocks.append(dict(name=s, entries=[[a]]))

    require("bound_nonnegative", {"bound": Q(1)})
    needed = set(cols)
    for i in chosen:
        row, constant = rows[i]
        assert not constant
        key = f"w{i}"
        variables.append(key)
        if i < len(g):
            require("sign_"+key, {key: Q(1)})
        for j, v in row.items():
            cols[j][key] = -v
            if v > 0 or i >= len(g):
                needed.add(j)
    for j, a in sorted(cols.items()):
        if j in needed:
            require(f"column_{j}", a)
        else:
            # Every term is nonnegative. Reconstruction still computes it.
            assert all(t > 0 and int(w[1:]) < len(g) for w, t in a.items())
    return conic.model(variables, blocks, [], dict(purpose="price original homogeneous count rows"))


def reconstruct(spec, chosen, units, charge, rhs, solution):
    names, g, e = spec[:3]
    rows = g + e
    bound = Q(solution["bound"])
    assert bound >= 0
    remaining = defaultdict(Q)
    remaining[names.index(rhs)] += bound
    remaining[names.index(charge)] -= 1
    weights = {}
    for i in chosen:
        c = Q(solution[f"w{i}"])
        if c:
            weights[i] = c
            assert not rows[i][1] and (i >= len(g) or c > 0)
            for j, v in rows[i][0].items():
                remaining[j] -= c*v
    for j, v in remaining.items():
        if v:
            assert v > 0 and units[j] not in weights
            weights[units[j]] = v
    return dict(charge=charge, rhs=rhs, bound=bound, scalar_count=len(g),
                weights={str(i): w for i, w in sorted(weights.items())})


def verify(raw, proof):
    """Independent exact check including every column and the affine constant."""
    blocks = raw["blocks"]
    assert len(blocks) == proof["scalar_count"]
    assert all(len(b["entries"]) == len(b["entries"][0]) == 1 for b in blocks)
    names = set(raw["variables"])
    assert len(names) == len(raw["variables"])
    assert proof["charge"] in names and proof["rhs"] in names
    assert proof["charge"] != proof["rhs"] and Q(proof["bound"]) >= 0
    residual = defaultdict(Q)
    residual[proof["charge"]] += 1
    residual[proof["rhs"]] -= Q(proof["bound"])
    for idx, w in proof["weights"].items():
        i = int(idx)
        assert str(i) == idx and 0 <= i < len(blocks)+len(raw["equations"])
        w = Q(w)
        if i < len(blocks):
            assert w > 0
            a = blocks[i]["entries"][0][0]
        else:
            a = raw["equations"][i-len(blocks)]
        for var, t in a.items():
            assert var in names or not var
            residual[var] += w * Q(t)
    assert not any(residual.values())
    return dict(columns=len(names), inequalities=len(blocks), equations=len(raw["equations"]),
                nonzero_prices=len(proof["weights"]), constant_zero=True,
                all_coefficients_zero=True, scalar_signs_checked=True)


def solve(folder, out, args, conic, solver, exact):
    model = read(folder / "model.json")
    n = model["metadata"]["threshold"]
    assert n in (9, 10) and n == model["metadata"]["upper_dimension"]
    assert model["metadata"]["regime"] == "angle"
    spec = solver._spec(model, {"slack": Q(1)})
    units, norm, order = prepare(spec)
    del order
    chosen, labels = select(model, spec, units, args.mode)
    assert norm not in chosen
    del model
    gc.collect()
    conic.write_json(out / "selection.json", dict(mode=args.mode, indices=chosen,
                     feature_equations=26, labels=[labels[i] for i in chosen]))
    del labels
    tasks = {"vertices": ("face_units_0", f"face_units_{n}"),
             "facets": ("face_units_0", "face_units_1"),
             "ratio": ("face_units_1", f"face_units_{n}")}
    tasks.update({f"extra{b}": (f"link_g_{n}_{b}_0", "face_units_0") for b in range(3, n+1)})
    completed = {}
    assert set(args.targets) <= tasks.keys() and len(set(args.targets)) == len(args.targets)
    started = time.monotonic()
    for target in args.targets:
        if time.monotonic()-started > 630-args.seconds:
            break
        charge, rhs = tasks[target]
        problem = search_lp(spec, chosen, charge, rhs, conic)
        print(target, "prices", len(chosen), "rows", len(problem["blocks"]), flush=True)
        sub = out / target
        r = exact.solve_lp(problem, {"bound": Q(-1)}, seconds=args.seconds, output=sub)
        info = dict(restricted_status=r["status"], failures=r["recovery_failures"],
                    charge=charge, rhs=rhs, elapsed_seconds=r["elapsed_seconds"])
        if r["exact_check"]["exact_primal_verified"]:
            proof = reconstruct(spec, chosen, units, charge, rhs, r["primal"]["values"])
            conic.write_json(sub / "prices.json", proof)
            info["upper"] = proof["bound"]
            if r["exact_check"]["exact_optimum_verified"]:
                # This diagnostic only belongs to the selected rows.
                x = {spec[0][int(row["name"][7:])]: Q(v)
                     for row, v in zip(problem["blocks"], r["dual"]["scalar_multipliers"], strict=True)
                     if row["name"].startswith("column_") and Q(v)}
                assert x.get(charge, 0) == proof["bound"] and x.get(rhs, 0) <= 1
                info["selected_counts"] = {k: v for k, v in x.items() if k.startswith("face_units_")}
        completed[target] = info
        print(target, info["restricted_status"], str(info.get("upper"))[:90], flush=True)
        del problem, r
        gc.collect()
    return completed


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    p = ArgumentParser()
    p.add_argument("--model", type=Path, required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--mode", choices=("counts", "population"), default="counts")
    p.add_argument("--targets", nargs="+", default=["vertices", "facets"])
    p.add_argument("--seconds", type=int, default=100)
    args = p.parse_args()
    folder = (ROOT / args.model).resolve()
    assert folder.is_relative_to(ROOT / "results") and args.name.isalnum() and 1 <= args.seconds <= 240
    out = folder / args.name
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, projected_lp_solver as solver
    from research.global_formulation import projected_soplex as exact, solver_gate as gate

    def bind():
        source = gate.file_digest(folder / "model.json")
        reg = gate.check_registered_input(source, folder / "registration/result.json")
        ready = gate.verify_native(folder / "ready/input.dat-s", folder / "ready/solver_ready.json")
        assert ready["frozen_input_sha256"] == source
        parent = read(folder / "result.json")
        assert parent["model_sha256"] == source
        assert parent["objective_sha256"] == gate.file_digest(folder / "objective.json")
        refs = [__file__, DESCRIPTION, conic.__file__, solver.__file__, exact.__file__, gate.__file__,
                "scripts/solve_compact_angular_upper.py", "scripts/solve_compact_angular_lp.py",
                "research/global_formulation/compact_angular_links.md", folder / "result.json"]
        return dict(original=source, registration=reg, preflight=ready,
                    source_bindings={str((ROOT/f).resolve().relative_to(ROOT)): gate.file_digest(ROOT/f)
                                     for f in refs})

    source = bind()
    out.mkdir()
    conic.write_json(out / "source.json", source)
    results = solve(folder, out, args, conic, solver, exact)
    gc.collect()
    files = ["source.json", "selection.json"]
    raw = read(folder / "model.json")
    checked = 0
    for name, info in results.items():
        files.append(name+"/result.json")
        if "upper" in info:
            f = name+"/prices.json"
            files.append(f)
            proof = read(out / f)
            assert (proof["charge"], proof["rhs"]) == (info["charge"], info["rhs"])
            assert Q(proof["bound"]) == info["upper"]
            info["verified_on_original"] = verify(raw, proof)
            checked += 1
    assert source == bind()
    conic.write_json(out / "result.json", dict(status="COUNT_PRICE_SEARCH_REPLAYED",
        model_sha256=source["original"], verified_identities=checked, searches=results,
        requested=args.targets, all_targets_visited=len(results)==len(args.targets),
        evidence={f: gate.file_digest(out / f) for f in files},
        full_primal_claimed=False, slack_optimum_claimed=False, accepted_bounds_changed=False))
    print("Checked original identities", checked, flush=True)


if __name__ == "__main__":
    main()
