"""Dualize the existing extended count selection, with no new row assumptions.

Each search prices original rows to bound one measured count by b times
the number of vertices. The dual point to that price search is a trial on
the selected rows. Reopen the full original for both directions.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
import gc
import os
from pathlib import Path
import sys

import probe_compact_diameter_counts as counts
from probe_compact_diameter_counts import ROOT, UNIT, stream, read, inherited_lock


def replay(path, digest, selection, proofs):
    """Check price identity, including all unused coordinates, on the source."""
    forms = {}
    units = set()
    active = set(selection["inequality"] + selection["equation"])
    for name, proof in proofs.items():
        assert proof["bound"] >= 0 and set(proof["prices"]) <= active
        forms[name] = defaultdict(Q, {name: Q(1), proof["rhs"]: -proof["bound"]})
    with path.open(encoding="ascii", newline="") as f:
        r = stream.Reader(f)
        i = 0
        for scalar, token in ((True, '{"blocks":['), (False, ',"equations":[')):
            assert r.accept(token)
            for obj in r.array_items():
                row = obj["entries"][0][0] if scalar else obj
                if scalar and len(row) == 1 and next(iter(row.values())) == "1":
                    units.add(next(iter(row)))
                for name, proof in proofs.items():
                    a = proof["prices"].get(i)
                    if a:
                        assert not scalar or a > 0
                        for v, c in row.items():
                            forms[name][v] += a * Q(c)
                i += 1
            if scalar:
                assert i == selection["source_inequalities"]
        assert r.accept(",")
        assert units == set(r.tail()["variables"]) and "" not in units
        assert r.digest.hexdigest() == digest
    assert i == selection["source_inequalities"] + selection["source_equations"]
    for name, form in forms.items():
        assert form.keys() <= units and all(a <= 0 for a in form.values())
        proofs[name]["nonnegative_unit_prices"] = {v: -a for v, a in form.items() if a}


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--probe", type=Path, required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--seconds", type=int, default=160)
    p.add_argument("--targets", nargs="+", default=[UNIT])
    args = p.parse_args()
    assert args.name.isalnum() and 1 <= args.seconds <= 220
    probe = (ROOT / args.probe).resolve()
    base, out = probe.parent, probe.parent / args.name
    assert base.is_relative_to(ROOT / "results") and not out.exists()
    assert len(set(args.targets)) == len(args.targets)
    assert all(k == UNIT or k.startswith("face_single_") and k.replace("_", "").isalnum()
               for k in args.targets)
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate, projected_soplex as exact
    prior = read(probe / "result.json")
    source = read(probe / "source.json")
    n = prior["scope"]
    assert n in (9, 10) and "--extended" in source["arguments"]
    assert prior["status"] == "SELECTED_COUNT_DIAGNOSTIC_CHECKED"
    path = base / "model.json"

    def bind():
        assert all(gate.file_digest(ROOT / k) == h for k, h in source["sources"].items())
        assert all(gate.file_digest(probe / k) == prior["files"][k]
                   for k in ("selection.json", "source.json"))
        digest = gate.file_digest(path)
        assert digest == prior["original"] == source["original"] == read(base/"result.json")["model_sha256"]
        assert gate.check_registered_input(digest, base/"registration/result.json") == source["registration"]
        pre = gate.verify_native(base/"ready/input.dat-s", base/"ready/solver_ready.json")
        assert digest == pre["frozen_input_sha256"]
        assert gate.file_digest(base/"objective.json") == read(base/"result.json")["objective_sha256"]
        refs = (Path(__file__), Path(counts.__file__), probe/"result.json", probe/"source.json",
                ROOT/"research/global_formulation/compact_angular_counts.md")
        return dict(original=digest, arguments=sys.argv[1:], preflight=pre,
                    bindings={str(f.resolve().relative_to(ROOT)): gate.file_digest(f) for f in refs})

    bindings = bind()
    out.mkdir()
    conic.write_json(out/"source.json", bindings)
    names, blocks, equations, sel = counts.collect(path, bindings["original"], n, True)
    assert sel == read(probe / "selection.json")
    assert len(blocks) == len(sel["inequality"]) + len(names)
    rank = {v: j for j, v in enumerate(names)}

    def indices(row):
        return {rank[v]: a for v, a in row.items()}, Q(0)

    spec = (names, [indices(b["entries"][0][0]) for b in blocks[:len(sel["inequality"])]],
            [indices(row) for row in equations])
    del blocks, equations
    mapped = sel["inequality"] + sel["equation"]
    assert len(mapped) == len(set(mapped)) == len(spec[1]) + len(spec[2])
    chosen = range(len(mapped))
    rhs = f"face_units_{n}"
    proofs, points, searches = {}, {}, {}
    for name in args.targets:
        problem = counts.counts.search_lp(spec, chosen, name, rhs, conic)
        print(name, len(chosen), len(problem["blocks"]), flush=True)
        response = exact.solve_lp(problem, {"bound": Q(-1)}, seconds=args.seconds, output=out/name)
        check = response["exact_check"]
        searches[name] = dict(verified=check, status=response["status"])
        if check["exact_primal_verified"]:
            y = response["primal"]["values"]
            assert {f"w{i}" for i in chosen} | {"bound"} == y.keys()
            proofs[name] = dict(rhs=rhs, bound=Q(y["bound"]),
                 prices={mapped[i]: Q(y[f"w{i}"]) for i in chosen if Q(y[f"w{i}"])})
        if check["exact_dual_verified"]:
            x = {names[int(row["name"][7:])]: Q(a)
                 for row, a in zip(problem["blocks"], response["dual"]["scalar_multipliers"], strict=True)
                 if row["name"].startswith("column_") and Q(a)}
            assert all(a > 0 for a in x.values()) and x.get(rhs, 0) <= 1
            if check["exact_optimum_verified"]:
                assert proofs[name]["bound"] == x.get(name, 0)
            points[name] = x
        print(response["status"], "unit", points.get(name, {}).get(UNIT, 0), flush=True)
        del problem, response
        gc.collect()
    del spec, rank
    gc.collect()
    conic.write_json(out/"points.json", points)
    restored = {k: {v: Q(a) for v, a in x.items()} for k, x in read(out/"points.json").items()}
    assert restored == points
    replay(path, bindings["original"], sel, proofs)
    failures = counts.evaluate(path, bindings["original"], restored, sel)
    conic.write_json(out/"prices.json", proofs)
    assert read(out/"prices.json") == conic.plain(proofs)
    assert bind() == bindings
    files = {str(f.relative_to(out)): gate.file_digest(f) for f in out.rglob("*") if f.is_file()}
    conic.write_json(out/"result.json", dict(status="EXTENDED_COUNT_PRICES_REPLAYED", scope=n, files=files,
        original=bindings["original"], searches=searches, original_replay=failures,
        verified_upper={k: v["bound"] for k, v in proofs.items()},
        full_feasibility_claimed=False, accepted_bounds_changed=False))
    print("bounds", {k: str(v["bound"]) for k, v in proofs.items()}, failures["failed"], flush=True)


if __name__ == "__main__":
    main()
