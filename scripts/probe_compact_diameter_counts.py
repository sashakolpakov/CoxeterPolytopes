"""Test how much the count-only prices on an existing angular LP can prove."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

import compact_angular_stream as stream
import solve_compact_angular_counts as counts
from solve_compact_angular_counts import ROOT, read, inherited_lock

NOTE = "research/global_formulation/compact_angular_diameter_counts.md"
UNIT = "face_units_0"


def collect(path, digest, n, extended):
    """Select price indices by sign. Every unselected multiplier is set to zero."""
    prefixes = counts.COUNT+(f"surviving_{n}_",)
    if extended:
        prefixes += ("series_moment_", "rp_count_", "rp_ordinary_", "rp_pair_count_",
                     "link_", "eight_with_product_", "eight_mark_", "eight_product_")
    blocks, equalities, ge, eq, units, feature = [], [], [], [], set(), []
    with path.open(encoding="ascii", newline="") as f:
        r = stream.Reader(f)
        assert r.accept('{"blocks":[')
        ng = 0
        for block in r.array_items():
            [[row]] = block["entries"]
            index = ng
            ng += 1
            if "" in row:
                continue
            if len(row) == 1:
                v, a = next(iter(row.items()))
                if a == "1":
                    units.add(v)
                    continue
            if not any(v.startswith(prefixes) for v in row):
                continue
            if any(not v.startswith(prefixes) and Q(x) > 0 for v, x in row.items()):
                continue
            ge.append(index)
            blocks.append(dict(name=block["name"], entries=[[{v: Q(a) for v, a in row.items()}]]))
        assert r.accept(',"equations":[')
        equations = list(r.array_items())
        assert r.accept(",")
        tail = r.tail()
        assert r.digest.hexdigest() == digest
    meta = tail["metadata"]
    assert meta["threshold"] == meta["upper_dimension"] == n and meta["regime"] == "angle"
    assert set(tail["variables"]) == units
    for i, (tag, row) in enumerate(zip(meta["equality_labels"], equations, strict=True)):
        if tag.startswith("feature_marginal_phi"):
            feature.append(i+ng)
        elif not all(v.startswith(prefixes) for v in row):
            continue
        assert "" not in row
        eq.append(i+ng)
        equalities.append({v: Q(a) for v, a in row.items()})
    assert len(feature) == 26 and set(feature) <= set(eq)
    names = set().union(*(b["entries"][0][0] for b in blocks), *equalities)
    assert names <= units
    blocks += [dict(name="price_unit_"+v, entries=[[{v: Q(1)}]]) for v in sorted(names)]
    return sorted(names), blocks, equalities, dict(inequality=ge, equation=eq, features=feature,
        source_inequalities=ng, source_equations=len(equations), source_variables=len(units))


def evaluate(path, digest, points, selection):
    """Reopen the original input. Test even rows that received no price."""
    active = set(selection["inequality"]+selection["equation"])
    failures = {tag: Counter() for tag in points}
    first = {tag: [] for tag in points}
    with path.open(encoding="ascii", newline="") as f:
        r = stream.Reader(f)
        i = 0
        for kind, token in (("ge", '{"blocks":['), ("eq", ',"equations":[')):
            assert r.accept(token)
            for obj in r.array_items():
                row = obj["entries"][0][0] if kind == "ge" else obj
                for tag, point in points.items():
                    value = Q(row.get("", 0))
                    for v, a in row.items():
                        if v in point:
                            value += Q(a)*point[v]
                    bad = value < 0 or (kind == "eq" and value)
                    if bad:
                        assert i not in active, (i, tag)
                        failures[tag][kind] += 1
                        if len(first[tag]) < 12:
                            first[tag].append([i, value])
                i += 1
            if kind == "ge":
                assert i == selection["source_inequalities"]
        assert r.accept(",")
        names = set(r.tail()["variables"])
        assert r.digest.hexdigest() == digest
    assert i == selection["source_inequalities"]+selection["source_equations"]
    for x in points.values():
        assert x.keys() <= names and all(a > 0 for a in x.values())
    return dict(rows=i, columns=len(names), failed=failures, first=first, omitted_coordinates_zero=True)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--seconds", type=int, default=100)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    assert args.name.isalnum() and 1 <= args.seconds <= 220
    folder = (ROOT/args.model).resolve()
    out = folder/args.name
    assert folder.is_relative_to(ROOT/"results") and not out.exists()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate, projected_soplex as exact
    from research.global_formulation import projected_lp_solver
    path = folder/"model.json"
    def bind():
        digest = gate.file_digest(path)
        reg = gate.check_registered_input(digest, folder/"registration/result.json")
        pre = gate.verify_native(folder/"ready/input.dat-s", folder/"ready/solver_ready.json")
        assert digest == pre["frozen_input_sha256"] == read(folder/"result.json")["model_sha256"]
        assert read(folder/"result.json")["objective_sha256"] == gate.file_digest(folder/"objective.json")
        refs = [__file__, stream.__file__, counts.__file__, exact.__file__, gate.__file__,
                conic.__file__, projected_lp_solver.__file__, ROOT/NOTE, folder/"result.json",
                ROOT/"scripts/solve_compact_angular_lp.py", ROOT/"research/global_formulation/compact_angular_links.py"]
        return dict(original=digest, registration=reg, preflight=pre, arguments=sys.argv[1:],
                    sources={str(Path(f).resolve().relative_to(ROOT)): gate.file_digest(Path(f)) for f in refs})
    source = bind()
    out.mkdir()
    conic.write_json(out/"source.json", source)
    n = int(folder.parent.name[1:])
    assert n in (9, 10)
    names, blocks, equations, selection = collect(path, source["original"], n, args.extended)
    conic.write_json(out/"selection.json", selection)
    vertex = f"face_units_{n}"
    families = ("B8", "D8", "E8") if n == 9 else ("D9",)
    count = {f"face_single_{n-1}_{T}": Q(1) for T in families}
    assert set(count) | {UNIT, vertex} <= set(names)
    blocks.append(dict(name="count_scale", entries=[[{"": Q(1), vertex: Q(-1)}]]))
    print("Count prices", len(names), len(blocks), len(equations), flush=True)
    points, results = {}, {}
    for tag, objective, extra in (("ray", count, [{UNIT: Q(1)}]), ("positive", {UNIT: Q(1)}, [])):
        problem = conic.model(names, blocks, equations+extra)
        response = exact.solve_lp(problem, objective, seconds=args.seconds, output=out/tag)
        results[tag] = dict(status=response["status"], verified=response["exact_check"])
        if response["exact_check"]["exact_primal_verified"]:
            x = {v: Q(a) for v, a in response["primal"]["values"].items() if Q(a)}
            assert all(a>0 for a in x.values()) and x.get(vertex, 0) <= 1
            assert tag != "ray" or UNIT not in x
            points[tag] = x
        print(tag, response["status"], str(response["exact_check"].get("lower_bound"))[:120], flush=True)
        del response, problem
        gc.collect()
    def edges(x):
        return sum((x.get(v, Q(0)) for v in count), Q(0))
    if len(points) == 2 and edges(points["ray"]) > 0 and UNIT in points["positive"]:
        x = Counter(points["positive"])
        factor = 2*x[UNIT]/edges(points["ray"])
        for v, a in points["ray"].items():
            x[v] += factor*a
        points["combined"] = {v: a/(1+factor) for v, a in x.items()}
        assert edges(points["combined"]) >= 2*points["combined"][UNIT] > 0
        assert points["combined"][vertex] <= 1
    conic.write_json(out/"points.json", points)
    stats = {tag: dict(edges=edges(x), unit=x.get(UNIT, Q(0)), vertices=x.get(vertex, Q(0)))
             for tag, x in points.items()}
    del names, blocks, equations
    gc.collect()
    fresh = read(out/"points.json")
    saved = {tag: {k: Q(a) for k, a in v.items()} for tag, v in fresh.items()}
    assert saved == points
    replay = evaluate(path, source["original"], saved, selection)
    assert bind() == source
    files = {str(p.relative_to(out)): gate.file_digest(p) for p in out.rglob("*") if p.is_file()}
    conic.write_json(out/"result.json", dict(status="SELECTED_COUNT_DIAGNOSTIC_CHECKED", scope=n, files=files,
        original=source["original"], searches=results, selected_points=stats, original_replay=replay,
        full_positive_point_claimed=False, accepted_bounds_changed=False))
    print("combined", "combined" in points, "omitted failures", replay["failed"], flush=True)


if __name__ == "__main__":
    main()
