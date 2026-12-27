"""Reconcile wall-cover records with the complete geometric rank reductions."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re

from check_compact_wall_cover import hashes

ROOT = Path(__file__).resolve().parents[1]
HERE = "research/global_formulation/compact_walls/"
DRIVER = "scripts/check_compact_wall_cover.py"
LABELS = (3, 4, 5, 7, 8, 9)


def flag_domains(n):
    """All partitions left by the single-bond and singleton inequalities."""
    assert n in (11, 12)
    out = {}
    # Thousandths rounded down. Twice each singles contribution in
    # the last line avoids rounding the half-pair count to an integer.
    def lower(r):
        return (0, 0, 267, 317, 381, 414, 451, 474, 500, 517, 536, 540, 540)[r]

    def extend(parts, balance, maximum):
        if balance == 0:
            singles = sum(r == 1 for r, _ in parts)
            price = 2*sum(lower(r) for r, _ in parts)+(singles*267 if singles>=2 else 0)
            if price >= 2000:
                return
            key = "+".join(t+str(r) for r, t in parts)
            assert key not in out
            out[key] = dict(dimension=n, pure=0, outside=n-parts[0][0])
            return
        for r in range(min(maximum, balance), 0, -1):
            allowed = "A"+("D" if r >= 4 else "")+("E" if r in (6, 7, 8) else "")
            for t in allowed:
                if parts and r == parts[-1][0] and t < parts[-1][1]:
                    continue
                extend(parts+[(r,t)], balance-r, r)

    extend([], n, n)
    return out


def domains(n, target):
    """Type names with their required outside diagram and cap hypotheses."""
    out = {}

    def add(large, rank, suffix, pure=False):
        for a in large:
            for b in suffix:
                key = f"{a}{rank}" + (f":{b}" if b else "")
                assert key not in out
                out[key] = dict(dimension=n, pure=int(pure), outside=b)

    if n in (11, 12):
        assert target == 10000
        return flag_domains(n)
    if n == 7:
        assert target in (7100, 7500)
        larger = target > 7100
        labels = range(3, 11) if larger else LABELS
        add("ABDE", 7, (0,))
        add("ABDE", 6, (1,), True)
        add("ABD", 5, labels, not larger)
        add("ADH", 4, (31, 32, 35))
        add("ADH", 4, [100+k for k in labels])
        if larger:
            add("ADH", 4, (111,))
            add("ABH", 3, (131, 132, 135))
            add("ABH", 3, [100*k+j for k in LABELS for j in range(3, 12)])
        assert len(out) == (239 if larger else 53)
    elif n == 8:
        assert target == 7900
        def combine(leading, rank, *factors):
            names = [x+str(rank) for x in leading]
            for factor in factors:
                names = [a+"+"+b for a in names for b in factor]
            for key in names:
                assert key not in out
                out[key] = dict(dimension=n, pure=int(6 <= rank <= 7), outside=8-rank)
        dihedrals = [f"I{k}" for k in LABELS]
        triples = ["A3", "B3", "H3"]
        combine("ABDE", 8)
        combine("ABDE", 7, ["A1"])
        combine("ABDE", 6, dihedrals)
        combine("ADH", 4, ["A4", "D4", "H4"])
        combine("ADH", 4, triples, ["A1"])
        combine("ADH", 4, dihedrals, [f"I{k}" for k in range(3, 13)])
        combine("ABH", 3, triples, dihedrals)
        combine("ADH", 4, dihedrals, ["A1+A1"])
        assert len(out) == 302
    elif n in (9, 10):
        assert 9000 <= target <= 10000
        add("ABD", n, (0,), True)
        add("ABDE" if n == 9 else "ABD", n-1, (1,), True)
        add("ABDE", n-2, LABELS, True)
        assert len(out) == (31 if n == 9 else 30)
    else:
        raise ValueError("no complete rank reduction registered")
    return out


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_region(text, n, cutoff):
    """Each test splits the same actual data, before any price is applied."""
    if not text:
        return ()
    out = []
    for literal in text.split(","):
        m = re.fullmatch(r"([1-9]|1[0-2])(F|P|[YLCT][1-9][0-9]*)(0|1)", literal)
        assert m, literal
        i, token, branch = m.groups()
        assert int(i) <= n
        if token[0] == "C":
            assert 1 <= int(token[1:]) <= n
        if token[0] == "L":
            assert 2 <= int(token[1:]) <= cutoff
        if token[0] == "T":
            assert 0 < int(token[1:]) < 10000
        if token[0] == "Y":
            assert 0 < int(token[1:]) < 16384
        out.append((i+token, int(branch)))
    return tuple(out)


def join_regions(proofs):
    """Return a full binary proof or None. One fixed orientation for all leaves."""
    if () in proofs:
        return [proofs[()]]
    for key in sorted({k[0][0] for k in proofs}):
        leaves = []
        for bit in (0, 1):
            child = join_regions({k[1:]: v for k, v in proofs.items() if k[0] == (key, bit)})
            if not child:
                break
            leaves.extend(child)
        else:
            return leaves
    return None


def audit(path, inputs, expected, n, target, floor7):
    record = json.loads(path.read_bytes())
    assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert record["checker_sha256"] == inputs[DRIVER]
    assert record["command"][0] == DRIVER
    lines = record["stdout"].splitlines()
    meta = json.loads(lines[0])
    assert meta["input_sha256"] == inputs, ("stale sources", path)
    assert meta["arguments"] == record["command"][1:]
    names = meta["arguments"][0].split(",")
    assert len(set(names)) == len(names) and set(names) <= set(expected)
    opts = {}
    for option in meta["arguments"][1:]:
        k, value = option.split("=", 1)
        assert k not in opts and value, option
        if k == "region":
            opts[k] = value
        else:
            assert re.fullmatch("[0-9]+", value), option
            opts[k] = int(value)
    assert opts["phase"] == 4 and opts["goal"] == opts.get("probe", 0) == 0
    assert not (opts.keys() & {"side", "sample", "replay"})
    assert 1 <= opts.get("slices", 4) <= 65536 and opts.get("symmetry", 0) in (0, 1)
    assert opts.get("high", 4096) <= 2**24 and opts.get("hi_first", 0) <= 2**24
    assert opts.get("root", 0) == 0 and opts.get("energy", 10000) == target
    assert opts.get("height", 550) >= 550 and opts.get("minor", 1) == 1
    assert opts.get("pure", 1) == 1 and opts.get("b6", 448) <= 597
    assert opts.get("b7", 607) <= floor7 and opts.get("b8", 6975) <= 7900
    assert 6 <= opts.get("labels", 9) <= 200
    code = opts.get("region", "")
    cutoff = opts.get("labels", 9)
    parts = parse_region(code, n, cutoff)
    orient = opts.get("half", 0)
    assert orient in (0, 1)
    assert all(int(k.split("T")[1]) < target for k, bit in parts if "T" in k)
    if n not in (9, 10):
        assert all(k not in opts for k in ("b6", "b7", "b8", "height"))
    assert lines[-1] == "Completed geometric checks. Inspect each scope for open boxes."
    starts = [i for i, s in enumerate(lines) if s.startswith("dimension ")]
    assert len(starts) == len(names)
    starts.append(len(lines)-1)
    for idx, name in enumerate(names):
        a, b = starts[idx:idx+2]
        chunk = lines[a:b]
        domain = expected[name]
        prefix = f"dimension {n} energy < {target}/10000 pure side {domain['pure']} "
        assert chunk[0].startswith(prefix), chunk[0]
        if n not in (9, 10):
            assert chunk[0] == prefix+"cap 0 face 0 simple 0"
        assert sum(s.startswith(f"{name} side {domain['outside']} axis profiles ")
                   for s in chunk) == 1
        assert sum(s.startswith("conditional scope ") for s in chunk) == 1
        assert [s for s in chunk if s.startswith("geometric subdomain ")] == (
            ["geometric subdomain " + code] if code else [])
        line = chunk[-2]
        info = re.fullmatch(
            r"conditional scope (\d+) axis (\d+) restriction (\d+) roots (\d+) "
            r"nodes (\d+) complete (\d+) boxes (\d+) open (\d+) checks (\d+) exact (\d+) .*",
            line)
        assert info, line
        scope, axis, limit, roots, nodes, full, boxes, open_, checks, certified = map(int, info.groups())
        assert scope == (1 << n)-1 and 0 < axis <= n and limit == 0
        assert len([s for s in chunk if s.startswith("root ")]) == roots
        assert certified <= checks and full <= nodes
        if chunk[-1] == ("REGION_COVERED" if parts else "COVERED"):
            assert open_ == 0 and not any(s.startswith("OPEN ") for s in chunk)
            initial, = [s for s in chunk if s.startswith("individual profiles ")]
            counts = initial.split(" sizes ", 1)[1].split(" checks ", 1)[0].split()
            assert len(counts) == n and roots == int(counts[axis-1].split("/")[0])
            assert nodes >= roots
            assert [int(s.split()[1]) for s in chunk if s.startswith("root ")] == list(range(1, roots+1))
            note = dict(source=str(path.relative_to(ROOT)), boxes=boxes, nodes=nodes,
                        checked_prices=certified)
            if code:
                note.update(region=code, cutoff=cutoff, half=orient)
            yield name, note
        else:
            assert chunk[-1] in ("STOPPED", "INCOMPLETE")
            yield name, None


def snapshot(path, inputs):
    # Freeze only the local checker sources. Every member must be byte
    # identical after compression and its hash is bound by every ledger.
    files = {key: (ROOT/key).read_text() for key in inputs}
    for key, value in files.items():
        assert value.encode() == (ROOT/key).read_bytes()
    data = json.dumps(files, sort_keys=True, separators=(",", ":")).encode()
    packed = gzip.compress(data, mtime=0)
    assert gzip.decompress(packed) == data
    output = path.resolve()
    assert output.is_relative_to(ROOT/"results") and output.name.endswith(".json.gz")
    with output.open("xb") as fh:
        fh.write(packed)
    assert archived_hashes(output) == inputs


def archived_hashes(path):
    members = json.loads(gzip.decompress(path.read_bytes()))
    assert DRIVER in members and "scripts/compact_active_set.c" in members
    assert HERE+"cover.cpp" in members
    for key in members:
        assert key in (DRIVER, "scripts/compact_active_set.c") or (
            Path(key).parent == Path(HERE) and Path(key).suffix in (".hpp", ".cpp"))
    return {key: hashlib.sha256(data.encode()).hexdigest() for key, data in members.items()}


def project(n, target, floor7, paths, snapshot_source=None):
    assert floor7 in (710, 750)
    inputs = archived_hashes(snapshot_source) if snapshot_source else hashes()
    expected = domains(n, target)
    covered = {}
    conditional = {}
    attempted = set()
    bindings = {}
    for path in paths:
        path = path.resolve()
        assert path.is_relative_to(ROOT/"results")
        bindings[str(path.relative_to(ROOT))] = digest(path)
        for name, proof in audit(path, inputs, expected, n, target, floor7):
            attempted.add(name)
            if proof is None:
                continue
            if "region" not in proof:
                covered[name] = proof
                continue
            cut = proof["cutoff"]
            parts = parse_region(proof["region"], n, cut)
            conditional.setdefault((name, cut, proof["half"]), {})[parts] = proof
    for (name, cutoff, half), records in conditional.items():
        group = join_regions(records)
        if group and name not in covered:
            covered[name] = dict(regions=group, cutoff=cutoff, half=half, **{
                k: sum(r[k] for r in group) for k in ("boxes", "nodes", "checked_prices")})
    assert inputs == (archived_hashes(snapshot_source) if snapshot_source else hashes())
    return dict(status="FULL_FAMILY_COVERAGE" if covered.keys() == expected.keys() else "PARTIAL_COVERAGE",
                dimension=n, energy_per_10000=target, floor7_per_1000=floor7, cases=len(expected),
                covered=covered, uncovered=sorted(set(expected)-covered.keys()),
                unattempted=sorted(set(expected)-attempted),
                inputs=inputs, ledgers=bindings, source_review="pending",
                accepted_bounds_changed=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("use the serial scientific watchdog with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dimension", type=int, choices=(7, 8, 9, 10, 11, 12), required=True)
    p.add_argument("--energy", type=int, required=True)
    p.add_argument("--b7", type=int, choices=(710, 750), default=710)
    files = p.add_mutually_exclusive_group()
    files.add_argument("--archive", type=Path, help="check against a saved source snapshot")
    files.add_argument("--freeze", type=Path, help="save matching sources for this record")
    p.add_argument("--list-domains", action="store_true")
    p.add_argument("ledgers", type=Path, nargs="*")
    args = p.parse_args()
    if args.list_domains:
        assert not args.ledgers and not args.archive and not args.freeze
        names = list(domains(args.dimension, args.energy))
        print(f"{len(names)} domains", ",".join(names))
        return
    assert args.ledgers
    result = project(args.dimension, args.energy, args.b7, args.ledgers, args.archive)
    if args.freeze:
        snapshot(args.freeze, result["inputs"])
    path = args.archive or args.freeze
    if path:
        result["archive"] = str(path.resolve().relative_to(ROOT))
        result["archive_sha256"] = digest(path.resolve())
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
