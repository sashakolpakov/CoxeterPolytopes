"""Compile conditional wall ranges for the common occupancy LP, without solving it."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import check_compact_wall_example as fixture
from check_compact_wall_scope import domains

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "research/global_formulation"
WALLS = SOURCE / "compact_walls"
CPP = SOURCE / "compact_wall_consensus.cpp"
PREVIOUS = SOURCE / "compact_wall_transport.cpp"
BASE = SOURCE / "compact_wall_flow.cpp"
ACTIVE = ROOT / "scripts/compact_active_set.c"


def key(path):
    return str(path.resolve().relative_to(ROOT))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def bindings():
    paths = [Path(__file__), CPP, BASE, PREVIOUS, ACTIVE, Path(fixture.__file__),
             ROOT / "scripts/check_compact_wall_scope.py",
             ROOT / "data/known_examples/bugaenko_compact_h8.json",
             ROOT / "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"]
    paths.extend(WALLS / (p+".hpp") for p in
                 ("interval", "metric", "meter", "block_price", "propose", "price"))
    return {key(p): digest(p.read_bytes()) for p in paths}


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    parser = argparse.ArgumentParser()
    parser.add_argument("--slices", required=True, type=int)
    parser.add_argument("--passes", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--dimension", type=int, choices=[9, 10])
    parser.add_argument("--depth",type=int,required=True)
    parser.add_argument("--rounds",type=int,required=True)
    parser.add_argument("--first",type=int,default=0)
    parser.add_argument("--limit",type=int,default=61)
    args = parser.parse_args()
    assert 0<=args.depth<=10 and 1<=args.rounds<=10
    assert 0<=args.first and 1<=args.limit<=61
    assert 1 <= args.slices <= 64 and 1 <= args.passes <= 40
    target = (ROOT / args.output).resolve()
    assert target.is_relative_to(ROOT / "results")
    start = bindings()
    target.mkdir()
    dimensions = [args.dimension] if args.dimension else [9, 10]
    meta = dict(input_sha256=start, slices=args.slices, passes=args.passes,
                dimensions=dimensions, depth=args.depth, rounds=args.rounds, first=args.first,limit=args.limit,controls={}, frames={}, accepted_bounds_changed=False)
    with tempfile.TemporaryDirectory() as tmp:
        obj, exe, raw = (Path(tmp)/s for s in ("active.o", "bounds", "table.txt"))
        # Import the frozen event definitions without modifying the parent.
        header, sep, _ = BASE.read_text().partition("\nint main(")
        assert sep and "}\n" in header
        (Path(tmp)/"wall_events.hpp").write_text(header+"\n")
        header, sep, _ = PREVIOUS.read_text().partition("\nint main(")
        assert sep and "}\n" in header
        (Path(tmp)/"wall_transport.hpp").write_text(header+"\n")
        flags = ["-O3", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra"]
        subprocess.run(["/usr/bin/clang", *flags, "-c", ACTIVE, "-o", obj], check=True)
        subprocess.run(["/usr/bin/clang++", "-std=c++20", *flags, "-I", str(tmp), "-I", str(SOURCE), CPP, obj, "-o", exe], check=True)
        assert bindings() == start

        def run(name, token, data=None):
            main, _, side = name.partition(":")
            answer = subprocess.run([exe, main, side or "0", str(args.slices), str(args.passes), raw, str(args.depth), str(args.rounds)],
                                    text=True, input=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if answer.returncode:
                print(name,answer.stdout,answer.stderr,flush=True)
                answer.check_returncode()
            print(answer.stdout.strip(), answer.stderr.strip(), flush=True)
            m = re.fullmatch(r"(\w+) side (\d+) profiles (\d+) individual (\d+) active (\d+) "
                             r"pairs (\d+) prices (\d+) certified (\d+)\n", answer.stdout)
            assert m and m[1] == main and int(m[2]) == int(side or 0)
            src = raw.read_bytes()
            packed = gzip.compress(src, compresslevel=2, mtime=0)
            assert gzip.decompress(packed) == src
            output = target / (token+".txt.gz")
            with output.open('xb') as stream:
                stream.write(packed)
            assert gzip.decompress(output.read_bytes()) == src
            original = Path(str(raw)+".contacts").read_bytes()
            packed_observations = gzip.compress(original,compresslevel=2,mtime=0)
            observations = target / (token+".contacts.txt.gz")
            with observations.open('xb') as stream:
                stream.write(packed_observations)
            assert gzip.decompress(observations.read_bytes()) == original
            detail = dict(path=key(observations),sha256=digest(packed_observations),raw_sha256=digest(original),
                          count=len(original.splitlines())-1)
            return dict(observations=detail,path=key(output), sha256=digest(packed), raw_sha256=digest(src),
                        profiles=int(m[3]), individual=int(m[4]), active=int(m[5]),transport=answer.stderr.strip(),
                        pairs=int(m[6]), prices=int(m[7]), certified=int(m[8]))

        chamber = fixture.radius(fixture.example())
        for idx in chamber[-1]:
            payload = fixture.encode(chamber, idx)
            control = run("X8", "H8_"+str(idx), payload)
            assert control["active"] >= 3 and control["pairs"] >= 3
            meta["controls"][idx] = dict(control, input=payload)
        assert len(meta["controls"]) == 2
        scope=[(d,k) for d in dimensions for k in domains(d,10000)]
        cover=scope[args.first:args.first+args.limit]
        assert cover
        for d,name in cover:
            tag = str(d)+"_"+name.replace(":", "_")
            assert name not in meta["frames"]
            meta["frames"][name] = run(name, tag)
    assert bindings() == start
    meta["status"] = ("FULL_CONDITIONAL_TABLES" if cover==scope else "CONDITIONAL_SLICE_ONLY")
    (target/"result.json").write_text(json.dumps(meta, sort_keys=True, indent=2)+"\n")
    print(meta["status"], len(meta["frames"]), "in", dimensions, flush=True)


if __name__ == "__main__":
    main()
