"""Repeat one open wall box under several groups of necessary inequalities.

This is an ablation diagnostic only. Check complete scopes with the ordinary
cover driver and audit, which do not accept these records as family prices.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import time
from pathlib import Path

from check_compact_wall_cover import ROOT, compiled, hashes


def box(path, case, number):
    r = json.loads(path.read_bytes())
    names = r["command"][1].split(",")
    blocks = r["stdout"].split("\ndimension ")[1:]
    if len(blocks) != len(names):
        raise ValueError("incomplete input")
    block = blocks[names.index(case)]
    lines = block.split(f"\nOPEN #{number} ", 1)[1].splitlines()
    print("original", lines[0][:220])
    labels = []
    for line in lines[1:]:
        m = re.fullmatch(r"(\d+\[[^ ]+\]/\d+(?:@[^ ]+)?) s=.*", line)
        if not m:
            break
        labels.append(m.group(1))
    if not labels:
        raise ValueError("no labels in input")
    print("sample", *labels)
    return "sample="+"|".join(labels)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("use the serial scientific watchdog")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    p.add_argument("case")
    p.add_argument("--number", type=int, default=1)
    p.add_argument("--try", dest="variants", action="append", required=True)
    p.add_argument("settings", nargs="*")
    args = p.parse_args()
    if not args.record.resolve().is_relative_to(ROOT/"results"):
        raise ValueError("supply an original result in the repository")
    frozen = hashes()
    sample = box(args.record, args.case, args.number)
    base = dict(s.split("=", 1) for s in args.settings)
    print("DIAGNOSTIC ONLY", hashlib.sha256(args.record.read_bytes()).hexdigest(),
          "input_sha256", json.dumps(frozen), flush=True)
    with compiled(frozen) as exe:
        for spec in args.variants:
            name, _, detail = spec.partition(":")
            opts = {**base, **dict(k.split("=", 1) for k in detail.split(",") if k)}
            if not all(re.fullmatch("[a-z0-9_]+", k) and v.isdecimal() for k, v in opts.items()):
                raise ValueError("only integer options are allowed")
            command = [exe, args.case, *[f"{k}={v}" for k, v in opts.items()], sample]
            start = time.perf_counter()
            run = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True)
            duration = time.perf_counter()-start
            m = re.search(r"DIAGNOSTIC ONLY boxes (\d+) open (\d+) cutoff (\d+)", run.stdout)
            if not m:
                raise RuntimeError("missing diagnostic status")
            cells, left, cutoff = (int(a) for a in m.groups())
            if left:
                line = run.stdout.split("\nOPEN #", 1)[1].splitlines()[0]
                result = "open "+line.split("price? ")[1].split()[0]
            elif cutoff:
                result = "unfinished"
            else:
                result = "price"
            print("trial", name, result, "boxes", cells, "elapsed", f"{duration:.3f}")
            for line in run.stdout.splitlines():
                if line.startswith(("no continuation", " complete ", " omitted ", " polygon ")):
                    print(line)
            print(flush=True)
    if hashes() != frozen:
        raise RuntimeError("changed checker inputs")


if __name__ == "__main__":
    main()
