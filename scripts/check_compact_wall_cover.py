#!/usr/bin/env python3
"""Build and run the shared-wall geometric checker serially under the watchdog."""
from contextlib import contextmanager
import hashlib
import json
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "research/global_formulation/compact_walls"
ACTIVE = ROOT / "scripts/compact_active_set.c"


def hashes():
    files = [Path(__file__).resolve(), ACTIVE, *sorted(SOURCE.glob("*.hpp")),
             SOURCE / "cover.cpp"]
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files}


@contextmanager
def compiled(frozen):
    with tempfile.TemporaryDirectory() as d:
        active, executable = Path(d) / "active.o", Path(d) / "cover"
        flags = ["-O3", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra"]
        subprocess.run(["/usr/bin/clang", *flags, "-c", ACTIVE, "-o", active], check=True)
        subprocess.run(["/usr/bin/clang++", "-std=c++20", *flags, SOURCE / "cover.cpp",
                        active, "-o", executable], check=True)
        if hashes() != frozen:
            raise RuntimeError("inputs changed during build")
        yield executable


def replay(name, tag):
    """Recover a previous printed diagnostic, never a family certificate."""
    if not tag.isdecimal():
        raise ValueError("use a numeric wall-cover record number")
    path = ROOT / "results" / f"compact_cw{tag}_20261223.json"
    record = json.loads(path.read_bytes())
    names = record["command"][1].split(",")
    log = re.split(r"\n[A-Z][0-9:]+ side [0-9]+ axis profiles ", record["stdout"])[1:]
    if len(log) != len(names):
        raise ValueError("incomplete log")
    rows = log[names.index(name)].split("\nOPEN #1 ", 1)[1].splitlines()[1:]
    sample = []
    for line in rows:
        found = re.fullmatch(r"(\d+\[[^ ]+\]/\d+(?:@[^ ]+)?) s=.*", line)
        if not found:
            break
        sample.append(found.group(1))
    if not sample:
        raise ValueError("no recorded open interval")
    print("DIAGNOSTIC", path.name, hashlib.sha256(path.read_bytes()).hexdigest(),
          name, sample, flush=True)
    return "sample=" + "|".join(sample)


def main():
    if not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("run with the shared-lock scientific watchdog")
    if len(sys.argv) < 2:
        raise ValueError("give comma separated families followed by options")
    frozen = hashes()
    print(json.dumps({"input_sha256": frozen, "arguments": sys.argv[1:]}), flush=True)
    with compiled(frozen) as executable:
        for name in sys.argv[1].split(","):
            options = [replay(name, opt[7:]) if opt.startswith("replay=") else opt
                       for opt in sys.argv[2:]]
            subprocess.run([executable, name, *options], check=True)
    print("Completed geometric checks. Inspect each scope for open boxes.", flush=True)


if __name__ == "__main__":
    main()
