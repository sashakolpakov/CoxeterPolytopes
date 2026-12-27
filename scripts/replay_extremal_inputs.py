"""Serial adapter for the pinned Part III second implementation.

Use CPython 3.12 under the repository watchdog with --parent-lock.
Pass an extracted, private working directory containing source.tar.gz.
Run one or more groups per batch. Only the final batch may use 'finish'.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile

REVISION = "e62f75c70099f1cfea315871f10e6ac839b3c90f"
DIGEST = "96162bc7044de8f0f4ce425a67a78b651fac808adc8f4f34b9575dde21bd9f8a"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_sources(root):
    archive = root / "source.tar.gz"
    assert digest(archive) == DIGEST
    seen = set()
    with tarfile.open(archive, 'r:gz') as bundle:
        for member in bundle:
            key = Path(member.name).relative_to("CoxeterDimBound-" + REVISION)
            if member.isdir() or not key.parts or key.parts[0] not in ("partIII", "second"):
                continue
            assert member.isfile() and '..' not in key.parts and key not in seen
            path = root / key
            assert path.resolve() == path and path.read_bytes() == bundle.extractfile(member).read()
            seen.add(key)
    for directory in (root / "partIII", root / "second"):
        for path in directory.rglob("*"):
            assert not path.is_symlink()
            if path.is_file() and (path.suffix == ".py" or directory.name == "partIII"):
                assert path.relative_to(root) in seen
    print("pinned inputs", REVISION, DIGEST, len(seen), flush=True)


def main():
    if not __debug__ or sys.version_info[:2] != (3, 12):
        raise RuntimeError("Use Python 3.12 with assertions")
    root = Path(sys.argv[1]).resolve()
    groups = sys.argv[2:]
    assert groups and 'finish' not in groups[:-1]
    verify_sources(root)
    second = root / 'second'
    cmd = [sys.executable, '-E', '-B', '-S', '-X', 'utf8', '-u']
    for group in groups:
        if group == 'finish':
            subprocess.run(cmd + ['summary.py'], cwd=second, check=True)
            print((second / 'SUMMARY.json').read_text())
            continue
        # Import only run.task. The upstream __main__ starts four simultaneous jobs.
        subprocess.run(cmd + ['-c', 'import run,sys; run.task(sys.argv[1])', group],
                       cwd=second, check=True)
    logs = second / 'logs'
    for record in sorted(logs.glob('*.json')):
        print(record.stem, digest(record), digest(record.with_suffix('.log')))
    print('batches', json.dumps(groups), 'dispatched jobs to date', len(list(logs.glob('*.json'))))


if __name__ == '__main__':
    main()
