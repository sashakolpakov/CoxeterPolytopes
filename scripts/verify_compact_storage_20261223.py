"""Check byte-identical transparent filesystem compression of owned LP build products.

The same paths and hashes stay usable by every checker. No production
model, receipt, proof source or certificate file is an eligible target.
"""
from pathlib import Path
import argparse,hashlib,json,os,shutil,stat,subprocess,sys,tempfile

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/"results/compact_distance_20261223"
# These are generated intermediate representations from this research run.
FILES=("pass1/compiled.exact.json","pass1/reduction_proof.exact.json",
       "pass1/substitutions.exact.json","ready/equilibrated.exact.json",
       "ready/equilibrated_substitutions.exact.json","ready/equilibration.exact.json",
       "ready/initial.dat","ready/input.dat-s")
OLD=("n9/perm1lp","n9/spec1lp","n10/spec1lp","n9/trans1lp","n9/flow1lp","n10/flow1lp")
LATER=("n9/ang1lp","n9/grp1lp","n9/arc1lp","n9/pol1lp","n9/size1lp","n9/hl1lp","n10/hl1lp",
       "n9/mx1lp","n10/mx1lp","n9/qd1lp","n10/qd1lp")
PILOT=("n9/perm1lp/pass1/substitutions.exact.json",)


def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        while buf:=f.read(1024*1024):
            h.update(buf)
    return h.hexdigest()


def available(need):
    f=shutil.disk_usage(ROOT)
    return 100*(f.free-need)>=2*f.total


def check(f,out):
    assert f.resolve()==f and f.is_relative_to(BASE)
    s=f.lstat()
    assert stat.S_ISREG(s.st_mode) and s.st_uid==os.getuid()
    name=str(f.relative_to(ROOT))
    if s.st_nlink!=1 or s.st_blocks*512<s.st_size*3//4 or s.st_size<4*1024**2:
        return dict(name=name,status="already_small_or_shared")
    if not available(s.st_size+32*1024**2):
        return dict(name=name,status="insufficient_staging_space")
    h=digest(f)
    before=s.st_blocks*512
    def identity(t):
        return (t.st_uid,t.st_gid,t.st_size,stat.S_IMODE(t.st_mode))
    with tempfile.TemporaryDirectory(prefix=".apfs-",dir=f.parent) as tmp:
        p=Path(tmp)/"roundtrip"
        subprocess.run(["/usr/bin/ditto","--noclone","--hfsCompression",str(f),str(p)],
                       check=True,timeout=120)
        assert stat.S_ISREG(p.lstat().st_mode) and p.stat().st_nlink==1
        assert identity(p.stat())==identity(s)
        # Independently compare every byte read back from the compressed copy.
        with f.open("rb") as a,p.open("rb") as b:
            while True:
                buf=a.read(1024*1024)
                assert buf==b.read(1024*1024)
                if not buf:
                    break
        assert digest(p)==h==digest(f)
        source=f.lstat()
        assert (source.st_ino,source.st_mtime_ns,source.st_nlink)==(s.st_ino,s.st_mtime_ns,1)
        after=p.stat().st_blocks*512
        changed=after<before
        if changed:
            # Only publish an exact, smaller, readable representation.
            os.replace(p,f)
        assert f.resolve()==f and identity(f.stat())==identity(s) and digest(f)==h
        result=dict(name=name,status="smaller" if changed else "unchanged",
                    bytes_verified=s.st_size,sha256=h,before=before,after=f.stat().st_blocks*512,
                    same_path=True,byte_equality_checked=True)
        print(name,result["status"],before,result["after"],flush=True)
        with (out/"progress.jsonl").open("a") as log:
            log.write(json.dumps(result,sort_keys=True)+"\n")
        return result


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER") or sys.platform!="darwin":
        raise RuntimeError("Use the shared watchdog on macOS with assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group",choices=("pilot","old","later"),required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    assert BASE==BASE.resolve()
    out=(ROOT/args.output).resolve()
    if out.parent!=BASE or not out.name.startswith("storage") or out.exists():
        raise ValueError("A fresh storage receipt directory is required")
    names=PILOT if args.group=="pilot" else tuple(d+"/"+f for d in (OLD if args.group=="old" else LATER)
                                                   for f in FILES if (BASE/d/f).exists())
    out.mkdir()
    records=[check(BASE/f,out) for f in names]
    saved=sum(v["before"]-v["after"] for v in records if v["status"]=="smaller")
    result=dict(status="TRANSPARENT_COMPRESSION_REVIEWED",artifacts=records,allocated_bytes_saved=saved,
                mathematical_conclusions=False,byte_preservation_only=True,
                source_sha256=digest(Path(__file__)),utility_sha256=digest(Path("/usr/bin/ditto")))
    with (out/"receipt.json").open("x") as f:
        json.dump(result,f,sort_keys=True,indent=2)
        f.write("\n")
    print("Allocated bytes saved",saved,flush=True)


if __name__=="__main__":
    main()
