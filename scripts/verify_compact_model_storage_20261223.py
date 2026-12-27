"""Verify byte-preserving transparent storage of generated compact model JSON.

Eligibility requires a named run, an extension receipt and an exact SHA-256
match before and after the round trip.  No source file, proof, control,
certificate, metadata record or object outside these run directories is a
candidate.  The logical input bytes, registration and paths remain fixed.
"""
import argparse,json,os,sys
from pathlib import Path
from verify_compact_storage_20261223 import ROOT,BASE,FILES,digest,check

WALL=tuple(f"{name}1{kind}" for name in ("flow","trans","edge","pair","spec","poly")
           for kind in ("lp","sdp"))
ANGLE=tuple(f"{name}1lp" for name in ("ang","grp","arc","pol","mat","size","hl","nt","bal"))
LATE=tuple(f"{name}1lp" for name in ("crs","mrg","fee","pos"))
GROUPS={f"wall{n}":tuple(f"n{n}/{m}" for m in WALL) for n in (9,10)}
GROUPS["walls9extra"]=("n9/cone1lp","n9/perm1lp")
for n in (9,10):
    GROUPS[f"angle{n}"]=tuple(f"n{n}/{m}" for m in ANGLE)
    GROUPS[f"core{n}"]=tuple(f"n{n}/{m}" for m in ANGLE[:6])
    GROUPS[f"network{n}"]=tuple(f"n{n}/{m}" for m in ANGLE[6:])
    GROUPS[f"cross{n}"]=tuple(f"n{n}/{m}" for m in LATE)
    for name in LATE:
        GROUPS[f"{name}{n}"]=(f"n{n}/{name}",)


def binding(name):
    d=BASE/name
    paths=[d/item for item in ("model.json","registration/result.json","result.json")]
    for path in paths:
        assert path==path.resolve() and path.is_file() and path.stat().st_uid==os.getuid()
    source,reg,final=paths
    r=json.loads(reg.read_bytes())
    m=json.loads(final.read_bytes())
    assert r["status"]=="CONSTRAINT_EXTENSION_CHECKED" and r["all_parent_constraints_retained"] is True
    assert "REGISTERED" in m["status"] and m["optimization_performed"] is False
    assert m["accepted_bounds_changed"] is False
    h=digest(source)
    assert h==r["new_input_sha256"]==m.get("model_sha256",h)
    extra=[]
    ready=d/"ready/solver_ready.json"
    if ready.exists():
        assert ready==ready.resolve()
        a=json.loads(ready.read_bytes())
        assert a["frozen_input_sha256"]==h
        extra.append(ready)
    return {str(p.relative_to(ROOT)):digest(p) if p!=source else h for p in paths+extra}


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER") or sys.platform!="darwin":
        raise RuntimeError("Use the shared watchdog on macOS with assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group",choices=tuple(GROUPS),required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--prepared-only",action="store_true")
    args=p.parse_args()
    assert BASE==BASE.resolve()
    out=(ROOT/args.output).resolve()
    if out.parent!=BASE or not out.name.startswith("storemodels") or out.exists():
        raise ValueError("A fresh storage receipt directory is required")
    names=GROUPS[args.group]
    before={d:binding(d) for d in names}
    targets=[]
    for name in names:
        if args.prepared_only:
            ready=BASE/name/"ready/solver_ready.json"
            a=json.loads(ready.read_bytes())
            assert a["status"]=="SOLVER_READY" and a["presolve_fixed_point"]
            targets.extend(BASE/name/item for item in FILES if (BASE/name/item).is_file())
        else:
            targets.append(BASE/name/"model.json")
    out.mkdir()
    records=[check(t,out) for t in targets]
    saved=sum(v["before"]-v["after"] for v in records if v["status"]=="smaller")
    assert before=={d:binding(d) for d in names}
    receipt=dict(status="TRANSPARENT_COMPRESSION_REVIEWED",artifacts=records,allocated_bytes_saved=saved,
                 mathematical_conclusions=False,byte_preservation_only=True,source_bindings=before,
                 sources={p.name:digest(p) for p in (Path(__file__),ROOT/"scripts/verify_compact_storage_20261223.py")},
                 utility_sha256=digest(Path("/usr/bin/ditto")))
    with (out/"receipt.json").open("x") as f:
        json.dump(receipt,f,sort_keys=True,indent=2)
        f.write("\n")
    print("Allocated bytes saved",saved,flush=True)


if __name__=="__main__":
    main()
