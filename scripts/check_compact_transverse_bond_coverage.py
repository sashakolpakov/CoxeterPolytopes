"""Price strict transverse bond coverage and repair the third marked frame."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_transverse_mark import CHILD, ROOT, read, inherited_lock


def special(v):
    return isinstance(v,str) and len(v)==2 and v[0] in "lmxy" and v[1].isdigit()


def order(x):
    return (0,x) if isinstance(x,int) else (1,x)


def key(x,y):
    return tuple(sorted((x,y),key=order))


def reverse(x):
    if special(x):
        return {"l":"m","m":"l","x":"y","y":"x"}[x[0]]+x[1]
    return "b" if x=="a" else "a" if x=="b" else x


def mapped(v):
    if not special(v) or int(v[1])>=7:
        return Q(1),v
    i=int(v[1])
    if i==6:
        return Q(1,3),v
    if v[0] in "lm":
        return (Q(2,3),v[0]+"6") if i==0 else (Q(1),v)
    return (Q(4,3) if i<=3 else Q(2,3)),v[0]+"6"


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    import numpy as np
    from flint import fmpq
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_transverse_mark as mark
    from verify_compact_endpoint_primal_and_price import rat,psd
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--point",default="lift_primal1")
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--save-repaired",action="store_true")
    args=parser.parse_args()
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    out=(ROOT/args.out).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh research output under results")
    digest=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest,CHILD/"registration/result.json")
    ref=read(CHILD/args.point/"result.json")
    assert ref["status"]=="EXACT_FEASIBLE_FULL_FIXED_H9_TRANSVERSE_MARK_SDP" and ref["model_sha256"]==digest
    raw=read(CHILD/args.point/"original_point.exact.json")
    assert ref["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    before={s:Q(v) for s,v in raw.items()}
    after=dict(before)
    traces={}
    for types,cell,(names,_,__,___) in mark.cells():
        lookup={key(s,t):k for k,(s,t) in names.items()}
        if types[0]==types[1]:
            for k,(s,t) in names.items():
                if special(s) or special(t):
                    lookup.setdefault(key(reverse(s),reverse(t)),k)
        mass=before[cell["coord"](0,0)]
        def K(pt):
            return sum(pt[lookup[key(f"c{i}_{j}",v+str(d))]] for i in range(9) for j in range(i+1,9)
                       for v in ("x","y") for d in (i,j))
        if mass:
            assert types==("D9","D9") and mass==1
            for k,(s,t) in names.items():
                if special(s) or special(t):
                    a,x=mapped(s)
                    b,y=mapped(t)
                    after[k]=a*b*before[lookup[key(x,y)]]
        initial,repaired=K(before),K(after)
        assert initial==0 and (repaired>0)==bool(mass)
        H=mass*mass/repaired if repaired else Q(0)
        assert repaired*H==mass*mass
        traces[str(types)]=dict(mass=mass,original_observable=initial,
                original_determinant_for_every_reciprocal=-mass*mass,repaired_observable=repaired,
                repaired_reciprocal=H,repaired_determinant=repaired*H-mass*mass)
    model=conic.read_model(CHILD/"model.json")
    changed={k for k in before if before[k]!=after[k]}
    assert changed and all(k.startswith("tubemark_D9_D9_") for k in changed)
    vals={k:rat(v) for k,v in after.items()}
    vals[""]=fmpq(1)
    def value(row):
        return sum((vals[k] if a==1 else -vals[k] if a==-1 else rat(a)*vals[k] for k,a in row.items()),fmpq(0))
    touched_eq=touched_blks=0
    for label,row in zip(model["metadata"]["equality_labels"],model["equations"],strict=True):
        if not changed.isdisjoint(row):
            assert value(row)==0,label
            touched_eq+=1
    methods=Counter()
    for blk in model["blocks"]:
        mat=blk["entries"]
        if any(not changed.isdisjoint(row) for blockrow in mat for row in blockrow):
            if len(mat)==1:
                assert value(mat[0][0])>=0,blk["name"]
                methods["scalar"]+=1
            else:
                methods[psd([[value(e) for e in row] for row in mat],np)]+=1
            touched_blks+=1
    record=dict(status="EXACT_STRICT_BOND_CUT_AND_TRANSVERSE_REPAIR_VERIFIED",
                source_model=digest,source_primal=ref["point_sha256"],frozen_primal_rejected=True,
                added_cones=3,cell_prices=traces,changed_coordinates=len(changed),
                rechecked_changed_equations=touched_eq,rechecked_changed_cones=touched_blks,
                exact_cone_methods=dict(methods),unaffected_equations=len(model["equations"])-touched_eq,
                unaffected_cones=len(model["blocks"])-touched_blks,accepted_bounds_changed=False)
    if args.save_repaired:
        out.mkdir()
        conic.write_json(out/"repaired_transverse_point.exact.json",after)
        record["repaired_point_sha256"]=conic.digest_bytes(conic.canonical(after))
        conic.write_json(out/"result.json",record)
    else:
        conic.write_json(out,record)
    print("active cell",traces[str(("D9","D9"))],"changed",len(changed),"equations",touched_eq,"cones",touched_blks,flush=True)


if __name__=="__main__":
    main()
