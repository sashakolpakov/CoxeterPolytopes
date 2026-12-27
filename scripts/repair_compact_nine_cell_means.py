"""Test exact uniform shrinkage of the cell means in the two pure H9 frame witnesses."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import re
import sys

from extract_compact_nine_pure import STRICT, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--points",type=Path,required=True)
    parser.add_argument("--model",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    src,pts,target,out = ((ROOT/k).resolve() for k in (args.source,args.points,args.model,args.output))
    if (src.parent!=STRICT.parent or target.parent!=STRICT.parent or pts.parent!=src or out.parent!=target or out.exists()):
        raise ValueError("Use registered dimension-nine models and their respective witness directories")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate
    files = {Path(__file__),ROOT/"scripts/extract_compact_nine_pure.py",Path(conic.__file__),Path(gate.__file__),
             src/"model.json",src/"registration/result.json",target/"model.json",target/"registration/result.json"}
    files.update(pts/t/"original_point.exact.json" for t in ("D9","E8_1"))
    def pin():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in sorted(files)}
    hashes = pin()
    for s in (src,target):
        gate.check_registered_input(gate.file_digest(s/"model.json"),s/"registration/result.json")
    parent = conic.read_model(src/"model.json")
    problem = conic.read_model(target/"model.json")
    assert parent["variables"]==problem["variables"]
    out.mkdir()
    report = dict(source_bindings=hashes,accepted_bounds_changed=False,branches={})
    for tag in ("D9","E8_1"):
        dest=out/tag
        dest.mkdir()
        old = {k:Q(v) for k,v in read(pts/tag/"original_point.exact.json").items()}
        branch = branch_rows(tag)
        parent_branch = {**parent,"equations":[*parent["equations"],*branch.values()]}
        original_branch = {**problem,"equations":[*problem["equations"],*branch.values()]}
        source_check = conic.check_point(parent_branch,old)
        info = dict(status="NO_EXACT_SHRINKAGE_POINT",source_point_sha256=source_check["candidate_sha256"])
        del source_check
        report["branches"][tag]=info
        prefix = "flow_"+tag+"_"
        m = old[prefix+"mass"]
        assert m==1
        delta = {}
        pattern = re.compile(re.escape(prefix)+r"wall_(\d+)_(\d+)_height_(\d+)$")
        for name,v in old.items():
            match = pattern.fullmatch(name)
            if match:
                mask,dotted,axis = match.groups()
                mass = old[prefix+f"wall_{mask}_{dotted}_mass"]
                collapsed = mass*old[prefix+"height_"+axis]/m
                if collapsed!=v:
                    delta[name] = collapsed-v
        assert delta
        # x(t)=x_old+t*(x_collapsed-x_old). The means of every edge stay
        # fixed. Increasing t puts the same height mean in each cell. The
        # conditional scatter in each new partition Gram scales by (1-t)^2.
        def slope(form):
            return sum((c*delta[k] for k,c in form.items() if k in delta),Q(0))
        for form in original_branch["equations"]:
            assert not conic.value(form,old) and not slope(form)
        lower,upper = Q(0),Q(1)
        lower_row,upper_row = None,None
        touched_psd = []
        for block in problem["blocks"]:
            rows = block["entries"]
            if len(rows)>1:
                if any(k in delta for row in rows for form in row for k in form):
                    assert block["name"].startswith(prefix+"partition_") and block["name"].endswith("_gram")
                    touched_psd.append(block["name"])
                continue
            form = rows[0][0]
            a,b = conic.value(form,old),slope(form)
            if b<0 and -a/b<upper:
                upper,upper_row=-a/b,block["name"]
            elif b>0 and -a/b>lower:
                lower,lower_row=-a/b,block["name"]
            elif not b and a<0:
                info["fixed_scalar_violation"]=block["name"]
                break
        info.update(lower=lower,upper=upper,lower_row=lower_row,upper_row=upper_row,
                    changing_partition_grams=touched_psd)
        if "fixed_scalar_violation" in info or upper<lower:
            continue
        assert 0<=lower<=upper<=1
        point = dict(old)
        point.update({k:old[k]+upper*d for k,d in delta.items()})
        try:
            check = conic.check_point(original_branch,point)
        except ValueError as exc:
            info["first_failure"]=str(exc)
            continue
        conic.write_json(dest/"original_point.exact.json",point)
        saved = {k:Q(v) for k,v in read(dest/"original_point.exact.json").items()}
        again = conic.check_point(original_branch,saved)
        assert check["candidate_sha256"]==again["candidate_sha256"]
        conic.write_json(dest/"original_and_branch_check.json",again)
        info.update(status="EXACT_PURE_FRAME_SDP_FEASIBLE",frame_mass=1,point_sha256=again["candidate_sha256"],
                    original_cones=len(again["blocks"]),equations_checked=again["equalities_checked"],
                    energy=sum(v for k,v in point.items() if k.startswith("E_")),radius=point["strict_cosh_squared_radius"])
    assert hashes==pin()
    conic.write_json(out/"result.json",report)
    print({k:v["status"] for k,v in report["branches"].items()},flush=True)


if __name__=="__main__":
    main()
